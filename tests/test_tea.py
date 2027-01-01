# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2021-2024, Yalin Li <mailto.yalin.li@gmail.com>
# 
# This module is under the UIUC open-source license. See 
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
"""

import pytest, numpy as np, biosteam as bst
from numpy.testing import assert_allclose
from biosteam import TEA, System, Stream, Unit, Chemical, settings
from biosteam._tea import add_replacement_cost_to_cashflow_array
from biorefineries.tea import create_cellulosic_ethanol_tea

def test_depreciation_schedule():    
    correct_arrs = {
		# https://www.irs.gov/pub/irs-pdf/p946.pdf, table A-1
		'MACRS5': np.array([0.2000, 0.3200, 0.1920, 0.1152, 0.1152, 0.0576]),
		# Below from Excel function (SLN, SYD, DB, DDB)
		'SL5'   : np.array([0.2000, 0.2000, 0.2000, 0.2000, 0.2000]),
		'DDB5'  : np.array([0.4000, 0.2400, 0.1440, 0.0864, 0.0518]),
		'SYD5'  : np.array([0.3333, 0.2667, 0.2000, 0.1333, 0.0667]),
    }
    
    empty_sys = System('Empty')
    tea = TEA(
        system=empty_sys, IRR=0.15,
        duration=(2021, 2031),
        depreciation='MACRS7', income_tax=0.35,
        operating_days=200, lang_factor=3,
        construction_schedule=(0.4, 0.6), 
        startup_months=0, startup_FOCfrac=0, startup_VOCfrac=0,
        startup_salesfrac=0, finance_interest=0, finance_years=0, 
        finance_fraction=0, WC_over_FCI=0.05
    )

    for k, v in correct_arrs.items():
        tea.depreciation = k
        assert_allclose(tea._get_depreciation_array(), v, atol=1e-4)
    
    defined = np.array([0.4000, 0.2400, 0.1400, 0.0900, 0.1300])
    tea.depreciation = defined
    assert_allclose(tea._get_depreciation_array(), defined)
    
    with pytest.raises(TypeError):
        tea.depreciation = np.array([0.5, 0.1, 'bad'])
        
    with pytest.raises(ValueError):
        tea.depreciation = 'MACRS12312'
        
    with pytest.raises(ValueError):
        tea.depreciation = 'bad'

def test_cashflow_consistency():
    settings.set_thermo([
        Chemical('Dummy', default=True, phase='s', MW=1, search_db=False)
    ])
    
    cost = Stream(Dummy=9793.983511363867 - 1280.916880939845, price=1) # Includes co-product electricity credits
    ethanol = Stream(flow=[21978.374283953395], price=0.7198608114634679)
    
    class MockCellulosicEthanolBiorefinery(Unit):
        _N_ins = _N_outs = 1
        
        def _run(self): pass
        
        def _cost(self):
            self.baseline_purchase_costs['Biorefinery'] = 85338080.48935215
            
    class OSBL(Unit):
        N_outs = _N_ins = 0
        
        def _run(self): pass
        
        def _cost(self):
            self.baseline_purchase_costs['Biorefinery'] = 122287135.13152598
            
    unit = MockCellulosicEthanolBiorefinery(ins=cost, outs=ethanol)
    osbl = OSBL()
    sys = System.from_units(units=[unit, osbl])
    sys.simulate()
    tea = create_cellulosic_ethanol_tea(sys, OSBL_units=[osbl])
    table = tea.get_cashflow_table()
    assert_allclose(tea.NPV, 10121472.331842117)
    assert_allclose(tea.NPV, table['Cumulative NPV [MM$]'].iloc[-1]*1e6)
    tea.IRR = tea.solve_IRR()
    assert_allclose(tea.NPV, 0, atol=100)
    assert_allclose(tea.IRR, 0.1044736586990046)
    tea.IRR = 0.10
    ethanol.price = tea.solve_price(ethanol)
    assert_allclose(ethanol.price, 0.7117023121003216)
    assert_allclose(tea.NPV, 0, atol=100)

def test_tea_startup_months():   
    cost = bst.decorators.cost
    # Total installed equipment cost to be $1 MM
    bst.CE = CE = bst.design_tools.CEPCI_by_year[2013]
    @cost('Fake scaler', 'Lumped cost', CE=CE, cost=1e6, S=1, n=1, BM=1)
    class LumpedCost(bst.Unit):
        '''Does nothing but adding given costs.'''
        _units = {'Fake scaler': ''}
        
        def _design(self):
            self.design_results['Fake scaler'] = 1
        
    class TEA(bst.TEA):
        def __init__(
                self,
                system,
                FOC_over_installed=0.5, # annual O&M
                DPI_over_installed=(1+1),
                TDC_over_DPI=(1+0.2)*(1+0.4), # 20% non-installed & 40% indirect
                FCI_over_TDC=1,
                **kwargs,
                ):
            self.FOC_over_installed = FOC_over_installed
            self.DPI_over_installed = DPI_over_installed
            self.TDC_over_DPI = TDC_over_DPI
            self.FCI_over_TDC = FCI_over_TDC
            bst.TEA.__init__(self, system, **kwargs)
    
        def _FOC(self, installed_equipment_cost): # fixed operating cost
            return installed_equipment_cost*self.FOC_over_installed
        
        def _DPI(self, installed_equipment_cost): # direct permanent investment
            return installed_equipment_cost*self.DPI_over_installed
    
        def _TDC(self, DPI): # total depreciable cost
            return DPI*self.TDC_over_DPI
    
        def _FCI(self, TDC): # fixed capital investment
            return TDC*self.FCI_over_TDC
        
    bst.settings.set_thermo([bst.Chemical('Water')])
    reactant = bst.Stream('reactant', Water=1, units='kg/hr')
    # Total annual sales to be $2.5 MM
    annual_sales = 2.51e6
    product = bst.Stream('product', Water=1, price=annual_sales/365/24, units='kg/hr')
    
    U101 = LumpedCost('U101', ins=reactant, outs=product)
    sys = bst.System('sys', path=(U101,))
    sys.simulate()
    startup_salesfrac = 0.5
    startup_months = 16
    tea = TEA(
        system=sys,
        IRR=0.1,
        duration=(2013, 2013+8), # 8 years
        income_tax=0.21,
        construction_schedule=(1,),
        depreciation='MACRS7',
        operating_days=365,
        startup_months=startup_months,
        startup_FOCfrac=0.5,
        startup_VOCfrac=0.5,
        startup_salesfrac=startup_salesfrac,
        lang_factor=None,
        WC_over_FCI=0.05,
        finance_interest=0,
        finance_years=0,
        finance_fraction=0,
    )
    # Below test NPV and discounted cashflow calculation
    table = tea.get_cashflow_table()
    sales = table['Sales [MM$]']
    w0 = (startup_months/12) % 1 # fraction of the year operating below full capacity
    values = np.ones(9) * annual_sales 
    values[0] = 0 # Construction
    values[1] = annual_sales * startup_salesfrac
    values[2] = w0 * annual_sales * startup_salesfrac + (1 - w0) * annual_sales
    assert_allclose(sales, values / 1e6, atol=1e-4)
    assert_allclose(tea.NPV, table.iloc[-1,-1]*1e6, atol=1e-4)

def test_tea():   
    cost = bst.decorators.cost
    # Total installed equipment cost to be $1 MM
    bst.CE = CE = bst.design_tools.CEPCI_by_year[2013]
    @cost('Fake scaler', 'Lumped cost', CE=CE, cost=1e6, S=1, n=1, BM=1)
    class LumpedCost(bst.Unit):
        '''Does nothing but adding given costs.'''
        _units = {'Fake scaler': ''}
        
        def _design(self):
            self.design_results['Fake scaler'] = 1
        
    class TEA(bst.TEA):
        def __init__(
                self,
                system,
                FOC_over_installed=0.5, # annual O&M
                DPI_over_installed=(1+1),
                TDC_over_DPI=(1+0.2)*(1+0.4), # 20% non-installed & 40% indirect
                FCI_over_TDC=1,
                **kwargs,
                ):
            self.FOC_over_installed = FOC_over_installed
            self.DPI_over_installed = DPI_over_installed
            self.TDC_over_DPI = TDC_over_DPI
            self.FCI_over_TDC = FCI_over_TDC
            bst.TEA.__init__(self, system, **kwargs)
    
        def _FOC(self, installed_equipment_cost): # fixed operating cost
            return installed_equipment_cost*self.FOC_over_installed
        
        def _DPI(self, installed_equipment_cost): # direct permanent investment
            return installed_equipment_cost*self.DPI_over_installed
    
        def _TDC(self, DPI): # total depreciable cost
            return DPI*self.TDC_over_DPI
    
        def _FCI(self, TDC): # fixed capital investment
            return TDC*self.FCI_over_TDC
        
    bst.settings.set_thermo([bst.Chemical('Water')])
    reactant = bst.Stream('reactant', Water=1, units='kg/hr')
    # Total annual sales to be $2.5 MM
    product = bst.Stream('product', Water=1, price=2.5e6/365/24, units='kg/hr')
    
    U101 = LumpedCost('U101', ins=reactant, outs=product)
    sys = bst.System('sys', path=(U101,))
    sys.simulate()

    tea = TEA(
        system=sys,
        IRR=0.1,
        duration=(2013, 2013+15), # 15 years
        income_tax=0.21+0.1,
        construction_schedule=(1,),
        depreciation='MACRS7',
        operating_days=365,
        startup_months=0,
        startup_FOCfrac=1,
        startup_VOCfrac=1,
        startup_salesfrac=1,
        lang_factor=None,
        WC_over_FCI=0.05,
        finance_interest=0.08,
        finance_years=10,
        finance_fraction =0.6,
        accumulate_interest_during_construction=False,
    )

    # Below test NPV and discounted cashflow calculation
    table = tea.get_cashflow_table()
    data = np.array([
        # Depreciable capital [MM$]
        # Fixed capital investment [MM$]
        # Working capital [MM$]
        # Depreciation [MM$]
        # Loan [MM$]
       [ 3.36      ,  3.36      ,  0.168     ,  0.        ,  2.016     ,
        # Loan interest payment [MM$]
        # Loan payment [MM$]
        # Loan principal [MM$]
        # Annual operating cost (excluding depreciation) [MM$]
        # Sales [MM$]
         0.16128   ,  0.        ,  2.016     ,  0.        ,  0.        ,
        # Tax [MM$]
        # Incentives [MM$]
        # Taxed earnings [MM$]
        # Forwarded losses [MM$]
        # Net earnings [MM$]
         0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
        # Cash flow [MM$]     
        # Discount factor
        # Net present value (NPV) [MM$]
        # Cumulative NPV [MM$]
        -1.67328   ,  1.        , -1.67328   , -1.67328   ],
       [ 0.        ,  0.        ,  0.        ,  0.480144  ,  0.        ,
         0.16128   ,  0.30044345,  1.87683655,  1.68      ,  2.5       ,
         0.05535856,  0.        ,  0.178576  ,  0.        ,  0.12321744,
         0.46419799,  0.90909091,  0.42199817, -1.25128183],
       [ 0.        ,  0.        ,  0.        ,  0.822864  ,  0.        ,
         0.15014692,  0.30044345,  1.72654003,  1.68      ,  2.5       ,
         0.        ,  0.        ,  0.        ,  0.        , -0.15301092,
         0.51955655,  0.82644628,  0.42938558, -0.82189625],
       [ 0.        ,  0.        ,  0.        ,  0.587664  ,  0.        ,
         0.1381232 ,  0.30044345,  1.56421978,  1.68      ,  2.5       ,
         0.        ,  0.        ,  0.        , -0.15301092,  0.0942128,
         0.51955655,  0.7513148 ,  0.39035053, -0.43154572],
       [ 0.        ,  0.        ,  0.        ,  0.419664  ,  0.        ,
         0.12513758,  0.30044345,  1.38891391,  1.68      ,  2.5       ,
         0.06708409,  0.        ,  0.21640029, -0.05879813,  0.20811433,
         0.45247246,  0.68301346,  0.30904478, -0.12250094],
       [ 0.        ,  0.        ,  0.        ,  0.300048  ,  0.        ,
         0.11111311,  0.30044345,  1.19958358,  1.68      ,  2.5       ,
         0.12674005,  0.        ,  0.40883889,  0.        ,  0.28209883,
         0.3928165 ,  0.62092132,  0.24390814,  0.1214072],
       [ 0.        ,  0.        ,  0.        ,  0.299712  ,  0.        ,
         0.09596669,  0.30044345,  0.99510681,  1.68      ,  2.5       ,
         0.13153961,  0.        ,  0.42432131,  0.        ,  0.29278171,
         0.38801694,  0.56447393,  0.21902545,  0.34043265],
       [ 0.        ,  0.        ,  0.        ,  0.300048  ,  0.        ,
         0.07960854,  0.30044345,  0.77427191,  1.68      ,  2.5       ,
         0.13650647,  0.        ,  0.44034346,  0.        ,  0.30383698,
         0.38305008,  0.51315812,  0.19656526,  0.5369979],
       [ 0.        ,  0.        ,  0.        ,  0.149856  ,  0.        ,
         0.06194175,  0.30044345,  0.53577021,  1.68      ,  2.5       ,
         0.1885427 ,  0.        ,  0.60820225,  0.        ,  0.41965955,
         0.33101385,  0.46650738,  0.15442041,  0.69141831],
       [ 0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
         0.04286162,  0.30044345,  0.27818838,  1.68      ,  2.5       ,
         0.2409129 ,  0.        ,  0.77713838,  0.        ,  0.53622548,
         0.27864365,  0.42409762,  0.11817211,  0.80959042],
       [ 0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
         0.02225507,  0.30044345,  0.        ,  1.68      ,  2.5       ,
         0.24730093,  0.        ,  0.79774493,  0.        ,  0.550444,
         0.27225562,  0.38554329,  0.10496633,  0.91455675],
       [ 0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
         0.        ,  0.        ,  0.        ,  1.68      ,  2.5       ,
         0.2542    ,  0.        ,  0.82      ,  0.        ,  0.5658    ,
         0.5658    ,  0.3504939 ,  0.19830945,  1.11286619],
       [ 0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
         0.        ,  0.        ,  0.        ,  1.68      ,  2.5       ,
         0.2542    ,  0.        ,  0.82      ,  0.        ,  0.5658    ,
         0.5658    ,  0.31863082,  0.18028132,  1.29314751],
       [ 0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
         0.        ,  0.        ,  0.        ,  1.68      ,  2.5       ,
         0.2542    ,  0.        ,  0.82      ,  0.        ,  0.5658    ,
         0.5658    ,  0.28966438,  0.16389211,  1.45703962],
       [ 0.        ,  0.        ,  0.        ,  0.        ,  0.        ,
         0.        ,  0.        ,  0.        ,  1.68      ,  2.5       ,
         0.2542    ,  0.        ,  0.82      ,  0.        ,  0.5658    ,
         0.5658    ,  0.26333125,  0.14899282,  1.60603244],
       [ 0.        ,  0.        , -0.168     ,  0.        ,  0.        ,
         0.        ,  0.        ,  0.        ,  1.68      ,  2.5       ,
         0.2542    ,  0.        ,  0.82      ,  0.        ,  0.5658    ,
         0.7338    ,  0.23939205,  0.17566589,  1.78169833]])
    
    assert_allclose(table.values, data, atol=1e-4)
    assert_allclose(tea.NPV, table.iloc[-1,-1]*1e6, atol=1e-4)
    total_interest_payment1 = table['Loan payment [MM$]'].sum()
    total_interest_payment2 = (
        table['Loan interest payment [MM$]'].iloc[1:].sum() + # payment during construction (year 0) is equity/cash
            table['Loan principal [MM$]'].iloc[0])
    assert_allclose(total_interest_payment1, total_interest_payment2, atol=1e-4)

def test_tea_loan_with_NREL_cash_flow_table():
    # Inputs and expected values are from the cash flow table (DCFROR worksheet) 
    # in Humbird et al. 2011, NREL/TP-5100-47764, page 104. 
    bst.F.set_flowsheet('tea_loan_NREL')
    bst.settings.set_thermo(['Water'], cache=True)
    FCI = 400613464.
    sales = 137991181.
    FOC = 10655826.
    VOC = 82550916. - FOC
    startup_operating_cost = 75698586.
    MACRS = bst.TEA.depreciation_schedules
    depreciation = np.zeros(21)
    depreciation[:8] = 47822041 / 0.1429 * MACRS['MACRS', 7] # General plant
    depreciation += 2473484 / 0.0375 * MACRS['MACRS', 20] # Steam plant
    operating_hours = 8410.
    
    class Plant(bst.Unit):
        _F_BM_default = {'Plant': 1.}
        def _cost(self):
            self.baseline_purchase_costs['Plant'] = FCI
    
    class TEA(bst.TEA):
        def _FOC(self, FCI): return FOC
    
    feed = bst.Stream('feed', Water=1000, units='kg/hr', price=VOC / operating_hours / 1000)
    product = bst.Stream('product', price=sales / operating_hours / 1000)
    sys = bst.System('sys', path=[Plant('U1', feed, product)])
    sys.simulate()
    tea = TEA(
        sys, IRR=0.1, duration=(2007, 2037), depreciation=depreciation / FCI,
        income_tax=0.35, operating_days=operating_hours / 24, lang_factor=None,
        construction_schedule=(0.08, 0.6, 0.32), startup_months=3,
        startup_FOCfrac=1, startup_salesfrac=0.5, 
        startup_VOCfrac=1 - 4 * (VOC + FOC - startup_operating_cost) / VOC,
        WC_over_FCI=0.05, finance_interest=0.08, finance_years=10, 
        finance_fraction=0.6,
    )
    table = tea.get_cashflow_table()
    
    # Interest during construction is payed on the outstanding loan
    assert_allclose(
        table['Loan interest payment [MM$]'].iloc[:6],
        [1.538356, 13.076023, 19.229446, 19.229446, 17.902047, 16.468457],
        atol=1e-5,
    )
    
    # Net revenue = sales - operating cost - loan interest - depreciation
    net_revenue = table['Net earnings [MM$]'] + table['Tax [MM$]']
    assert_allclose(
        net_revenue.iloc[:8],
        [0, 0, 0, -24.481274, -49.180142, -23.963278, -5.352508, 8.539364],
        atol=1e-5,
    )
    
    # The NPV property and the table must be consistent
    assert_allclose(tea.NPV, table['Cumulative NPV [MM$]'].iloc[-1] * 1e6, atol=1e-2)
    
    # The loan is fully payed after the last payment (10 years), whether the 
    # interest during construction is payed each year or accumulated
    assert_allclose(table['Loan principal [MM$]'].iloc[12], 0, atol=1e-5)
    tea.accumulate_interest_during_construction = True
    table = tea.get_cashflow_table()
    assert_allclose(tea.NPV, table['Cumulative NPV [MM$]'].iloc[-1] * 1e6, atol=1e-2)
    assert_allclose(table['Loan principal [MM$]'].iloc[12], 0, atol=1e-5)
    
    # The loan can be as long as the venture years (30 years), but not longer
    tea.finance_years = 30
    table = tea.get_cashflow_table()
    assert_allclose(tea.NPV, table['Cumulative NPV [MM$]'].iloc[-1] * 1e6, atol=1e-2)
    assert_allclose(table['Loan principal [MM$]'].iloc[-1], 0, atol=1e-5)
    tea.finance_years = 31
    with pytest.raises(RuntimeError):
        tea.NPV
    with pytest.raises(RuntimeError):
        tea.get_cashflow_table()
    tea.finance_years = 10
    
    # Without taxes and with an IRR equal to the loan interest, it does not 
    # matter when the interest during construction is payed
    tea.income_tax = 0.
    tea.IRR = tea.finance_interest
    NPV = tea.NPV
    tea.accumulate_interest_during_construction = False
    assert_allclose(tea.NPV, NPV, atol=1e-2)

def test_tea_with_inflation():
    cost = bst.decorators.cost
    bst.CE = CE = bst.design_tools.CEPCI_by_year[2013]

    @cost('Fake scaler', 'Lumped cost', CE=CE, cost=1e6, S=1, n=1, BM=1)
    class LumpedCost(bst.Unit):
        '''Does nothing but adding given costs.'''
        _units = {'Fake scaler': ''}
        
        def _design(self):
            self.design_results['Fake scaler'] = 1
        
    class TEA(bst.TEA):
        def __init__(
                self,
                system,
                FOC_over_installed=0.5,
                DPI_over_installed=2,
                TDC_over_DPI=1.2*1.4,
                FCI_over_TDC=1,
                **kwargs,
                ):
            self.FOC_over_installed = FOC_over_installed
            self.DPI_over_installed = DPI_over_installed
            self.TDC_over_DPI = TDC_over_DPI
            self.FCI_over_TDC = FCI_over_TDC
            bst.TEA.__init__(self, system, **kwargs)
    
        def _FOC(self, installed_equipment_cost):
            return installed_equipment_cost * self.FOC_over_installed
        
        def _DPI(self, installed_equipment_cost):
            return installed_equipment_cost * self.DPI_over_installed
    
        def _TDC(self, DPI):
            return DPI * self.TDC_over_DPI
    
        def _FCI(self, TDC):
            return TDC * self.FCI_over_TDC
        
    bst.settings.set_thermo([bst.Chemical('Water')])
    reactant = bst.Stream('reactant', Water=1, units='kg/hr')
    product = bst.Stream('product', Water=1, price=2.5e6/365/24, units='kg/hr')
    
    U101 = LumpedCost('U101', ins=reactant, outs=product)
    sys = bst.System('sys_inflation', path=(U101,))
    sys.simulate()

    IRR = 0.10
    inflation_rate = 0.03
    nominal_IRR = (1 + IRR) * (1 + inflation_rate) - 1

    tea = TEA(
        system=sys,
        IRR=IRR,
        inflation_rate=inflation_rate,
        duration=(2013, 2013+15),
        income_tax=0.31,
        construction_schedule=(1,),
        depreciation='MACRS7',
        operating_days=365,
        startup_months=0,
        startup_FOCfrac=1,
        startup_VOCfrac=1,
        startup_salesfrac=1,
        lang_factor=None,
        WC_over_FCI=0.05,
        finance_interest=0.08,
        finance_years=10,
        finance_fraction=0.6,
        accumulate_interest_during_construction=False,
    )

    table = tea.get_cashflow_table()
    factors = (1 + inflation_rate) ** np.arange(tea._start + tea._years)

    assert_allclose(tea._get_inflation_factors(), factors)
    assert_allclose(tea.discount_rate, nominal_IRR)

    # Check nominal escalation of representative cashflows.
    assert_allclose(table['Sales [MM$]'].values[0], 0.0)
    assert_allclose(table['Sales [MM$]'].values[1:], 2.5 * factors[1:])

    assert_allclose(table['Annual operating cost (excluding depreciation) [MM$]'].values[0], 0.0)
    assert_allclose(
        table['Annual operating cost (excluding depreciation) [MM$]'].values[1:],
        1.68 * factors[1:],
    )

    # Check construction-year capital and final working capital recovery.
    assert_allclose(table['Fixed capital investment [MM$]'].iloc[0], 3.36)
    assert_allclose(table['Working capital [MM$]'].iloc[0], 0.168)
    assert_allclose(table['Working capital [MM$]'].iloc[-1], -0.168) # Working capital is returned without inflation

    # Check nominal discounting.
    assert_allclose(
        table['Discount factor'],
        1 / (1 + nominal_IRR) ** tea._get_duration_array(),
    )

    # Table and NPV property should be consistent.
    assert_allclose(
        tea.NPV,
        table['Cumulative NPV [MM$]'].iloc[-1] * 1e6,
        atol=1e-4,
    )

    # Check solve_price with inflation; indirectly checks solve_sales.
    price = tea.solve_price(product)
    product.price = price
    assert_allclose(tea.NPV, 0, atol=100)

def test_add_replacement_cost():
    cashflow_array = np.zeros(12)

    add_replacement_cost_to_cashflow_array(
        equipment_installed_cost = 100.0,
        equipment_lifetime = 4,
        cashflow_array = cashflow_array,
        venture_years = 10,
        start = 2
    )

    expected = np.zeros(12)
    expected[6] = 100.0
    expected[10] = 100.0

    assert_allclose(cashflow_array, expected)

if __name__ == '__main__':
    test_depreciation_schedule()
    test_cashflow_consistency()
    test_tea()
    test_tea_loan_with_NREL_cash_flow_table()
    test_tea_with_inflation()
    test_tea_startup_months()
    test_add_replacement_cost()