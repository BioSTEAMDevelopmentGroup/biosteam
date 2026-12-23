# -*- coding: utf-8 -*-
"""
"""
import pytest
import biosteam as bst
import thermosteam as tmo
from math import exp, log
import numpy as np
from thermosteam.constants import R
from numpy.testing import assert_allclose

def test_multi_stage_adiabatic_vle():
    bst.settings.set_thermo(['AceticAcid', 'EthylAcetate', 'Water', 'MTBE'], cache=True)
    feed = bst.Stream('feed', Water=75, AceticAcid=5, MTBE=20, T=320)
    steam = bst.Stream('steam', Water=100, phase='g', T=390)
    MSE = bst.MultiStageEquilibrium(N_stages=2, ins=[feed, steam], feed_stages=[0, -1],
        outs=['vapor', 'liquid'],
        phases=('g', 'l'),
    )
    MSE.simulate()
    with bst.System() as sys:
        vapor_recycle = bst.Stream()
        M0 = bst.Mixer(ins=[feed.copy(), vapor_recycle], conserve_phases=True)
        stage0 = bst.Flash(ins=M0-0, P=101325, Q=0)
        M1 = bst.Mixer(ins=[stage0.liquid, steam.copy()], conserve_phases=True)
        stage1 = bst.Flash(ins=M1-0,
                           outs=[vapor_recycle, 'liquid'], 
                           P=101325, Q=0)
    sys.set_tolerance(mol=0.01, rmol=0.001)
    sys.simulate()
    assert_allclose(
        MSE.stages[0].vapor.mol, 
        stage0.vapor.mol,
        atol=1,
        rtol=0.01,
    )
    assert_allclose(
        MSE.stages[0].liquid.mol, 
        stage0.liquid.mol,
        atol=1,
        rtol=0.01,
    )
    assert_allclose(
        MSE.stages[1].vapor.mol, 
        stage1.vapor.mol,
        atol=1,
        rtol=0.01,
    )
    assert_allclose(
        MSE.stages[1].liquid.mol, 
        stage1.liquid.mol,
        atol=1,
        rtol=0.01,
    )
    assert_allclose(
        MSE.stages[1].vapor.T, 
        stage1.vapor.T,
        atol=1,
        rtol=0.01,
    )
    assert_allclose(
        MSE.stages[1].liquid.T, 
        stage1.liquid.T,
        atol=1,
        rtol=0.01,
    )
    
def test_multi_stage_adiabatic_vle_non_condensables():
    import biosteam as bst
    bst.settings.set_thermo(['Water', 'Ethanol', 'CO2', 'N2'], cache=True)
    liq = bst.Stream('feed', Water=100, units='kg/hr', T=320)
    gas = bst.Stream('steam', CO2=100, N2=100, Ethanol=40, units='kg/hr', phase='g', T=305.15)
    MSE = bst.MultiStageEquilibrium(N_stages=10, ins=[liq, gas], feed_stages=[0, -1],
        outs=['vapor', 'liquid'],
        phases=('g', 'l'),
    )
    MSE.simulate()

def test_small_esterification_column():
    import biosteam as bst
    bst.settings.set_thermo(['Water', 'LacticAcid', 'MethylLactate', 'Methanol', 'SuccinicAcid'], cache=True)
    from math import exp, log
    from thermosteam.constants import R
    
    def esterification_rate(stream): # kmol / hr
        # The stream is the liquid of a stage; its source keeps the liquid holdup.
        rho_cat = 770 # kg / m3
        catalyst_fraction = 0.5 # By volume
        liquid_volume = stream.source.liquid_holdup_volume # m3
        catalyst_mass = catalyst_fraction * liquid_volume * rho_cat # kg
        T = stream.T
        kf = 2.98e4 * exp(-51300 / (R * T))
        kr = 2.74e2 * exp(-47200 / (R * T))
        H2O, La, LaMe, MeOH, _ = stream.mol / stream.F_mol
        rate = 3600 * (kf * La * MeOH - kr * LaMe * H2O) # kmol / kg-catalyst / hr
        return rate * catalyst_mass
    
    
    feed = bst.Stream(
        'feed',
        LacticAcid=4.174,
        Water=5.460,
        SuccinicAcid=0.531,
        MethylLactate=1e-6,
        total_flow=10.165,
        P=0.106 * 101325,
        T=72.5 + 273.15
    )
    feed.T = feed.bubble_point_at_P(P=0.2 * 101325).T
    methanol = bst.Stream('methanol', Methanol=16.695, P=0.2 * 101325, phase='g')
    methanol.T = methanol.dew_point_at_P().T
    esterification = bst.MESHDistillation(
        'esterification',
        ins=(feed, methanol), 
        outs=('esterification_distillate', 'bottoms'),
        N_stages=3,
        feed_stages=(1, 1),
        reflux=1, # Unknown (update later)
        boilup=1,
        # bottoms_product_to_feed=0.0334, # Fraction of feed.
        full_condenser=True,
        stage_reactions={
            i: bst.Reaction(
                'LacticAcid + Methanol -> Water + MethylLactate', 
                reactant='LacticAcid', rate=esterification_rate,
            )
            for i in range(1, 2)
        },
        maxiter=50,
        LHK=('Methanol', 'MethylLactate'),
        P=0.2 * 101325,
        use_cache=True,
        algorithms=('inside out',)
    )
    esterification.simulate()

def test_esterification_column():
    import biosteam as bst
    bst.settings.set_thermo(['Water', 'LacticAcid', 'MethylLactate', 'Methanol', 'SuccinicAcid'], cache=True)
    
    def esterification_rate(stream): # kmol / hr
        # The stream is the liquid of a stage; its source keeps the liquid holdup.
        rho_cat = 770 # kg / m3
        catalyst_fraction = 0.5 # By volume
        liquid_volume = stream.source.liquid_holdup_volume # m3
        catalyst_mass = catalyst_fraction * liquid_volume * rho_cat # kg
        T = stream.T
        kf = 2.98e4 * exp(-51300 / (R * T))
        kr = 2.74e2 * exp(-47200 / (R * T))
        H2O, La, LaMe, MeOH, _ = stream.mol / stream.F_mol
        rate = 3600 * (kf * La * MeOH - kr * LaMe * H2O) # kmol / kg-catalyst / hr
        return rate * catalyst_mass
    
    feed = bst.Stream(
        'feed',
        LacticAcid=4.174,
        Water=5.460,
        SuccinicAcid=0.531,
        MethylLactate=1e-6,
        total_flow=10.165,
        P=0.106 * 101325,
        T=72.5 + 273.15
    )
    feed.T = feed.bubble_point_at_P(P=0.2 * 101325).T
    methanol = bst.Stream('methanol', Methanol=16.695, P=0.2 * 101325, phase='g')
    methanol.T = methanol.dew_point_at_P().T
    esterification = bst.MESHDistillation(
        'esterification',
        ins=(feed, methanol), 
        outs=('esterification_distillate', 'bottoms'),
        N_stages=21,
        feed_stages=(1, 19),
        reflux=1, # Unknown (update later)
        boilup=1,
        # bottoms_product_to_feed=0.0334, # Fraction of feed.
        full_condenser=True,
        stage_reactions={
            i: bst.Reaction(
                'LacticAcid + Methanol -> Water + MethylLactate', 
                reactant='LacticAcid', rate=esterification_rate,
            )
            for i in range(1, 19)
        },
        maxiter=50,
        LHK=('Methanol', 'MethylLactate'),
        P=0.2 * 101325,
        use_cache=True,
        algorithms=('inside out',)
    )
    esterification.simulate()
    assert esterification.residual() < 1e-6

def test_esterification_column_no_reaction():
    import biosteam as bst
    bst.settings.set_thermo(
        ['Water', 'LacticAcid', 'MethylLactate', 'Methanol', 'SuccinicAcid'],
        pkg='ideal gas',
        cache=True
    )
    
    feed = bst.Stream(
        'feed',
        LacticAcid=4.174,
        Water=5.460,
        SuccinicAcid=0.531,
        MethylLactate=1e-6,
        total_flow=10.165,
        P=0.106 * 101325,
        T=72.5 + 273.15
    )
    feed.T = feed.bubble_point_at_P(P=0.2 * 101325).T
    methanol = bst.Stream('methanol', Methanol=16.695, P=0.2 * 101325, phase='g')
    methanol.T = methanol.dew_point_at_P().T
    esterification = bst.MESHDistillation(
        'esterification',
        ins=(feed, methanol), 
        outs=('esterification_distillate', 'bottoms'),
        N_stages=21,
        feed_stages=(1, 19),
        reflux=1, # Unknown (update later)
        boilup=1,
        # bottoms_product_to_feed=0.0334, # Fraction of feed.
        full_condenser=True,
        maxiter=50,
        LHK=('Methanol', 'MethylLactate'),
        P=0.2 * 101325,
        use_cache=True,
        algorithms=('inside out',)
    )
    esterification.simulate()
    
def test_distillation():
    import biosteam as bst
    bst.settings.set_thermo(
        ['Water', 'AceticAcid', 'EthylAcetate'],
        cache=True
    )
    hot_extract = bst.MultiStream(
        phases=('g', 'l'), T=358.05, P=101325,
        g=[('Water', 20.29), 
           ('AceticAcid', 3.872), 
           ('EthylAcetate', 105.2)],
        l=[('Water', 1.878), 
           ('AceticAcid', 0.6224), 
           ('EthylAcetate', 4.311)]
    )
    distillation = bst.MESHDistillation(
        N_stages=10,
        ins=[hot_extract],
        feed_stages=[5],
        outs=['distillate', 'bottoms_product'],
        full_condenser=True,
        reflux=1.0,
        boilup=3.5,
        use_cache=True,
        LHK=('Water', 'AceticAcid'),
    )
    distillation.simulate()
    flows = [
        [21.990278980108517, 0.14387623228748012, 87.00244619467269],
        [0.11207868240649742, 4.350453136858787, 22.355993571799424],
    ]
    # Results differ slightly (~0.3%) with and without numba JIT compilation
    for i, j in zip(distillation.outs, flows):    
        assert_allclose(i.mol, j, rtol=5e-3, atol=1e-3)
    
def test_distillation_algorithms():
    # All algorithms should converge to the same solution: propane, butane, 
    # and pentane at 10 bar with the Peng-Robinson property package, 10 stages 
    # (partial condenser and reboiler), and a bubble-point feed on stage 5
    bst.main_flowsheet.set_flowsheet('distillation_algorithms')
    IDs = ['Propane', 'Butane', 'Pentane']
    P = 10e5
    bst.settings.set_thermo(tmo.Thermo(tmo.Chemicals(IDs, cache=False), pkg='PR'))
    for algorithm, method in [
            ('inside out', 'fixed-point'),
            ('simultaneous correction', 'hybr'),
            ('phenomena', 'fixed-point'),
        ]:
        feed = bst.Stream(None, Propane=30, Butane=40, Pentane=30, units='mol/s', P=P)
        feed.vle(V=0, P=P)
        column = bst.MultiStageEquilibrium(
            None, ins=[feed], N_stages=10, feed_stages=[4], P=P, phases=('g', 'l'), 
            stage_specifications={0: ('Reflux', 2.0), -1: ('Boilup', 2.0)},
        )
        column.algorithms = (algorithm,)
        column.methods = (method,)
        column.tolerance = column.relative_tolerance = 1e-9
        column.early_termination = False
        column.simulate()
        top, bottom = column.outs
        assert_allclose(top.get_flow('mol/s', IDs), [29.5115, 10.6267, 0.192267], rtol=1e-4, err_msg=algorithm)
        assert_allclose([top.T, bottom.T], [320.790, 368.989], atol=0.01, err_msg=algorithm)
        # Stage temperatures must increase from the condenser to the reboiler
        T = np.array([i.outs[0].T for i in column.stages])
        assert (np.diff(T) > 0).all(), algorithm
    
if __name__ == '__main__':
    test_multi_stage_adiabatic_vle()
    test_multi_stage_adiabatic_vle_non_condensables()
    test_esterification_column_no_reaction()
    test_distillation()
    test_distillation_algorithms()
    test_small_esterification_column()
    test_esterification_column()
    test_esterification_column_no_reaction()


