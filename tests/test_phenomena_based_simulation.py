# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Tests for the phenomena-based algorithm. Unit operations must hold their 
solution after a phenomena-based iteration. Each flowsheet is simulated with 
the sequential modular and the phenomena-based algorithms; results must 
agree and the solution time of each algorithm is saved in `solution_times`. 
All columns in these flowsheets are solved with the phenomena algorithm.

Run this module as a script to print the solution times.

"""
import biosteam as bst
import thermosteam as tmo
import flexsolve as flx
import numpy as np
from math import exp
from time import perf_counter
from warnings import catch_warnings, filterwarnings
from numpy.testing import assert_allclose
from thermosteam.constants import R

algorithms = ('sequential modular', 'phenomena based')

#: dict[str, dict[str, tuple[int, float]]] Number of iterations and solution
#: time [s] by flowsheet and algorithm.
solution_times = {}

# %% Unit operations

def test_trivial_lle_case():
    import biosteam as bst
    import numpy as np
    from numpy.testing import assert_allclose
    # lle
    with bst.System(algorithm='phenomena based') as sys:
        bst.settings.set_thermo(['Water', 'Octanol', 'Methanol'], cache=True)
        feed = bst.Stream(Water=50, Methanol= 5, units='kg/hr')
        solvent = bst.Stream(Octanol=50, units='kg/hr')
        stage = bst.StageEquilibrium(
            phases=('L', 'l'), ins=[feed, solvent], top_chemical='Octanol',
        )
    sys.simulate()
    streams = stage.ins + stage.outs
    actuals = [i.mol.copy() for i in streams]
    sys.run_phenomena()
    values = [i.mol for i in streams]
    for actual, value in zip(actuals, values):
        assert_allclose(actual, value)

def test_trivial_vle_case():
    import biosteam as bst
    import numpy as np
    from numpy.testing import assert_allclose
    # vle
    with bst.System(algorithm='phenomena based') as sys:
        bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
        liquid = bst.Stream(Water=50, Ethanol=10, units='kg/hr')
        vapor = bst.Stream(Ethanol=10, Water=50, phase='g', units='kg/hr')
        stage = bst.StageEquilibrium(phases=('g', 'l'), ins=[liquid, vapor])
    sys.simulate()
    streams = stage.ins + stage.outs
    actuals = [i.mol.copy() for i in streams]
    sys.run_phenomena()
    values = [i.mol for i in streams]
    for actual, value in zip(actuals, values):
        assert_allclose(actual, value)
 
def test_trivial_liquid_extraction_case():
    # liquid extraction
    with bst.System(algorithm='phenomena based') as sys:
        bst.settings.set_thermo(['Water', 'Methanol', 'Octanol'], cache=True)
        feed = bst.Stream(Water=500, Methanol=50)
        solvent = bst.Stream(Octanol=500, T=330)
        MSE = bst.MultiStageEquilibrium(N_stages=2, ins=[feed, solvent], phases=('L', 'l'))
    sys.simulate()
    extract, raffinate = MSE.outs
    actual = extract.imol['Methanol'] / feed.imol['Methanol']
    T_actual = extract.T
    sys.run_phenomena()
    value = extract.imol['Methanol'] / feed.imol['Methanol']
    T = extract.T
    assert_allclose(actual, value, rtol=1e-3, atol=1e-3)
    assert_allclose(T_actual, T, rtol=1e-3, atol=1e-3)

def test_trivial_distillation_case():   
    import biosteam as bst
    import thermosteam as tmo
    import numpy as np
    from numpy.testing import assert_allclose
    # distillation
    with bst.System(algorithm='phenomena based') as sys:
        bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
        feed = bst.Stream(Ethanol=80, Water=100, T=353.455)
        MSE = bst.MultiStageEquilibrium(N_stages=5, ins=[feed], feed_stages=[2],
            outs=['vapor', 'liquid'],
            stage_specifications={0: ('Reflux', 0.673), -1: ('Boilup', 2.57)},
            phases=('g', 'l'),
            use_cache=True,
            maxiter=200,
        )
        MSE.molar_tolerance = 1e-9
        MSE.relative_molar_tolerance = 1e-9
    sys.simulate()
    vapor, liquid = MSE.outs
    actual = round(vapor.imol['Ethanol'] / feed.imol['Ethanol'], 2)
    sys.run_phenomena()
    assert round(vapor.imol['Ethanol'] / feed.imol['Ethanol'], 2) == actual
    
def test_simple_acetic_acid_separation_no_recycle():
    bst.settings.set_thermo(['Water', 'AceticAcid', 'EthylAcetate'], cache=True)
    @bst.SystemFactory
    def system(ins, outs):
        feed = bst.Stream(AceticAcid=6660, Water=43600)
        solvent = bst.Stream(EthylAcetate=65000)
        LE = bst.MultiStageEquilibrium(
            N_stages=6, ins=[feed, solvent], phases=('L', 'l'),
            maxiter=200,
            use_cache=True,
        )
        # DAA = bst.MultiStageEquilibrium(N_stages=6, ins=[LE-0], feed_stages=[3],
        #     outs=['vapor', 'liquid'],
        #     stage_specifications={0: ('Reflux', 0.673), -1: ('Boilup', 2.57)},
        #     phases=('g', 'l'),
        #     method='anderson',
        #     use_cache=True,
        # )
        DEA = bst.MultiStageEquilibrium(N_stages=6, ins=[LE-1], feed_stages=[3],
            outs=['vapor', 'liquid'],
            stage_specifications={0: ('Reflux', 0.673), -1: ('Boilup', 2.57)},
            phases=('g', 'l'),
            use_cache=True,
        )
    init_sys = system()
    init_sys.simulate()
    po = system(algorithm='phenomena based', 
                    molar_tolerance=1e-9,
                    relative_molar_tolerance=1e-9,
                    method='fixed-point')
    sm = system(algorithm='sequential modular',
                    molar_tolerance=1e-9,
                    relative_molar_tolerance=1e-9,
                    method='fixed-point')
    
    for i in range(2): 
        po.simulate()
        po.run_phenomena()
    for i in range(2): 
        sm.simulate()
    
    for s_sm, s_dp in zip(sm.streams, po.streams):
        actual = s_sm.mol
        value = s_dp.mol
        assert_allclose(actual, value, rtol=1e-3, atol=1e-3)

# %% Flowsheets

def create_acetic_acid_simple_system(algorithm, ideal=False):
    # Extraction of acetic acid with ethyl acetate and recovery of the
    # solvent from the raffinate by distillation
    IDs = ['Water', 'AceticAcid', 'EthylAcetate']
    bst.settings.set_thermo(IDs, cache=True, ideal=ideal)
    chemicals = bst.settings.chemicals
    solvent_feed_ratio = 1
    with bst.System('acetic_acid_simple', algorithm=algorithm) as system:
        feed = bst.Stream('feed', AceticAcid=6660, Water=43600)
        solvent = bst.Stream('solvent', EthylAcetate=65000)
        solvent.F_mass = feed.F_mass * solvent_feed_ratio
        recycle = bst.Stream('recycle')
        extractor = bst.MultiStageEquilibrium(
            'extractor',
            N_stages=5, ins=[feed, solvent, recycle],
            feed_stages=(0, -1, -1),
            phases=('L', 'l'),
            maxiter=200,
            use_cache=True,
            partition_data={
                'IDs': IDs,
                'K': np.array([
                    [0.314, 1.787, 12.835],
                    [0.300, 1.841, 14.721],
                    [0.285, 1.906, 17.297],
                    [0.271, 1.985, 20.962],
                    [0.258, 2.083, 26.435],
                ]),
            } if ideal else None,
        )
        bst.MESHDistillation(
            'distillation',
            N_stages=6, ins=[extractor-1], feed_stages=[3],
            outs=['', 'bottoms', recycle],
            reflux=0.673,
            boilup=2.57,
            full_condenser=True,
            maxiter=200,
            use_cache=True,
            LHK=('EthylAcetate', 'AceticAcid'),
        )

        @extractor.add_specification(run=True)
        def adjust_fresh_solvent_flow_rate():
            required = feed.F_mass * solvent_feed_ratio
            recycled = recycle.imass['EthylAcetate']
            if required < recycled:
                recycle.F_mass *= required / recycled
                recycled = recycle.imass['EthylAcetate']
            solvent.imass['EthylAcetate'] = max(0, required - recycled)

        @solvent.material_balance
        def fresh_solvent_flow_rate():
            s = np.ones(chemicals.size)
            r = np.zeros(chemicals.size)
            v = r.copy()
            index = chemicals.index('EthylAcetate')
            r[index] = 1
            v[index] = solvent_feed_ratio * feed.F_mass / chemicals.EthylAcetate.MW
            return ({solvent: s, recycle: r}, v)

    return system

def create_acetic_acid_complex_system(algorithm, ideal=False):
    # Industrial dewatering of acetic acid: extraction with ethyl acetate,
    # heteroazeotropic distillation of the extract, and recovery of the
    # solvent from the raffinate
    IDs = ['Water', 'AceticAcid', 'EthylAcetate']
    bst.settings.set_thermo(IDs, cache=True, ideal=ideal)
    chemicals = bst.settings.chemicals
    solvent_feed_ratio = 1.0
    acetic_acid_broth = bst.Stream(
        'acetic_acid_broth', AceticAcid=6660, Water=43600, units='kg/hr',
    )
    ethyl_acetate = bst.Stream('fresh_solvent', EthylAcetate=15000, units='kg/hr')
    solvent_recycle = bst.Stream('solvent_rich')
    reflux = bst.Stream('reflux')
    water_rich = bst.Stream('water_rich')
    distillate = bst.Stream('distillate')
    distillate_2 = bst.Stream('distillate_2')
    with bst.System('acetic_acid_complex', algorithm=algorithm) as system:
        @ethyl_acetate.material_balance
        def fresh_solvent_flow_rate():
            f = np.ones(chemicals.size)
            r = np.zeros(chemicals.size)
            v = r.copy()
            index = chemicals.index('EthylAcetate')
            r[index] = 1
            v[index] = solvent_feed_ratio * acetic_acid_broth.F_mass / chemicals.EthylAcetate.MW
            return ({ethyl_acetate: f, solvent_recycle: r}, v)

        extractor = bst.MultiStageMixerSettlers(
            'extractor',
            ins=(acetic_acid_broth, solvent_recycle, ethyl_acetate),
            outs=('extract', 'raffinate'),
            top_chemical='EthylAcetate',
            feed_stages=(0, -1, -1),
            N_stages=15,
            use_cache=True,
            partition_data={
                'IDs': IDs,
                'K': np.array([
                    [0.198, 2.109, 31.506],
                    [0.198, 2.109, 31.511],
                    [0.198, 2.109, 31.520],
                    [0.198, 2.109, 31.533],
                    [0.198, 2.109, 31.555],
                    [0.198, 2.110, 31.592],
                    [0.198, 2.111, 31.652],
                    [0.198, 2.113, 31.753],
                    [0.198, 2.115, 31.922],
                    [0.199, 2.120, 32.205],
                    [0.199, 2.128, 32.683],
                    [0.201, 2.141, 33.490],
                    [0.204, 2.163, 34.845],
                    [0.210, 2.198, 37.094],
                    [0.222, 2.248, 40.681],
                ]),
            } if ideal else None,
        )

        @extractor.add_specification(run=True)
        def adjust_fresh_solvent_flow_rate():
            required = acetic_acid_broth.F_mass * solvent_feed_ratio
            recycled = solvent_recycle.imass['EthylAcetate']
            if required < recycled:
                solvent_recycle.F_mass *= required / recycled
                recycled = solvent_recycle.imass['EthylAcetate']
            ethyl_acetate.imass['EthylAcetate'] = max(0, required - recycled)

        extract_distillation = bst.MESHDistillation(
            'extract_distillation',
            ins=[extractor.extract, reflux],
            outs=['', '', ''],
            LHK=('EthylAcetate', 'AceticAcid'),
            N_stages=15,
            feed_stages=(7, 1),
            full_condenser=True,
            boilup=3,
            use_cache=True,
        )
        mixer = bst.Mixer(
            'mixer', ins=[extract_distillation-2, distillate, distillate_2]
        )
        bst.StageEquilibrium(
            'settler',
            ins=mixer-0,
            outs=(solvent_recycle, water_rich, reflux),
            phases=('L', 'l'),
            top_chemical='EthylAcetate',
            top_split=0.7,
            partition_data={
                'IDs': IDs,
                'K': np.array([0.248, 2.301, 45.828]),
            } if ideal else None,
        )
        acetic_acid_distillation = bst.ShortcutColumn(
            'acetic_acid_distillation',
            LHK=('EthylAcetate', 'AceticAcid'),
            ins=extract_distillation-1,
            outs=[distillate_2, 'glacial_acetic_acid'],
            partial_condenser=False,
            Lr=0.999,
            Hr=0.999,
            k=1.5,
        )
        acetic_acid_distillation.check_LHK = False
        heat_exchanger = bst.StageEquilibrium(
            'heat_exchanger',
            ins=[water_rich, extractor.raffinate],
            phases=('g', 'l'),
            B=0,
        )
        bst.MESHDistillation(
            'raffinate_distillation',
            LHK=('EthylAcetate', 'Water'),
            ins=[heat_exchanger-1],
            outs=['', 'wastewater', distillate],
            full_condenser=True,
            N_stages=10,
            feed_stages=(2,),
            reflux=1,
            boilup=2,
            use_cache=True,
        )
    return system

def create_acetic_acid_shortcut_system(algorithm, ideal=False):
    # Dewatering of acetic acid with shortcut distillation columns
    IDs = ['Water', 'AceticAcid', 'EthylAcetate']
    bst.settings.set_thermo(IDs, cache=True, ideal=ideal)
    chemicals = bst.settings.chemicals
    solvent_feed_ratio = 1.0
    acetic_acid_broth = bst.Stream(
        'acetic_acid_broth', AceticAcid=6660, Water=43600, units='kg/hr',
    )
    ethyl_acetate = bst.Stream('fresh_solvent', EthylAcetate=15000, units='kg/hr')
    solvent_recycle = bst.Stream('solvent_rich')
    raffinate_distillate = bst.Stream('raffinate_distillate')
    extract_distillate = bst.Stream('extract_distillate')
    with bst.System('acetic_acid_shortcut', algorithm=algorithm) as system:
        @ethyl_acetate.material_balance
        def fresh_solvent_flow_rate():
            f = np.ones(chemicals.size)
            r = np.zeros(chemicals.size)
            v = r.copy()
            index = chemicals.index('EthylAcetate')
            r[index] = 1
            v[index] = solvent_feed_ratio * acetic_acid_broth.F_mass / chemicals.EthylAcetate.MW
            return ({ethyl_acetate: f, solvent_recycle: r}, v)

        extractor = bst.MultiStageMixerSettlers(
            'extractor',
            ins=(acetic_acid_broth, solvent_recycle, ethyl_acetate),
            outs=('extract', 'raffinate'),
            top_chemical='EthylAcetate',
            feed_stages=(0, -1, -1),
            N_stages=15,
            use_cache=True,
            partition_data={
                'IDs': IDs,
                'K': np.array([
                    [0.198, 2.109, 31.510],
                    [0.198, 2.109, 31.520],
                    [0.198, 2.109, 31.535],
                    [0.198, 2.109, 31.559],
                    [0.198, 2.110, 31.596],
                    [0.198, 2.111, 31.656],
                    [0.198, 2.112, 31.750],
                    [0.198, 2.114, 31.902],
                    [0.198, 2.118, 32.146],
                    [0.198, 2.124, 32.545],
                    [0.198, 2.133, 33.200],
                    [0.199, 2.149, 34.287],
                    [0.201, 2.175, 36.107],
                    [0.205, 2.217, 39.170],
                    [0.215, 2.279, 44.289],
                ]),
            } if ideal else None,
        )

        @extractor.add_specification(run=True)
        def adjust_fresh_solvent_flow_rate():
            required = acetic_acid_broth.F_mass * solvent_feed_ratio
            recycled = solvent_recycle.imass['EthylAcetate']
            if required < recycled:
                solvent_recycle.F_mass *= required / recycled
                recycled = solvent_recycle.imass['EthylAcetate']
            ethyl_acetate.imass['EthylAcetate'] = max(0, required - recycled)

        extract_distillation = bst.ShortcutColumn(
            'extract_distillation',
            ins=extractor.extract,
            outs=[extract_distillate, 'glacial_acetic_acid'],
            LHK=('EthylAcetate', 'AceticAcid'),
            partial_condenser=False,
            Lr=0.999,
            Hr=0.9999,
            k=1.4,
        )
        extract_distillation.check_LHK = False
        bst.Mixer(
            'distillate_mixer',
            ins=[extract_distillate, raffinate_distillate],
            outs=solvent_recycle
        )
        bst.ShortcutColumn(
            'raffinate_distillation',
            LHK=('EthylAcetate', 'Water'),
            ins=extractor.raffinate,
            outs=[raffinate_distillate, 'wastewater'],
            partial_condenser=False,
            k=1.4,
            Lr=0.999,
            Hr=0.95,
        )
    return system

def create_butanol_purification_system(algorithm):
    # Heteroazeotropic distillation of butanol and water
    bst.settings.set_thermo(['Water', 'Butanol'], cache=True)
    feed = bst.Stream('feed', phase='l', Water=900, Butanol=100, units='kmol/hr')
    water_rich = bst.Stream('water_rich')
    distillate_0 = bst.Stream('distillate_0')
    distillate_1 = bst.Stream('distillate_1')
    water_distiller = bst.BinaryDistillation(
        'water_purification_column',
        ins=(feed, water_rich), outs=(distillate_0, 'water'),
        x_bot=0.0001, y_top=0.2,
        k=1.2, Rmin=0.01,
        LHK=('Butanol', 'Water'),
        partial_condenser=False,
    )
    mixer = bst.Mixer('mixer', ins=(distillate_0, distillate_1))
    settler = bst.StageEquilibrium(
        'settler',
        ins=mixer-0,
        outs=('butanol_rich', water_rich),
        phases=('L', 'l'),
        top_chemical='Butanol',
        T=310,
    )
    butanol_distiller = bst.BinaryDistillation(
        'butanol_purification_column',
        ins=settler-0,
        outs=(distillate_1, 'butanol'),
        x_bot=0.0001, y_top=0.6,
        k=1.2, Rmin=0.01,
        LHK=('Water', 'Butanol'),
        partial_condenser=False,
    )
    return bst.System.from_units(
        'butanol_purification',
        units=[water_distiller, mixer, settler, butanol_distiller],
        algorithm=algorithm
    )

def create_ethanol_purification_system(algorithm):
    # Rectification of ethanol with the recycle of a molecular sieve
    bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    distilled_beer = bst.Stream(
        'distilled_beer', phase='g', T=386.16, P=212782,
        Water=1403, Ethanol=545.7, units='kmol/hr'
    )
    recycle = bst.Stream('recycle')
    rectifier = bst.MESHDistillation(
        'rectifier',
        ins=(distilled_beer, recycle),
        LHK=('Ethanol', 'Water'),
        P=212782,
        N_stages=20,
        feed_stages=(11, 11),
        reflux=2.42,
        boilup=0.4036,
        use_cache=True,
    )
    molecular_sieve = bst.Separator(
        'molecular_sieve',
        ins=rectifier-0,
        outs=(recycle, 'ethanol'),
        split=(2165.14/13356.04, 1280.06/1383.85),
        order=('Ethanol', 'Water'),
        T=115+273.15,
    )
    return bst.System.from_units(
        'ethanol_purification',
        units=[rectifier, molecular_sieve],
        algorithm=algorithm
    )

def create_haber_bosch_system(algorithm, ideal=False):
    # Synthesis loop of ammonia
    chemicals = bst.Chemicals(['N2', 'H2', 'NH3'], cache=True)
    if ideal:
        bst.settings.set_thermo(chemicals, ideal=True)
    else:
        bst.settings.set_thermo(
            chemicals,
            mixture=bst.PRMixture.from_chemicals(chemicals),
            Phi=bst.PRFugacityCoefficients,
        )
    with bst.System('haber_bosch', algorithm=algorithm) as system:
        feed = bst.Stream('feed', H2=3, N2=1, P=300e5, phase='g')
        recycle = bst.Stream('recycle')
        P = 300e5
        preheater = bst.SinglePhaseStage(
            'preheater',
            ins=[feed, recycle],
            T=450 + 273.15,
            P=P,
        )

        @preheater.add_specification(run=True)
        def adjust_fresh_feed():
            feed.imol['N2'] = 1 - recycle.imol['N2']
            feed.imol['H2'] = 3 - recycle.imol['H2']

        @feed.material_balance
        def fresh_feed_flow_rate():
            f = np.ones(chemicals.size)
            r = np.zeros(chemicals.size)
            v = np.zeros(chemicals.size)
            index = chemicals.indices(['N2', 'H2'])
            v[index] = [1, 3]
            r[index] = [1, 1]
            return ({feed: f, recycle: r}, v)

        reactor = bst.ReactivePhaseStage(
            'reactor',
            ins=preheater-0,
            T=450 + 273.15,
            P=P,
            reaction=bst.Reaction(
                'N2 + H2 -> NH3', reactant='N2', X=0.15,
                correct_atomic_balance=True
            ),
        )
        flash = bst.StageEquilibrium(
            'flash',
            ins=reactor-0,
            outs=('', 'ammonia'),
            T=273.15 - 20,
            P=P - 2e5,
            phases=('g', 'l')
        )
        bst.IsentropicCompressor(
            'compressor',
            ins=flash-0,
            outs=recycle,
            P=P + 2e5
        )
    return system

def create_reactive_distillation_system(algorithm):
    # Esterification of lactic acid with methanol in a distillation column;
    # half of the distillate is flashed off, condensed, and recycled
    bst.settings.set_thermo(
        ['Water', 'LacticAcid', 'MethylLactate', 'Methanol', 'SuccinicAcid'],
        cache=True
    )

    def esterification_rate(stream): # kmol / hr
        # Half of the liquid holdup is catalyst with a density of 770 kg / m3
        catalyst_mass = 0.5 * stream.source.liquid_holdup_volume * 770
        T = stream.T
        kf = 2.98e4 * exp(-51300 / (R * T))
        kr = 2.74e2 * exp(-47200 / (R * T))
        H2O, La, LaMe, MeOH, _ = stream.mol / stream.F_mol
        return 3600 * (kf * La * MeOH - kr * LaMe * H2O) * catalyst_mass

    P = 0.2 * 101325
    lactic_acid = bst.Stream(
        'lactic_acid', LacticAcid=4.174, Water=5.460, SuccinicAcid=0.531, P=P
    )
    lactic_acid.T = lactic_acid.bubble_point_at_P().T
    methanol = bst.Stream('methanol', Methanol=8., P=P, phase='g')
    methanol.T = methanol.dew_point_at_P().T
    recycle = bst.Stream('recycle', P=P)
    esterification = bst.MESHDistillation(
        'esterification',
        ins=(lactic_acid, methanol, recycle),
        outs=('distillate', 'bottoms'),
        N_stages=5,
        feed_stages=(1, 3, 1),
        reflux=1,
        boilup=1,
        full_condenser=True,
        stage_reactions={
            i: bst.Reaction(
                'LacticAcid + Methanol -> Water + MethylLactate',
                reactant='LacticAcid', rate=esterification_rate
            )
            for i in (1, 2, 3)
        },
        LHK=('Methanol', 'MethylLactate'),
        P=P,
        use_cache=True,
    )
    # The phenomena algorithm does not converge this column by sum rates
    esterification.vle_decomposition = 'bubble point'
    flash = bst.StageEquilibrium(
        'flash', ins=esterification-0, outs=('vapor', 'product'),
        phases=('g', 'l'), B=1, P=P,
    )
    condenser = bst.StageEquilibrium(
        'condenser', ins=flash-0, outs=('', recycle),
        phases=('g', 'l'), B=0, P=P,
    )
    return bst.System.from_units(
        'reactive_distillation', [esterification, flash, condenser], 
        algorithm=algorithm
    )

def create_stripper_system(algorithm):
    bst.settings.set_thermo(['AceticAcid', 'Water', 'MTBE'], cache=True)
    feed = bst.Stream('feed', Water=75, AceticAcid=5, MTBE=20, T=320)
    steam = bst.Stream('steam', Water=100, phase='g', T=390)
    stripper = bst.Stripper(
        'stripper',
        N_stages=5, ins=[feed, steam],
        outs=['vapor', 'liquid'],
        solute="AceticAcid",
    )
    return bst.System.from_units('stripper_system', units=[stripper], algorithm=algorithm)

def create_quench_system(algorithm):
    # A hot vapor is quenched to two phases with cold water and the liquid 
    # recycled from a flash
    bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    vapor = bst.Stream('vapor', Water=60, Ethanol=40, phase='g', T=400)
    water = bst.Stream('water', Water=50, T=300)
    recycle = bst.Stream('recycle')
    mixer = bst.Mixer('mixer', ins=(vapor, water, recycle), rigorous=True)
    flash = bst.StageEquilibrium(
        'flash', ins=mixer-0, outs=('overhead', ''), phases=('g', 'l'), B=1,
    )
    separator = bst.Separator(
        'separator', ins=flash-1, outs=(recycle, 'bottoms'), split=0.3,
    )
    return bst.System.from_units('quench', [mixer, flash, separator], algorithm=algorithm)

def create_rectification_by_weight_system(algorithm):
    # Rectification of ethanol; the reflux and boilup are by weight
    bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    beer = bst.Stream('beer', phase='g', T=386.16, P=212782, Water=1403, Ethanol=545.7)
    recycle = bst.Stream('recycle')
    rectifier = bst.MESHDistillation(
        'rectifier', ins=(beer, recycle), LHK=('Ethanol', 'Water'), P=212782,
        N_stages=10, feed_stages=(6, 6), reflux=2.42, boilup=0.4036, 
        specifications_by_weight=True, use_cache=True,
    )
    molecular_sieve = bst.Separator(
        'molecular_sieve', ins=rectifier-0, outs=(recycle, 'ethanol'),
        split=dict(Ethanol=0.16, Water=0.92), T=115 + 273.15,
    )
    return bst.System.from_units(
        'rectification_by_weight', [rectifier, molecular_sieve], algorithm=algorithm
    )

# %% Agreement between algorithms and solution time

def simulate(create_system, algorithm, **kwargs):
    bst.F.set_flowsheet(algorithm.replace(' ', '_'), new=True)
    system = create_system(algorithm, **kwargs)
    for unit in system.units:
        if isinstance(unit, bst.MultiStageEquilibrium):
            unit.algorithms = 'phenomena'
            # Accelerated iteration is not used with reactions
            unit.methods = ['fixed-point' if unit.stage_reactions else unit.default_methods['phenomena']]
    system.set_tolerance(
        rmol=1e-6, mol=1e-6, subsystems=True, method='fixed-point', maxiter=500
    )
    start = perf_counter()
    with catch_warnings():
        # Unit operations must not be run sequentially in place of a
        # phenomena-based iteration
        filterwarnings('error', message='phenomena-based iteration failed')
        system.simulate(design_and_cost=False)
        time = perf_counter() - start
        if algorithm == 'phenomena based' and system.recycle:
            system.run_phenomena() # Solution must not change
    return system, time

def assert_agreement(sequential_modular, phenomena_based):
    units = {i.ID: i for i in phenomena_based.units}
    feed_flow = sum([i.F_mol for i in sequential_modular.feeds])
    for unit in sequential_modular.units:
        for expected, actual in zip(unit.outs, units[unit.ID].outs):
            assert_allclose(
                actual.mol, expected.mol, rtol=1e-3, atol=1e-5 * feed_flow,
                err_msg=f'flow rates of {unit.ID}-{unit.outs.index(expected)}'
            )
            if expected.isempty(): continue
            assert_allclose(
                actual.T, expected.T, atol=1e-2,
                err_msg=f'temperature of {unit.ID}-{unit.outs.index(expected)}'
            )

def benchmark(name, create_system, **kwargs):
    for algorithm in algorithms: simulate(create_system, algorithm, **kwargs) # Compile
    systems = []
    solution_times[name] = times = {}
    for algorithm in algorithms:
        system, time = simulate(create_system, algorithm, **kwargs)
        times[algorithm] = (system._iter, time)
        systems.append(system)
    assert_agreement(*systems)
    return systems

# %% Tests

def test_acetic_acid_simple_system():
    benchmark('acetic acid simple', create_acetic_acid_simple_system)

def test_acetic_acid_simple_ideal_system():
    benchmark('acetic acid simple (ideal)', create_acetic_acid_simple_system, ideal=True)

def test_acetic_acid_complex_system():
    benchmark('acetic acid complex', create_acetic_acid_complex_system)

def test_acetic_acid_complex_ideal_system():
    benchmark('acetic acid complex (ideal)', create_acetic_acid_complex_system, ideal=True)

def test_acetic_acid_shortcut_system():
    benchmark('acetic acid shortcut', create_acetic_acid_shortcut_system)

def test_acetic_acid_shortcut_ideal_system():
    benchmark('acetic acid shortcut (ideal)', create_acetic_acid_shortcut_system, ideal=True)

def test_butanol_purification_system():
    benchmark('butanol purification', create_butanol_purification_system)

def test_ethanol_purification_system():
    benchmark('ethanol purification', create_ethanol_purification_system)

def test_haber_bosch_system():
    sm, po = benchmark('Haber-Bosch', create_haber_bosch_system)
    for system in (sm, po):
        ammonia = system.flowsheet.stream.ammonia
        assert_allclose(ammonia.imol['NH3'], 0.3, rtol=1e-6)

def test_haber_bosch_ideal_system():
    benchmark('Haber-Bosch (ideal)', create_haber_bosch_system, ideal=True)

def test_reactive_distillation_system():
    sm, po = benchmark('reactive distillation', create_reactive_distillation_system)
    for system in (sm, po):
        streams = system.flowsheet.stream
        produced = sum([i.imol['MethylLactate'] for i in system.products])
        reacted = streams.lactic_acid.imol['LacticAcid'] - sum([i.imol['LacticAcid'] for i in system.products])
        assert produced > 0.1
        assert_allclose(produced, reacted, rtol=1e-3)

def test_reactive_distillation_system_homotopy_continuation():
    # Homotopy continuation is an option for systems with reactive stages
    homotopies = []
    continuation = flx.conditional_homotopy_continuation
    def track(f, *args, **kwargs):
        def iterate(x, homotopy):
            homotopies.append(homotopy)
            return f(x, homotopy)
        return continuation(iterate, *args, **kwargs)
    
    def with_homotopy(create_system):
        def create(algorithm):
            system = create_system(algorithm)
            assert not system.homotopy_continuation
            system.homotopy_continuation = True
            return system
        return create
    
    flx.conditional_homotopy_continuation = track
    try: 
        system, _ = simulate(with_homotopy(create_reactive_distillation_system), 'phenomena based')
        assert homotopies[0] == 0. and homotopies[-1] == 1.
    finally: 
        flx.conditional_homotopy_continuation = continuation
    sm, _ = simulate(create_reactive_distillation_system, 'sequential modular')
    assert_agreement(sm, system)

def test_quench_system():
    sm, po = benchmark('quench', create_quench_system)
    for system in (sm, po): 
        assert system.flowsheet.unit.mixer.outs[0].phases == ('g', 'l')

def test_rectification_by_weight_system():
    sm, po = benchmark('rectification by weight', create_rectification_by_weight_system)
    MW = po.units[0].chemicals.MW
    top, bottom = po.flowsheet.unit.rectifier.stages[-1].partition.outs
    assert_allclose((top.mol * MW).sum() / (bottom.mol * MW).sum(), 0.4036, rtol=1e-4)

def test_stripper_system():
    sm, po = benchmark('stripper', create_stripper_system)
    po.run_phenomena() # Without recycle, it does not run in the simulation
    assert_agreement(sm, po)

if __name__ == '__main__':
    test_trivial_lle_case()
    test_trivial_vle_case()
    test_trivial_liquid_extraction_case()
    test_trivial_distillation_case()
    test_simple_acetic_acid_separation_no_recycle()
    test_acetic_acid_simple_system()
    test_acetic_acid_simple_ideal_system()
    test_acetic_acid_complex_system()
    test_acetic_acid_complex_ideal_system()
    test_acetic_acid_shortcut_system()
    test_acetic_acid_shortcut_ideal_system()
    test_butanol_purification_system()
    test_ethanol_purification_system()
    test_haber_bosch_system()
    test_haber_bosch_ideal_system()
    test_reactive_distillation_system()
    test_reactive_distillation_system_homotopy_continuation()
    test_quench_system()
    test_rectification_by_weight_system()
    test_stripper_system()
    print(f"{'Flowsheet':<30}{'Sequential modular':>22}{'Phenomena based':>22}")
    for name, times in solution_times.items():
        row = ''.join([f"{f'{i} iter, {t:.2f} s':>22}" for i, t in times.values()])
        print(f"{name:<30}{row}")
