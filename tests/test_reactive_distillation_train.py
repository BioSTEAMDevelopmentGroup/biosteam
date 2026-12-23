# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Tests for the recovery of lactic acid by reactive distillation with methanol:
an esterification column, a hydrolysis column, and a methanol recovery column
with methanol recycle. Conditions and targets are from the methanol system
(Tables 1, 2, 7, and 8) in:

Su, C.-Y.; Yu, C.-C.; Chien, I.-L.; Ward, J. D. Plant-Wide Economic Comparison
of Lactic Acid Recovery Processes by Reactive Distillation with Different
Alcohols. Ind. Eng. Chem. Res. 2013, 52, 11070-11083.

The preconcentrator is not included. Stage 0 is the condenser and the last
stage is the reboiler. Duties and flow rates that are specified scale with 
the mass of the feed.

Heats of formation of liquid lactic acid and methyl lactate at 298.15 K are
from combustion calorimetry of the L-enantiomers:

Emel'yanenko, V. N.; Verevkin, S. P.; Schick, C.; Stepurko, E. N.; Roganov,
G. N.; Georgieva, M. K. The Thermodynamic Properties of S-Lactic Acid.
Russ. J. Phys. Chem. A 2010, 84, 1491-1497.

Verevkin, S. P.; Emel'yanenko, V. N.; Pimerzin, A. A.; Yermalayeu, A. V.
How Much Different Are Thermochemical Properties of Enantiomers and Their
Racemates? Thermochemical Properties of Enantiopure and Racemate of Methyl-
and Butyl Lactates. J. Chem. Phys. 2018, 149, 054506.

"""
import pytest
import biosteam as bst
import thermosteam as tmo
import numpy as np
from math import exp, pi
from time import perf_counter
from thermosteam.constants import R
from thermosteam.equilibrium import UNIFAC2ActivityCoefficients

atm = 101325. # Pa

#: dict[str, tuple[int, float]] Number of iterations and solution time [s] of
#: the simplified train by algorithm.
solution_times = {}

# Lactic acid feed to the esterification column in the paper
lactic_acid_feed = dict(LacticAcid=4.174, Water=5.460, SuccinicAcid=0.531) # kmol / hr
lactic_acid_feed_mass = 537.05 # kg / hr

# Distillate of the esterification column in the paper (26.298 kmol / hr), with
# the composition estimated by mass balance at 99% conversion of lactic acid
ester_feed = dict(MethylLactate=4.132, Water=9.600, Methanol=12.563) # kmol / hr
hydrolysis_water = 14. # kmol / hr
hydrolysis_feed_mass = 1257.9 # kg / hr; ester and water feeds

# Distillate of the hydrolysis column in the paper (33.659 kmol / hr)
recovery_feed = dict(Methanol=16.695, Water=16.964) # kmol / hr

# Specifications per kg of feed
methanol_per_feed = 16.695 / lactic_acid_feed_mass # kmol methanol / kg lactic acid feed
hydrolysis_reboiler_duty = 520.453 * 3600 / hydrolysis_feed_mass # kJ / kg feed

# Reflux ratios estimated from the condenser duties and distillate flow rates
esterification_reflux = 0.14

# Reboiler temperature of the esterification column [K]; it sets how much 
# methyl lactate is left with the heavy impurity in the bottoms. The reboiler
# duty of the paper is not used because it depends on the property package.
esterification_reboiler_temperature = 157.5 + 273.15
hydrolysis_reflux = 0.35
recovery_reflux = 1.0
recovery_bottoms_to_feed = 16.958 / 33.631 # Bottoms and total product in the paper

# Constant catalyst mass on each reactive tray [kg]: half of the liquid
# holdup at a weir height of 4 in. with a catalyst density of 770 kg / m3
weir_height = 0.1016 # m
esterification_catalyst = 0.5 * (pi / 4 * 0.601**2 * weir_height) * 770
hydrolysis_catalyst = 0.5 * (pi / 4 * 0.413**2 * weir_height) * 770

def set_thermo(simplified=False):
    # UNIFAC 2.0 activity coefficients with an ideal gas. The boiling point 
    # of succinic acid is by the vapor pressure model; the one in the 
    # databank (507 K) is where it decomposes.
    SuccinicAcid = tmo.Chemical('SuccinicAcid', Tb=591.25)
    # Heats of formation of the liquids at 298.15 K [J / mol]. Lactic acid: 
    # crystal (-700.1 kJ / mol) plus fusion (14.7 kJ / mol), Emel'yanenko et 
    # al. (2010). Methyl lactate: Verevkin et al. (2018).
    LacticAcid = tmo.Chemical('LacticAcid', Hf=-685.4e3)
    MethylLactate = tmo.Chemical('MethylLactate', Hf=-647.3e3)
    if simplified:
        # Ideal mixing energies and no oligomers
        chemicals = tmo.Chemicals(['Water', 'Methanol', LacticAcid, MethylLactate, SuccinicAcid])
        bst.settings.set_thermo(tmo.Thermo(chemicals, Gamma=UNIFAC2ActivityCoefficients))
        return
    Water = tmo.Chemical('Water')
    # Pure component properties of the dimer are those of an isomer in the
    # databank; the trimer is a copy. The heat of oligomerization is neglected.
    DilacticAcid = tmo.Chemical('DilacticAcid', search_ID='Dilactic acid')
    DilacticAcid.UNIFAC.set_group_counts_by_name({'CH3': 2, 'CH': 2, 'OH': 1, 'COOH': 1, 'COO': 1})
    DilacticAcid.Hf = 2 * LacticAcid.Hf - Water.Hf
    TrilacticAcid = DilacticAcid.copy('TrilacticAcid', formula='C9H14O7')
    TrilacticAcid.UNIFAC.set_group_counts_by_name({'CH3': 3, 'CH': 3, 'OH': 1, 'COOH': 1, 'COO': 2})
    TrilacticAcid.Hf = DilacticAcid.Hf + LacticAcid.Hf - Water.Hf
    chemicals = tmo.Chemicals([
        Water, 'Methanol', LacticAcid, MethylLactate, SuccinicAcid,
        DilacticAcid, TrilacticAcid,
    ])
    bst.settings.set_thermo(tmo.Thermo(chemicals, pkg='UNIFAC2'))

def create_reactions(catalyst_mass, hydrolysis=False):
    # Kinetics from Tables 1 and 2 of the paper in kmol / (kg-catalyst s);
    # rates are returned in kmol / hr of the reactant. The catalyst mass is
    # constant (the liquid holdup of the tray is disregarded). Lactic acid 
    # only oligomerizes if the oligomers are in the property package.
    chemicals = bst.settings.chemicals
    Gamma = bst.settings.get_thermo().Gamma(chemicals)
    Water, Methanol, LacticAcid, MethylLactate = chemicals.indices(
        ['Water', 'Methanol', 'LacticAcid', 'MethylLactate']
    )
    capacity = 3600 * catalyst_mass # kg-catalyst s / hr

    def esterification(stream):
        # Lactic acid + methanol <-> methyl lactate + water, by activity
        F_mol = stream.F_mol
        if not F_mol: return 0. # Without liquid, there is no reaction
        T = stream.T
        x = stream.mol.to_array() / F_mol
        a = Gamma(x, T) * x
        kf = 2.98e4 * exp(-51300 / (R * T))
        kr = 2.74e2 * exp(-47200 / (R * T))
        return capacity * (kf * a[LacticAcid] * a[Methanol] - kr * a[MethylLactate] * a[Water])

    def ester_hydrolysis(stream):
        return -esterification(stream)

    if hydrolysis:
        main_reaction = bst.Reaction(
            'MethylLactate + Water -> LacticAcid + Methanol',
            reactant='MethylLactate', rate=ester_hydrolysis,
        )
    else:
        main_reaction = bst.Reaction(
            'LacticAcid + Methanol -> MethylLactate + Water',
            reactant='LacticAcid', rate=esterification,
        )
    if 'DilacticAcid' not in chemicals.IDs: return main_reaction
    DilacticAcid, TrilacticAcid = chemicals.indices(['DilacticAcid', 'TrilacticAcid'])
    
    def dimerization(stream):
        # 2 lactic acid <-> dilactic acid + water, by mol fraction; two
        # lactic acids are consumed per reaction
        F_mol = stream.F_mol
        if not F_mol: return 0.
        T = stream.T
        x = stream.mol.to_array() / F_mol
        kf = 1.10e1 * exp(-52000 / (R * T))
        kr = 5.54e1 * exp(-52000 / (R * T))
        return 2 * capacity * (kf * x[LacticAcid] * x[LacticAcid] - kr * x[DilacticAcid] * x[Water])

    def trimerization(stream):
        # Dilactic acid + lactic acid <-> trilactic acid + water, by mol fraction
        F_mol = stream.F_mol
        if not F_mol: return 0.
        T = stream.T
        x = stream.mol.to_array() / F_mol
        kf = 4.56e-1 * exp(-50800 / (R * T))
        kr = 2.28e1 * exp(-50800 / (R * T))
        return capacity * (kf * x[DilacticAcid] * x[LacticAcid] - kr * x[TrilacticAcid] * x[Water])

    return bst.ParallelReaction([
        main_reaction,
        bst.Reaction('2 LacticAcid -> DilacticAcid + Water',
                     reactant='LacticAcid', rate=dimerization),
        bst.Reaction('DilacticAcid + LacticAcid -> TrilacticAcid + Water',
                     reactant='DilacticAcid', rate=trimerization),
    ])

def create_esterification_column(lactic_acid, methanol, outs=('esters', 'heavies')):
    # 21 stages at 0.2 atm; lactic acid is fed to stage 1 and methanol to
    # stage 19; stages 1 to 19 are reactive
    return bst.MESHDistillation(
        'esterification', ins=(lactic_acid, methanol), outs=outs,
        N_stages=21, feed_stages=(1, 19), P=0.2 * atm,
        full_condenser=True, reflux=esterification_reflux,
        stage_specifications={-1: ('Temperature', esterification_reboiler_temperature)},
        stage_reactions={
            i: create_reactions(esterification_catalyst) for i in range(1, 20)
        },
        algorithms=('inside out lle/rxn',),
        LHK=('MethylLactate', 'LacticAcid'),
        use_cache=True,
    )

def create_hydrolysis_column(esters, water, outs=('alcohol', 'lactic_acid_product'), N_stages=89):
    # 89 stages at 1 atm; esters are fed to stage 32 and water to the
    # reboiler; stages 1 to 87 are reactive. With fewer stages, the esters 
    # are fed at the same relative height and the total catalyst is the same.
    catalyst = hydrolysis_catalyst * 87 / (N_stages - 2)
    column = bst.MESHDistillation(
        'hydrolysis', ins=(esters, water), outs=outs,
        N_stages=N_stages, feed_stages=(round(32 * N_stages / 89), N_stages - 1), P=atm,
        full_condenser=True, reflux=hydrolysis_reflux,
        stage_specifications={-1: ('Duty', hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass))},
        stage_reactions={
            i: create_reactions(catalyst, hydrolysis=True) for i in range(1, N_stages - 1)
        },
        algorithms=('inside out lle/rxn',),
        LHK=('Water', 'LacticAcid'),
        use_cache=True,
    )

    @column.add_specification(run=True)
    def adjust_reboiler_duty():
        column.stages[-1].Q = hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass)

    return column

def create_recovery_column(alcohol, outs=('methanol_recycle', 'wastewater')):
    # 21 stages at 1 atm with the feed on stage 15
    return bst.MESHDistillation(
        'methanol_recovery', ins=alcohol, outs=outs,
        N_stages=21, feed_stages=(15,), P=atm,
        full_condenser=True, reflux=recovery_reflux,
        bottoms_product_to_feed=recovery_bottoms_to_feed,
        algorithms=('inside out',),
        LHK=('Methanol', 'Water'),
        use_cache=True,
    )

def test_esterification_column():
    bst.F.set_flowsheet('lactic_acid_esterification_column')
    set_thermo()
    lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
    # Fresh methanol with the recycle in the paper
    methanol = bst.Stream('methanol', Methanol=16.695, Water=0.167, T=64.8 + 273.15, P=atm)
    esterification = create_esterification_column(lactic_acid, methanol)
    esterification.simulate()
    assert esterification.residual() < 1e-6

    # Paper: 99% conversion of lactic acid and 0.564 kmol / hr of bottoms
    esters, heavies = esterification.outs
    feed = lactic_acid.imol['LacticAcid']
    conversion = 1 - (esters.imol['LacticAcid'] + heavies.imol['LacticAcid']) / feed
    assert conversion > 0.9
    assert esters.imol['MethylLactate'] > 0.85 * feed
    assert heavies.F_mol < 2.
    assert heavies.imol['SuccinicAcid'] > 0.9 * lactic_acid.imol['SuccinicAcid']

def test_hydrolysis_column():
    bst.F.set_flowsheet('methyl_lactate_hydrolysis_column')
    set_thermo()
    esters = bst.Stream('esters', **ester_feed, P=atm)
    esters.T = esters.bubble_point_at_P().T
    water = bst.Stream('water', Water=hydrolysis_water, T=30 + 273.15, P=atm)
    hydrolysis = create_hydrolysis_column(esters, water)
    hydrolysis.simulate()
    assert hydrolysis.residual() < 1e-6

    # Paper: 99% conversion of methyl lactate; 33.659 kmol / hr of
    # distillate and 6.639 kmol / hr of bottoms
    alcohol, product = hydrolysis.outs
    feed = esters.imol['MethylLactate']
    conversion = 1 - (alcohol.imol['MethylLactate'] + product.imol['MethylLactate']) / feed
    assert conversion > 0.9
    assert alcohol.imol['Methanol'] > 0.95 * (esters.imol['Methanol'] + conversion * feed)
    lactic_acid_equivalents = (
        product.imol['LacticAcid']
        + 2 * product.imol['DilacticAcid']
        + 3 * product.imol['TrilacticAcid']
    )
    assert lactic_acid_equivalents > 0.85 * feed

def test_methanol_recovery_column():
    bst.F.set_flowsheet('methanol_recovery_column')
    set_thermo()
    alcohol = bst.Stream('alcohol', **recovery_feed, P=atm)
    alcohol.T = alcohol.bubble_point_at_P().T
    recovery = create_recovery_column(alcohol)
    recovery.simulate()
    assert recovery.residual() < 1e-6

    # Paper: 99 mol % methanol in the distillate and 99 mol % water in the bottoms
    methanol_recycle, wastewater = recovery.outs
    assert methanol_recycle.imol['Methanol'] / methanol_recycle.F_mol > 0.98
    assert wastewater.imol['Water'] / wastewater.F_mol > 0.98

def test_methanol_recovery_column_with_new_chemicals():
    # The chemicals in the feed change between runs, as in the first recycle
    # loops of the train
    bst.F.set_flowsheet('methanol_recovery_column_with_new_chemicals')
    set_thermo()
    alcohol = bst.Stream('alcohol', Water=8.36, DilacticAcid=1e-6, TrilacticAcid=1e-6, P=atm)
    alcohol.T = alcohol.bubble_point_at_P().T
    recovery = create_recovery_column(alcohol)
    recovery.run()
    alcohol.empty()
    alcohol.imol['Methanol', 'Water', 'MethylLactate', 'LacticAcid'] = [16.695, 16.964, 1e-4, 1e-5]
    alcohol.T = alcohol.bubble_point_at_P().T
    recovery.run()
    assert recovery.residual() < 1e-6
    methanol_recycle, wastewater = recovery.outs
    assert methanol_recycle.imol['Methanol'] / methanol_recycle.F_mol > 0.98
    assert wastewater.imol['Water'] / wastewater.F_mol > 0.98

def create_reactive_distillation_train(algorithm='sequential modular', hydrolysis_stages=89):
    lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
    fresh_methanol = bst.Stream('fresh_methanol', Methanol=1., P=atm)
    methanol_recycle = bst.Stream('methanol_recycle', P=atm)
    water = bst.Stream('water', Water=hydrolysis_water, T=30 + 273.15, P=atm)
    with bst.System('reactive_distillation_train', algorithm=algorithm) as system:
        mixer = bst.Mixer('methanol_mixer', ins=(fresh_methanol, methanol_recycle))

        @mixer.add_specification(run=True, prioritize=True)
        def adjust_fresh_methanol():
            # The methanol fed to the esterification column is constant
            # per kg of lactic acid feed
            methanol = methanol_per_feed * lactic_acid.F_mass
            fresh_methanol.imol['Methanol'] = max(methanol - methanol_recycle.imol['Methanol'], 0.)

        chemicals = bst.settings.chemicals
        @fresh_methanol.material_balance
        def fresh_methanol_flow_rate():
            # The same specification as an equation for phenomena-based systems
            index = chemicals.index('Methanol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = methanol_per_feed * lactic_acid.F_mass
            return ({fresh_methanol: np.ones(chemicals.size), methanol_recycle: recycled}, total)

        esterification = create_esterification_column(lactic_acid, mixer-0)
        pump = bst.Pump('ester_pump', ins=esterification-0, P=atm)
        hydrolysis = create_hydrolysis_column(pump-0, water, N_stages=hydrolysis_stages)
        create_recovery_column(hydrolysis-0, outs=(methanol_recycle, 'wastewater'))
    return system

def create_simplified_reactive_distillation_train(algorithm='sequential modular'):
    # Ideal mixing energies, no oligomerization, 60 stages in the hydrolysis
    # column, and looser tolerances in the columns
    set_thermo(simplified=True)
    system = create_reactive_distillation_train(algorithm, hydrolysis_stages=60)
    for unit in system.units:
        if isinstance(unit, bst.MESHDistillation): unit.tolerance = unit.relative_tolerance = 1e-3
    # Accelerated iteration takes several times more iterations in this column
    system.flowsheet.unit.hydrolysis.methods = ['fixed-point']
    return system

@pytest.mark.slow
def test_reactive_distillation_train():
    bst.F.set_flowsheet('lactic_acid_reactive_distillation_train')
    set_thermo()
    system = create_reactive_distillation_train()
    units, streams = system.flowsheet.unit, system.flowsheet.stream
    esterification, hydrolysis, recovery = units.esterification, units.hydrolysis, units.methanol_recovery
    mixer, lactic_acid = units.methanol_mixer, streams.lactic_acid
    fresh_methanol, methanol_recycle = streams.fresh_methanol, streams.methanol_recycle
    system.simulate()
    for column in (esterification, hydrolysis, recovery):
        assert column.residual() < 1e-6

    # Methanol to the esterification column is at the target
    methanol = methanol_per_feed * lactic_acid.F_mass
    np.testing.assert_allclose(mixer.outs[0].imol['Methanol'], methanol, rtol=1e-3)

    # Paper: 0.2 kmol / hr of fresh methanol; 99% conversion in both reactive
    # columns; 99 mol % methanol recycled
    assert fresh_methanol.imol['Methanol'] < 1.
    assert methanol_recycle.imol['Methanol'] / methanol_recycle.F_mol > 0.98
    product = hydrolysis.outs[1]
    lactic_acid_equivalents = (
        product.imol['LacticAcid']
        + 2 * product.imol['DilacticAcid']
        + 3 * product.imol['TrilacticAcid']
    )
    assert lactic_acid_equivalents > 0.8 * lactic_acid.imol['LacticAcid']

@pytest.mark.slow
def test_simplified_reactive_distillation_train():
    bst.F.set_flowsheet('simplified_reactive_distillation_train')
    system = create_simplified_reactive_distillation_train()
    units, streams = system.flowsheet.unit, system.flowsheet.stream
    system.simulate()
    for column in (units.esterification, units.hydrolysis, units.methanol_recovery):
        assert column.residual() < 1e-4

    # Methanol to the esterification column is at the target
    lactic_acid = streams.lactic_acid
    methanol = methanol_per_feed * lactic_acid.F_mass
    np.testing.assert_allclose(units.methanol_mixer.outs[0].imol['Methanol'], methanol, rtol=1e-3)
    
    # Over 90% of the lactic acid is recovered and 99 mol % methanol is recycled
    methanol_recycle = streams.methanol_recycle
    assert methanol_recycle.imol['Methanol'] / methanol_recycle.F_mol > 0.98
    assert units.hydrolysis.outs[1].imol['LacticAcid'] > 0.9 * lactic_acid.imol['LacticAcid']

@pytest.mark.skip(reason='phenomena-based iterations do not converge for this flowsheet yet')
def test_simplified_reactive_distillation_train_phenomena_based():
    # The sequential modular and phenomena-based algorithms must agree; the
    # solution time of each is saved in `solution_times`
    systems = []
    for algorithm in ('sequential modular', 'phenomena based'):
        bst.F.set_flowsheet(algorithm.replace(' ', '_'), new=True)
        system = create_simplified_reactive_distillation_train(algorithm)
        system.set_tolerance(rmol=1e-4, mol=1e-4)
        start = perf_counter()
        system.simulate()
        solution_times[algorithm] = (system._iter, perf_counter() - start)
        systems.append(system)
    sm, po = systems
    # The recycle is set by the methanol specification and converges before
    # the columns do; a solution must hold through more iterations
    for i in range(20): po.run_phenomena()
    units = po.flowsheet.unit
    feed_flow = sum([i.F_mol for i in sm.feeds])
    for unit in sm.units:
        for expected, actual in zip(unit.outs, units[unit.ID].outs):
            np.testing.assert_allclose(
                actual.mol, expected.mol, rtol=1e-2, atol=1e-3 * feed_flow,
                err_msg=f'flow rates of {unit.ID}-{unit.outs.index(expected)}'
            )

if __name__ == '__main__':
    test_esterification_column()
    test_hydrolysis_column()
    test_methanol_recovery_column()
    test_methanol_recovery_column_with_new_chemicals()
    # test_reactive_distillation_train()
    # test_simplified_reactive_distillation_train()
