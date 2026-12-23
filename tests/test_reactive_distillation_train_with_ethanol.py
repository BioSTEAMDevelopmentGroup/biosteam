# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Tests for the recovery of lactic acid by reactive distillation with ethanol:
an esterification column, a hydrolysis column, an extractive distillation
column that recovers ethanol with ethylene glycol, and a glycol recovery
column, with ethanol and glycol recycle. Conditions and targets are from the
ethanol system (Tables 1, 9, and 10) in:

Su, C.-Y.; Yu, C.-C.; Chien, I.-L.; Ward, J. D. Plant-Wide Economic Comparison
of Lactic Acid Recovery Processes by Reactive Distillation with Different
Alcohols. Ind. Eng. Chem. Res. 2013, 52, 11070-11083.

The preconcentrator is not included and lactic acid does not oligomerize.
Stage 0 is the condenser and the last stage is the reboiler. The pressure of
each column is linear from the top to the bottoms pressure in the paper.
Duties and flow rates that are specified scale with the mass of the feed.
The recycled glycol is cooled to 60 degC, which closes the energy balance of
the extractive distillation column in the paper (the cooler is not in the
paper).

The heat of formation of liquid lactic acid at 298.15 K is from combustion
calorimetry of the L-enantiomer:

Emel'yanenko, V. N.; Verevkin, S. P.; Schick, C.; Stepurko, E. N.; Roganov,
G. N.; Georgieva, M. K. The Thermodynamic Properties of S-Lactic Acid.
Russ. J. Phys. Chem. A 2010, 84, 1491-1497.

"""
import pytest
import biosteam as bst
import thermosteam as tmo
import numpy as np
from math import exp, pi
from thermosteam.constants import R
from thermosteam.equilibrium import UNIFAC2ActivityCoefficients

atm = 101325. # Pa

# Lactic acid feed to the esterification column in the paper
lactic_acid_feed = dict(LacticAcid=4.174, Water=5.460, SuccinicAcid=0.531) # kmol / hr
lactic_acid_feed_mass = 537.05 # kg / hr

# Distillate of the esterification column in the paper
ester_feed = dict(EthylLactate=4.020, Water=9.538, Ethanol=12.665, LacticAcid=0.053) # kmol / hr
hydrolysis_water = 6. # kmol / hr
hydrolysis_feed_mass = 1343.0 # kg / hr; ester and water feeds

# Distillate of the hydrolysis column in the paper (25.685 kmol / hr at 
# 64.8 mol % ethanol)
alcohol_feed = dict(Ethanol=16.64, Water=9.04) # kmol / hr

# Glycol fed to the extractive distillation column and bottoms of that 
# column in the paper
glycol_feed = dict(EthyleneGlycol=20.001, Water=0.201) # kmol / hr
wet_glycol_feed = dict(EthyleneGlycol=20.002, Water=8.861) # kmol / hr
glycol_temperature = 60 + 273.15 # K

# Specifications per kg of feed
ethanol_per_feed = 16.688 / lactic_acid_feed_mass # kmol ethanol / kg lactic acid feed
glycol_per_feed = 20.001 / lactic_acid_feed_mass # kmol ethylene glycol / kg lactic acid feed
hydrolysis_reboiler_duty = 384.787 * 3600 / hydrolysis_feed_mass # kJ / kg feed

# Reflux ratios estimated from the condenser duties and distillate flow rates
esterification_reflux = 0.20
hydrolysis_reflux = 0.08
extractive_distillation_reflux = 0.15
glycol_recovery_reflux = 0.55

# Reboiler temperature of the esterification column [K]; it sets how much 
# ethyl lactate is left with the heavy impurity in the bottoms (229.6 degC
# in the paper).
esterification_reboiler_temperature = 157.5 + 273.15

# Bottoms and total product in the paper
extractive_distillation_bottoms_to_feed = 28.863 / 45.684
glycol_recovery_bottoms_to_feed = 20.119 / 28.864

# Constant catalyst mass on each reactive tray [kg]: half of the liquid
# holdup at a weir height of 4 in. with a catalyst density of 770 kg / m3
weir_height = 0.1016 # m
esterification_catalyst = 0.5 * (pi / 4 * 0.666**2 * weir_height) * 770
hydrolysis_catalyst = 0.5 * (pi / 4 * 0.384**2 * weir_height) * 770

def set_thermo():
    # UNIFAC 2.0 activity coefficients with ideal mixing energies and an 
    # ideal gas. The boiling point of succinic acid is by the vapor pressure
    # model; the one in the databank (507 K) is where it decomposes.
    SuccinicAcid = tmo.Chemical('SuccinicAcid', Tb=591.25)
    # Heat of formation of the liquid at 298.15 K [J / mol]: crystal (-700.1
    # kJ / mol) plus fusion (14.7 kJ / mol), Emel'yanenko et al. (2010)
    LacticAcid = tmo.Chemical('LacticAcid', Hf=-685.4e3)
    chemicals = tmo.Chemicals(['Water', 'Ethanol', LacticAcid, 'EthylLactate', SuccinicAcid, 'EthyleneGlycol'])
    bst.settings.set_thermo(tmo.Thermo(chemicals, Gamma=UNIFAC2ActivityCoefficients))

def create_reaction(catalyst_mass, hydrolysis=False):
    # Kinetics from Table 1 of the paper in kmol / (kg-catalyst s); rates 
    # are returned in kmol / hr of the reactant. The catalyst mass is
    # constant (the liquid holdup of the tray is disregarded).
    chemicals = bst.settings.chemicals
    Water, Ethanol, LacticAcid, EthylLactate = chemicals.indices(
        ['Water', 'Ethanol', 'LacticAcid', 'EthylLactate']
    )
    capacity = 3600 * catalyst_mass # kg-catalyst s / hr

    def esterification(stream):
        # Lactic acid + ethanol <-> ethyl lactate + water, by mol fraction
        F_mol = stream.F_mol
        if not F_mol: return 0. # Without liquid, there is no reaction
        T = stream.T
        x = stream.mol.to_array() / F_mol
        kf = 6.52e3 * exp(-48000 / (R * T))
        kr = 2.72e3 * exp(-48000 / (R * T))
        return capacity * (kf * x[LacticAcid] * x[Ethanol] - kr * x[EthylLactate] * x[Water])

    if hydrolysis:
        return bst.Reaction(
            'EthylLactate + Water -> LacticAcid + Ethanol',
            reactant='EthylLactate', rate=lambda stream: -esterification(stream),
        )
    else:
        return bst.Reaction(
            'LacticAcid + Ethanol -> EthylLactate + Water',
            reactant='LacticAcid', rate=esterification,
        )

def create_esterification_column(lactic_acid, ethanol, outs=('esters', 'heavies')):
    # 29 stages; lactic acid is fed to stage 1 and ethanol to stage 27;
    # stages 1 to 27 are reactive
    return bst.MESHDistillation(
        'esterification', ins=(lactic_acid, ethanol), outs=outs,
        N_stages=29, feed_stages=(1, 27), P=(0.2 * atm, 0.391 * atm),
        full_condenser=True, reflux=esterification_reflux,
        stage_specifications={-1: ('Temperature', esterification_reboiler_temperature)},
        stage_reactions={
            i: create_reaction(esterification_catalyst) for i in range(1, 28)
        },
        algorithms=('inside out lle/rxn',),
        methods=['fixed-point'], # Accelerated iteration takes several times more iterations
        LHK=('EthylLactate', 'LacticAcid'),
        use_cache=True,
    )

def create_hydrolysis_column(esters, water, outs=('alcohol', 'lactic_acid_product')):
    # 29 stages; esters are fed to stage 7 and water to the reboiler;
    # stages 1 to 27 are reactive
    column = bst.MESHDistillation(
        'hydrolysis', ins=(esters, water), outs=outs,
        N_stages=29, feed_stages=(7, 28), P=(atm, 1.198 * atm),
        full_condenser=True, reflux=hydrolysis_reflux,
        stage_specifications={-1: ('Duty', hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass))},
        stage_reactions={
            i: create_reaction(hydrolysis_catalyst, hydrolysis=True) for i in range(1, 28)
        },
        algorithms=('inside out lle/rxn',),
        methods=['fixed-point'],
        LHK=('Water', 'LacticAcid'),
        use_cache=True,
    )

    @column.add_specification(run=True)
    def adjust_reboiler_duty():
        column.stages[-1].Q = hydrolysis_reboiler_duty * (esters.F_mass + water.F_mass)

    return column

def create_extractive_distillation_column(glycol, alcohol, outs=('ethanol_recycle', 'wet_glycol')):
    # 36 stages; glycol is fed to stage 10 and the alcohol to stage 26
    return bst.MESHDistillation(
        'extractive_distillation', ins=(glycol, alcohol), outs=outs,
        N_stages=36, feed_stages=(10, 26), P=(atm, 1.758 * atm),
        full_condenser=True, reflux=extractive_distillation_reflux,
        bottoms_product_to_feed=extractive_distillation_bottoms_to_feed,
        algorithms=('inside out',),
        LHK=('Ethanol', 'Water'),
        use_cache=True,
    )

def create_glycol_recovery_column(wet_glycol, outs=('wastewater', 'hot_glycol')):
    # 6 stages with the feed on stage 2
    return bst.MESHDistillation(
        'glycol_recovery', ins=wet_glycol, outs=outs,
        N_stages=6, feed_stages=(2,), P=(atm, 1.08 * atm),
        full_condenser=True, reflux=glycol_recovery_reflux,
        bottoms_product_to_feed=glycol_recovery_bottoms_to_feed,
        algorithms=('inside out',),
        LHK=('Water', 'EthyleneGlycol'),
        use_cache=True,
    )

def test_esterification_column():
    bst.F.set_flowsheet('lactic_acid_esterification_column_with_ethanol')
    set_thermo()
    lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
    # Fresh ethanol with the recycle in the paper
    ethanol = bst.Stream('ethanol', Ethanol=16.688, Water=0.168, T=78.3 + 273.15, P=atm)
    esterification = create_esterification_column(lactic_acid, ethanol)
    esterification.simulate()
    assert esterification.residual() < 1e-6

    # Paper: 99% conversion of lactic acid and 0.594 kmol / hr of bottoms
    esters, heavies = esterification.outs
    feed = lactic_acid.imol['LacticAcid']
    conversion = 1 - (esters.imol['LacticAcid'] + heavies.imol['LacticAcid']) / feed
    assert conversion > 0.9
    assert esters.imol['EthylLactate'] > 0.7 * feed
    assert heavies.F_mol < 2.
    assert heavies.imol['SuccinicAcid'] > 0.9 * lactic_acid.imol['SuccinicAcid']

def test_hydrolysis_column():
    bst.F.set_flowsheet('ethyl_lactate_hydrolysis_column')
    set_thermo()
    esters = bst.Stream('esters', **ester_feed, T=46.8 + 273.15, P=atm)
    water = bst.Stream('water', Water=hydrolysis_water, T=30 + 273.15, P=atm)
    hydrolysis = create_hydrolysis_column(esters, water)
    hydrolysis.simulate()
    assert hydrolysis.residual() < 1e-6

    # Paper: 99% conversion of ethyl lactate; 25.685 kmol / hr of
    # distillate and 6.590 kmol / hr of bottoms at 88 wt % lactic acid
    alcohol, product = hydrolysis.outs
    feed = esters.imol['EthylLactate']
    conversion = 1 - (alcohol.imol['EthylLactate'] + product.imol['EthylLactate']) / feed
    assert conversion > 0.9
    assert alcohol.imol['Ethanol'] > 0.95 * (esters.imol['Ethanol'] + conversion * feed)
    assert product.imol['LacticAcid'] > 0.9 * (feed + esters.imol['LacticAcid'])
    assert product.imass['LacticAcid'] > 0.8 * product.F_mass

@pytest.mark.slow
def test_hydrolysis_column_inside_out_rxn():
    # The inside-out algorithm of Wang et al. (Processes 2020, 8, 604) gives 
    # the same column as the default algorithm
    products = []
    for algorithm in ('inside out lle/rxn', 'inside out rxn'):
        bst.F.set_flowsheet('ethyl_lactate_hydrolysis_column_' + algorithm.replace(' ', '_').replace('/', '_'))
        set_thermo()
        esters = bst.Stream('esters', **ester_feed, T=46.8 + 273.15, P=atm)
        water = bst.Stream('water', Water=hydrolysis_water, T=30 + 273.15, P=atm)
        hydrolysis = create_hydrolysis_column(esters, water)
        hydrolysis.algorithms = algorithm
        hydrolysis.methods = ['fixed-point']
        hydrolysis.simulate()
        assert hydrolysis.residual() < 1e-6
        products.append(hydrolysis.outs[1].mol.to_array())
    np.testing.assert_allclose(*products, rtol=1e-3, atol=1e-6)

def test_extractive_distillation_column():
    bst.F.set_flowsheet('ethanol_extractive_distillation_column')
    set_thermo()
    glycol = bst.Stream('glycol', **glycol_feed, T=glycol_temperature, P=atm)
    alcohol = bst.Stream('alcohol', **alcohol_feed, P=atm)
    alcohol.T = alcohol.bubble_point_at_P().T
    extractive_distillation = create_extractive_distillation_column(glycol, alcohol)
    extractive_distillation.simulate()
    assert extractive_distillation.residual() < 1e-6

    # Paper: 99 mol % ethanol in the distillate. The azeotrope is at 89 mol %
    # ethanol.
    ethanol_recycle, wet_glycol = extractive_distillation.outs
    assert ethanol_recycle.imol['Ethanol'] / ethanol_recycle.F_mol > 0.85
    assert wet_glycol.imol['EthyleneGlycol'] > 0.99 * glycol.imol['EthyleneGlycol']

def test_glycol_recovery_column():
    bst.F.set_flowsheet('glycol_recovery_column')
    set_thermo()
    wet_glycol = bst.Stream('wet_glycol', **wet_glycol_feed, T=155.1 + 273.15, P=1.758 * atm)
    glycol_recovery = create_glycol_recovery_column(wet_glycol)
    glycol_recovery.simulate()
    assert glycol_recovery.residual() < 1e-6

    # Paper: 99 mol % water in the distillate and 99 mol % glycol in the bottoms
    wastewater, hot_glycol = glycol_recovery.outs
    assert wastewater.imol['Water'] / wastewater.F_mol > 0.98
    assert hot_glycol.imol['EthyleneGlycol'] / hot_glycol.F_mol > 0.98

def create_reactive_distillation_train(algorithm='sequential modular'):
    lactic_acid = bst.Stream('lactic_acid', **lactic_acid_feed, T=72.5 + 273.15, P=0.2 * atm)
    fresh_ethanol = bst.Stream('fresh_ethanol', Ethanol=1., P=atm)
    ethanol_recycle = bst.Stream('ethanol_recycle', P=atm)
    fresh_glycol = bst.Stream('fresh_glycol', EthyleneGlycol=1., T=30 + 273.15, P=atm)
    glycol_recycle = bst.Stream('glycol_recycle', P=atm)
    water = bst.Stream('water', Water=hydrolysis_water, T=30 + 273.15, P=atm)
    chemicals = bst.settings.chemicals
    with bst.System('reactive_distillation_train_with_ethanol', algorithm=algorithm) as system:
        ethanol_mixer = bst.Mixer('ethanol_mixer', ins=(fresh_ethanol, ethanol_recycle))

        @ethanol_mixer.add_specification
        def do_nothing(): pass # The mixer runs in the specification of the esterification column

        esterification = create_esterification_column(lactic_acid, ethanol_mixer-0)

        @esterification.add_specification(run=True)
        def adjust_fresh_ethanol():
            # The ethanol fed to the esterification column is constant per kg
            # of lactic acid feed
            ethanol = ethanol_per_feed * lactic_acid.F_mass
            fresh_ethanol.imol['Ethanol'] = max(ethanol - ethanol_recycle.imol['Ethanol'], 0.)
            ethanol_mixer._run()
            ethanol_mixer.outs[0].imol['Ethanol'] = ethanol

        @fresh_ethanol.material_balance
        def fresh_ethanol_flow_rate():
            # The same specification as an equation for phenomena-based systems
            index = chemicals.index('Ethanol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = ethanol_per_feed * lactic_acid.F_mass
            return ({fresh_ethanol: np.ones(chemicals.size), ethanol_recycle: recycled}, total)

        hydrolysis = create_hydrolysis_column(esterification-0, water)
        glycol_mixer = bst.Mixer('glycol_mixer', ins=(fresh_glycol, glycol_recycle))

        @glycol_mixer.add_specification
        def do_nothing(): pass # The mixer runs in the specification of the extractive distillation column

        extractive_distillation = create_extractive_distillation_column(
            glycol_mixer-0, hydrolysis-0, outs=(ethanol_recycle, 'wet_glycol')
        )

        @extractive_distillation.add_specification(run=True)
        def adjust_fresh_glycol():
            # The glycol fed to the extractive distillation column is constant
            # per kg of lactic acid feed
            glycol = glycol_per_feed * lactic_acid.F_mass
            fresh_glycol.imol['EthyleneGlycol'] = max(glycol - glycol_recycle.imol['EthyleneGlycol'], 0.)
            glycol_mixer._run()
            glycol_mixer.outs[0].imol['EthyleneGlycol'] = glycol

        @fresh_glycol.material_balance
        def fresh_glycol_flow_rate():
            index = chemicals.index('EthyleneGlycol')
            recycled = np.zeros(chemicals.size)
            recycled[index] = 1
            total = np.zeros(chemicals.size)
            total[index] = glycol_per_feed * lactic_acid.F_mass
            return ({fresh_glycol: np.ones(chemicals.size), glycol_recycle: recycled}, total)

        glycol_recovery = create_glycol_recovery_column(extractive_distillation-1)
        glycol_cooler = bst.HXutility('glycol_cooler', ins=glycol_recovery-1, outs=glycol_recycle, T=glycol_temperature)
    return system

@pytest.mark.slow
def test_reactive_distillation_train():
    bst.F.set_flowsheet('lactic_acid_reactive_distillation_train_with_ethanol')
    set_thermo()
    system = create_reactive_distillation_train()
    system.set_tolerance(rmol=1e-4, mol=1e-4)
    units, streams = system.flowsheet.unit, system.flowsheet.stream
    system.simulate()
    for column in (units.esterification, units.hydrolysis, units.extractive_distillation, units.glycol_recovery):
        assert column.residual() < 1e-6

    # Ethanol to the esterification column and glycol to the extractive
    # distillation column are at their targets
    lactic_acid = streams.lactic_acid
    ethanol = ethanol_per_feed * lactic_acid.F_mass
    glycol = glycol_per_feed * lactic_acid.F_mass
    np.testing.assert_allclose(units.ethanol_mixer.outs[0].imol['Ethanol'], ethanol, rtol=1e-3)
    np.testing.assert_allclose(units.glycol_mixer.outs[0].imol['EthyleneGlycol'], glycol, rtol=1e-3)

    # Paper: 0.035 kmol / hr of fresh ethanol and 0.083 kmol / hr of fresh 
    # glycol; over 95% of the lactic acid is recovered
    assert streams.fresh_ethanol.imol['Ethanol'] < 3.
    assert streams.fresh_glycol.imol['EthyleneGlycol'] < 1.
    assert units.hydrolysis.outs[1].imol['LacticAcid'] > 0.6 * lactic_acid.imol['LacticAcid']

if __name__ == '__main__':
    test_esterification_column()
    test_hydrolysis_column()
    test_extractive_distillation_column()
    test_glycol_recovery_column()
    # test_reactive_distillation_train()
