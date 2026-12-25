# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Tests for the condition numbers of the interactions between the material, 
energy, and nonlinear equations of a system.

"""
import biosteam as bst
import numpy as np
from numpy.testing import assert_allclose

interactions = [
    'material/energy', 'material/nonlinearities', 
    'energy/material', 'energy/nonlinearities',
    'nonlinearities/material', 'nonlinearities/energy',
]

def create_flash(**specification):
    liquid = bst.Stream(Water=50, Ethanol=10, T=350)
    vapor = bst.Stream(Water=50, Ethanol=10, phase='g', T=370)
    return bst.StageEquilibrium(phases=('g', 'l'), ins=[liquid, vapor], **specification)

def create_rectification_system(algorithm):
    # Rectification of ethanol with a recycle from a molecular sieve
    beer = bst.Stream('beer', phase='g', T=386.16, P=212782, Water=1403, Ethanol=545.7)
    recycle = bst.Stream('recycle')
    rectifier = bst.MESHDistillation(
        'rectifier', ins=(beer, recycle), LHK=('Ethanol', 'Water'), P=212782,
        N_stages=5, feed_stages=(3, 3), reflux=2.42, boilup=0.4036, use_cache=True,
    )
    molecular_sieve = bst.Separator(
        'molecular_sieve', ins=rectifier-0, outs=(recycle, 'ethanol'),
        split=dict(Ethanol=0.16, Water=0.92), T=115 + 273.15,
    )
    system = bst.System.from_units('rectification', [rectifier, molecular_sieve], algorithm=algorithm)
    system.set_tolerance(rmol=1e-4, mol=1e-4, subsystems=True, method='fixed-point', maxiter=500)
    return system

def test_output_phenomena_variables():
    bst.F.set_flowsheet('output_phenomena_variables')
    bst.settings.set_thermo(['Water', 'Ethanol', 'Octanol'], cache=True)
    vle_variables = { # Nonlinearities, energy
        ('Q', 0): ({'K', 'T'}, {'B'}),
        ('T', 360): ({'K', 'B'}, set()),
        ('B', 1): ({'K', 'T'}, set()),
        ('B', 0): ({'T'}, set()), # Total condenser
        ('F', 0.5): ({'K', 'T', 'B'}, set()),
        ('X', ('Water', 0.9)): ({'K', 'T', 'B'}, set()),
        ('Y', ('Ethanol', 0.2)): ({'K', 'T', 'B'}, set()),
    }
    for (name, value), (nonlinearities, energy) in vle_variables.items():
        stage = create_flash(**{name: value}, P=101325)
        assert set(stage.get_output_phenomena_variables('nonlinearities')) == nonlinearities
        assert set(stage.get_output_phenomena_variables('energy')) == energy
        assert stage.get_output_phenomena_variables('material') == ('flows',)
    lle_variables = {('Q', 0): ({'K', 'B'}, {'T'}), ('T', 310): ({'K', 'B'}, set())}
    for (name, value), (nonlinearities, energy) in lle_variables.items():
        stage = bst.StageEquilibrium(phases=('L', 'l'), **{name: value}, P=101325)
        assert set(stage.get_output_phenomena_variables('nonlinearities')) == nonlinearities
        assert set(stage.get_output_phenomena_variables('energy')) == energy

def test_condition_number_of_adiabatic_flash():
    bst.F.set_flowsheet('condition_number_of_adiabatic_flash')
    bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    flash = create_flash(Q=0, P=101325)
    system = bst.System('flash_system', path=[flash])
    system.simulate()
    condition_numbers = system.get_condition_number()
    assert list(condition_numbers) == interactions
    
    # The liquid is given by l = f / (1 + K * B), so that a relative change in K 
    # or B changes it by -l * K * B / (1 + K * B)
    vapor, liquid = [i.mol.to_array() for i in flash.outs]
    S = flash.K * flash.B
    expected = (liquid * S / (1 + S)).max() / liquid.max()
    assert_allclose(condition_numbers['material/energy'], expected, rtol=1e-4)
    assert_allclose(condition_numbers['material/nonlinearities'], expected, rtol=1e-4)
    
    # The bubble point only depends on the composition of the liquid
    assert condition_numbers['nonlinearities/energy'] == 0
    def bubble_point(mol):
        p = bst.Stream(None, flow=mol).bubble_point_at_P(101325)
        return np.array([p.T, *p.y / p.x])
    values = bubble_point(liquid)
    changes = [
        (bubble_point(liquid * i) - bubble_point(liquid / i)) / (values * 2e-4)
        for i in np.exp(1e-4 * np.eye(2))
    ]
    expected = np.abs(changes).sum(axis=0).max()
    assert_allclose(condition_numbers['nonlinearities/material'], expected, rtol=1e-3)
    
    # Only the interactions of the phenomena given
    result = system.get_condition_number(('material', 'energy'))
    assert result == {i: condition_numbers[i] for i in ('material/energy', 'energy/material')}

def test_condition_number_of_isothermal_flash():
    bst.F.set_flowsheet('condition_number_of_isothermal_flash')
    bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
    flash = create_flash(T=365, P=101325)
    system = bst.System('flash_system', path=[flash])
    system.simulate()
    condition_numbers = system.get_condition_number()
    
    # The energy balance has no variables because the temperature is specified
    for i in ('material/energy', 'energy/material', 'energy/nonlinearities', 'nonlinearities/energy'):
        assert condition_numbers[i] == 0
    assert condition_numbers['material/nonlinearities'] > 0

def test_condition_number_does_not_change_solution():
    bst.F.set_flowsheet('condition_number_does_not_change_solution')
    # Ammonia synthesis loop with reaction, phase equilibrium, and compression
    bst.settings.set_thermo(bst.Chemicals(['N2', 'H2', 'NH3'], cache=True), ideal=True)
    feed = bst.Stream('feed', N2=1, H2=3, P=300e5, phase='g')
    recycle = bst.Stream('recycle')
    preheater = bst.SinglePhaseStage('preheater', ins=[feed, recycle], T=723.15, P=300e5)
    reactor = bst.ReactivePhaseStage(
        'reactor', ins=preheater-0, T=723.15, P=300e5,
        reaction=bst.Reaction('N2 + 3 H2 -> 2 NH3', reactant='N2', X=0.15),
    )
    flash = bst.StageEquilibrium('flash', ins=reactor-0, outs=('', 'ammonia'), T=253.15, P=298e5, phases=('g', 'l'))
    purge = bst.Separator('purge', ins=flash-0, outs=('', 'purge_gas'), split=0.95)
    compressor = bst.IsentropicCompressor('compressor', ins=purge-0, outs=recycle, P=300e5)
    system = bst.System.from_units(
        'ammonia_synthesis', [preheater, reactor, flash, purge, compressor], 
        algorithm='phenomena based',
    )
    system.set_tolerance(rmol=1e-6, mol=1e-6, method='fixed-point', maxiter=500)
    system.simulate(design_and_cost=False)
    get_values = lambda: [
        *[i.mol.to_array() for i in system.streams], [i.T for i in system.streams],
        reactor.conversion.to_array(), flash.K, flash.B, compressor.Q, compressor.design_results['Ideal power'],
    ]
    values = [np.array(i) for i in get_values()]
    condition_numbers = system.get_condition_number()
    for i, j in zip(values, get_values()): np.testing.assert_array_equal(i, j)
    assert condition_numbers['material/nonlinearities'] > 0
    assert condition_numbers['energy/material'] > 0

def test_track_condition_numbers():
    solutions = []
    for condition_number in (False, True):
        bst.F.set_flowsheet('track_condition_numbers')
        bst.settings.set_thermo(['Water', 'Ethanol'], cache=True)
        system = create_rectification_system('phenomena based')
        system.track_convergence(True, condition_number=condition_number)
        system.simulate(design_and_cost=False)
        system.assert_tracking_ok()
        solutions.append((system._iter, system.flowsheet.stream.ethanol.mol.to_array()))
    (iterations, expected), (tracked_iterations, actual) = solutions
    assert iterations == tracked_iterations
    assert_allclose(actual, expected, rtol=1e-9)
    
    # Condition numbers are saved after each phenomena-based iteration. The 
    # first iteration is sequential.
    profile = system.condition_number_profile
    assert list(profile) == interactions
    for values in profile.values(): assert len(values) == iterations - 1
    for i, value in system.get_condition_number().items():
        assert_allclose(profile[i][-1], value, rtol=1e-3)
    system.track_convergence(False)
    assert system.condition_number_profile is None

if __name__ == '__main__':
    test_output_phenomena_variables()
    test_condition_number_of_adiabatic_flash()
    test_condition_number_of_isothermal_flash()
    test_condition_number_does_not_change_solution()
    test_track_condition_numbers()
