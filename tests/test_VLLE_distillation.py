# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Distillation columns with vapor-liquid-liquid equilibrium from literature.

References
----------
.. [1] Block, U.; Hegner, B. Development and Application of a Simulation
    Model for Three-Phase Distillation. AIChE J. 1976, 22 (3), 582–589.
.. [2] Wyczesany, A. Simulation of n-Propanol Dehydration Process via
    Heterogeneous Azeotropic Distillation Using the NRTL Equation.
    Chem. Process Eng. 2017, 38 (1), 163–175.

"""
import biosteam as bst
import numpy as np
from numpy.testing import assert_allclose
from thermosteam.equilibrium import UNIFAC2ActivityCoefficients

def test_water_propanol_butanol_distillation():
    # Three-phase column in [1]: 12 stages with a total condenser, a
    # saturated liquid feed, a reflux ratio of 3, and 21 mol/hr of bottoms
    bst.F.set_flowsheet('water_propanol_butanol_distillation')
    IDs = ['Water', '1-Propanol', '1-Butanol']
    bst.settings.set_thermo(IDs, cache=True, Gamma=UNIFAC2ActivityCoefficients)
    products = {}
    for algorithm in ('phenomena', 'inside out lle'):
        feed = bst.Stream(None, Water=32.5, units='mol/hr', **{'1-Propanol': 11, '1-Butanol': 6.5})
        feed.T = feed.bubble_point_at_P(lle=True).T
        column = bst.MESHDistillation(
            None, ins=[feed], outs=['', ''],
            N_stages=12, feed_stages=[5],
            full_condenser=True, reflux=3, bottoms_product_to_feed=21 / 50,
            LHK=('1-Propanol', '1-Butanol'),
            algorithms=algorithm, vlle=True,
        )
        column.simulate()
        distillate, bottoms = column.outs
        assert column.residual() < 1e-9, algorithm
        assert_allclose(distillate.F_mol + bottoms.F_mol, feed.F_mol, err_msg=algorithm)
        assert_allclose(bottoms.get_total_flow('mol/hr'), 21, rtol=1e-6, err_msg=algorithm)
        two_liquids = [i.liquid.bubble_point_at_P(lle=True).has_lle for i in column.stages]
        assert not any(two_liquids[:4]) and all(two_liquids[4:]), algorithm
        T = np.array([i.T for i in column.stages])
        assert (np.diff(T) > 0).all(), algorithm
        products[algorithm] = [distillate.get_flow('mol/hr', IDs), bottoms.get_flow('mol/hr', IDs)]
    assert_allclose(products['phenomena'], products['inside out lle'], rtol=1e-4)
    assert_allclose(
        products['phenomena'],
        [[18.469, 9.620, 0.912],
         [14.031, 1.380, 5.588]],
        atol=0.01,
    )

def simulate_propanol_dehydration_column(
        entrainer, N_stages, feed_stage, reflux, feed, vapor,
        algorithms=('phenomena', 'inside out lle'), maxiter=None,
    ):
    # Second column in [2]: the organic phase of the decanter is refluxed
    # to the top stage (no condenser), the feed is the vapor distillate of
    # the first column, and the bottoms is the dehydrated n-propanol.
    # Streams are given as (flow [kmol/hr], mol fractions, temperature [K]).
    bst.F.set_flowsheet(f'water_propanol_{entrainer}_distillation')
    IDs = ['Water', '1-Propanol', entrainer]
    bst.settings.set_thermo(IDs, cache=True, Gamma=UNIFAC2ActivityCoefficients)
    F_reflux, z_reflux, T_reflux = reflux
    F_feed, z_feed, T_feed = feed
    F_vapor, z_vapor, T_vapor = vapor
    reflux = bst.Stream(None, T=T_reflux, units='kmol/hr', **dict(zip(IDs, F_reflux * np.array(z_reflux))))
    feed = bst.Stream(None, T=T_feed, phase='g', units='kmol/hr', **dict(zip(IDs, F_feed * np.array(z_feed))))
    bottoms_to_feed = 1 - F_vapor / (F_reflux + F_feed)
    products = {}
    for algorithm in algorithms:
        column = bst.MultiStageEquilibrium(
            None, ins=[reflux, feed], outs=['', ''],
            N_stages=N_stages, feed_stages=[0, feed_stage], phases=('g', 'l'),
            stage_specifications={-1: ('Flow', bottoms_to_feed)},
            algorithms=algorithm, vlle=True, maxiter=maxiter,
        )
        column.simulate()
        top, bottoms = column.outs
        assert column.residual() < 1e-6, algorithm
        assert_allclose(top.mol + bottoms.mol, reflux.mol + feed.mol, err_msg=algorithm)
        assert_allclose(top.F_mol, F_vapor, rtol=1e-6, err_msg=algorithm)
        # Property packages differ; the overhead vapor is near the ternary azeotrope
        assert_allclose(top.get_normalized_mol(IDs), z_vapor, atol=0.05, err_msg=algorithm)
        assert_allclose(top.T, T_vapor, atol=2, err_msg=algorithm)
        products[algorithm] = [top.imol[IDs], bottoms.imol[IDs]]
    for i in products.values(): assert_allclose(i, products[algorithms[0]], rtol=1e-4, atol=1e-4)
    return column

def test_water_propanol_cyclohexane_distillation():
    column = simulate_propanol_dehydration_column(
        'Cyclohexane', N_stages=13, feed_stage=2,
        reflux=(208.29, [0.0360, 0.1589, 0.8051], 339.69),
        feed=(118.503, [0.5451, 0.4528, 0.0021], 360.67),
        vapor=(276.32, [0.2598, 0.1324, 0.6078], 339.82),
    )
    top, bottoms = column.outs
    assert_allclose(top.imol['Water', '1-Propanol', 'Cyclohexane'], [64.33, 44.05, 167.94], rtol=5e-3)
    assert_allclose(bottoms.imol['Water', '1-Propanol'], [7.77, 42.71], rtol=5e-3)

def test_water_propanol_isooctane_distillation():
    column = simulate_propanol_dehydration_column(
        'Isooctane', N_stages=15, feed_stage=4,
        reflux=(161.21, [0.0976, 0.2700, 0.6324], 347.37),
        feed=(121.32, [0.5277, 0.4712, 0.0011], 360.43),
        vapor=(232.55, [0.3428, 0.2182, 0.4390], 348.05),
    )
    top, bottoms = column.outs
    assert_allclose(top.imol['Water', '1-Propanol', 'Isooctane'], [69.73, 60.74, 102.08], rtol=5e-3)
    assert_allclose(bottoms.imol['Water', '1-Propanol'], [10.03, 39.96], rtol=5e-3)

def test_water_propanol_dipropyl_ether_distillation():
    column = simulate_propanol_dehydration_column(
        'DipropylEther', N_stages=20, feed_stage=2,
        reflux=(167.20, [0.0885, 0.2101, 0.7014], 347.38),
        feed=(114.14, [0.5433, 0.4540, 0.0027], 360.76),
        vapor=(231.35, [0.3318, 0.1599, 0.5083], 348.69),
    )
    top, bottoms = column.outs
    assert_allclose(top.imol['Water', '1-Propanol', 'DipropylEther'], [70.89, 42.87, 117.58], rtol=5e-3)
    assert_allclose(bottoms.imol['Water', '1-Propanol'], [5.92, 44.07], rtol=5e-3)

def test_water_propanol_propyl_acetate_distillation():
    # The entrainer front travels down the column to the bottoms, which
    # takes 100 to 300 iterations depending on floating point round-off.
    column = simulate_propanol_dehydration_column(
        'PropylAcetate', N_stages=28, feed_stage=11,
        reflux=(204.08, [0.3428, 0.1938, 0.4634], 354.27),
        feed=(112.60, [0.5414, 0.4541, 0.0045], 360.80),
        vapor=(266.73, [0.4908, 0.1527, 0.3565], 355.66),
        algorithms=('inside out lle',), maxiter=400,
    )
    top, bottoms = column.outs
    assert_allclose(top.imol['Water', '1-Propanol', 'PropylAcetate'], [130.91, 41.05, 94.77], rtol=5e-3)
    assert_allclose(bottoms.imol['1-Propanol', 'PropylAcetate'], [49.64, 0.306], rtol=1e-2)

if __name__ == '__main__':
    test_water_propanol_butanol_distillation()
    test_water_propanol_cyclohexane_distillation()
    test_water_propanol_isooctane_distillation()
    test_water_propanol_dipropyl_ether_distillation()
    test_water_propanol_propyl_acetate_distillation()
