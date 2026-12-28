# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Tennessee Eastman process at the steady state of the base case (mode 1).

Gaseous reactants A, C, D, and E react to liquid products G and H and to
by-product F; B is an inert. The reactor products leave as vapor, are
partially condensed, and are separated at 80.1 °C. The vapor is recycled
through a compressor (with a purge for the inert and the by-product), and the
liquid is stripped with the A and C feed in a heated column. The stripper
overhead returns to the reactor feed, and the stripper bottoms is the product.
The flowsheet has two gas recycles through a reactor, one of them through a
stripping column.

The components are those of [1]_ (Table 2): molecular weights, liquid
densities, heat capacities, heats of vaporization, and Antoine constants at
100 °C, with A, B, and C noncondensable. Vapor-liquid equilibrium follows
Raoult's law. The reaction kinetics are not published in [1]_; the reactor
is specified by the conversions per pass of the base case (found from the
reactor feed and reactor product of Table 1), and no heat of reaction is
included. The reference values are the flows and compositions of Table 1.
No transport properties are given in [1]_, so only the material and energy
balances are solved (no design or costing).

The stripper of [1]_ is not described by equilibrium stages; 4 stages with
the bottom stage at the stripper temperature of 65.7 °C are assumed here.
The discharge pressure of the recycle compressor is also not given; the
stripper pressure is assumed. The product dissolves no A or C here, which
make up 1.5 mol % of the product in [1]_; all excess A and C leave in the
purge instead, so the gas recycle is about 15% larger than in [1]_ at the
same purge fraction.

References
----------
.. [1] Downs, J. J.; Vogel, E. F. A Plant-Wide Industrial Process Control
    Problem. Comput. Chem. Eng. 1993, 17 (3), 245–255.

"""
import biosteam as bst
import thermosteam as tmo
from math import exp, log
from numpy.testing import assert_allclose
from thermosteam.equilibrium import IdealActivityCoefficients, IdealFugacityCoefficients

IDs = ('A', 'B', 'C', 'D', 'E', 'F', 'G', 'H')

def create_tennessee_eastman_chemicals():
    # Molecular weight, liquid density [kg/m3], liquid heat capacity [kJ/kg/K],
    # vapor heat capacity [kJ/kg/K], heat of vaporization [kJ/kg], and
    # constants of Psat [Pa] = exp(A + B / (T [°C] + C)) from Table 2 of [1]
    data = {
        'A': (2.0, None, None, 14.6, None, None, None, None),
        'B': (25.4, None, None, 2.04, None, None, None, None),
        'C': (28.0, None, None, 1.05, None, None, None, None),
        'D': (32.0, 299, 7.66, 1.85, 202, 20.81, -1444.0, 259),
        'E': (46.0, 365, 4.17, 1.87, 372, 21.24, -2114.0, 266),
        'F': (48.0, 328, 4.45, 2.02, 372, 21.24, -2144.0, 266),
        'G': (62.0, 612, 2.55, 0.712, 523, 21.32, -2748.0, 233),
        'H': (76.0, 617, 2.45, 0.628, 486, 22.10, -3318.0, 250),
    }
    chemicals = []
    for ID, (MW, rho, Cp_l, Cp_g, Hvap, A, B, C) in data.items():
        if A is None:
            chemical = tmo.Chemical.blank(ID, phase='g', MW=MW, Hf=0.)
            chemical.Cn.add_model(Cp_g * MW)
        else:
            # Normal boiling point from Psat(Tb) = 101325 Pa
            Tb = B / (log(101325) - A) - C + 273.15
            chemical = tmo.Chemical.blank(ID, phase_ref='l' if Tb > 298.15 else 'g', MW=MW, Hf=0., Tb=Tb)
            chemical.Psat.add_model(lambda T, A=A, B=B, C=C: exp(A + B / (T - 273.15 + C)), Tmin=200, Tmax=600)
            chemical.Cn.l.add_model(Cp_l * MW)
            chemical.Cn.g.add_model(Cp_g * MW)
            chemical.Hvap.add_model(Hvap * MW)
            chemical.V.l.add_model(MW / rho / 1000)
            chemical.V.g.add_model(lambda T, P: 8.314462 * T / P)
        chemicals.append(chemical)
    return chemicals

def create_tennessee_eastman_system():
    bst.F.set_flowsheet('tennessee_eastman_process')
    bst.settings.set_thermo(
        create_tennessee_eastman_chemicals(), skip_checks=True,
        Gamma=IdealActivityCoefficients, Phi=IdealFugacityCoefficients,
    )
    P_reactor = 2705.0e3 + 101325
    P_separator = 2633.7e3 + 101325
    P_stripper = 3102.2e3 + 101325
    A_feed = bst.Stream('A_feed', A=0.9999, B=0.0001, total_flow=11.2, T=318.15, P=P_stripper, phase='g')
    D_feed = bst.Stream('D_feed', D=0.9999, B=0.0001, total_flow=114.5, T=318.15, P=P_stripper)
    E_feed = bst.Stream('E_feed', E=0.9999, F=0.0001, total_flow=98.0, T=318.15, P=P_stripper)
    C_feed = bst.Stream('C_feed', A=0.485, B=0.005, C=0.51, total_flow=417.5, T=318.15, P=P_stripper, phase='g')
    # Streams 8 and 10 in Table 1 of [1] as initial estimates
    recycle = bst.Stream(
        'recycle', A=0.32958, B=0.13823, C=0.23978, D=0.01257, E=0.18579, F=0.02263, G=0.04844, H=0.02299,
        total_flow=1201.5, T=376.05, P=P_stripper, phase='g',
    )
    stripper_feed = bst.Stream(
        'stripper_feed', D=0.00222, E=0.13704, F=0.01669, G=0.47269, H=0.37136,
        total_flow=259.5, T=353.25, P=P_stripper,
    )
    stripper_overhead = bst.Stream('stripper_overhead')
    # Conversions per pass of the base case from streams 6 and 7 in Table 1 of [1]
    reactions = bst.ParallelReaction([
        bst.Reaction('A + C + D -> G', reactant='D', X=0.8780),
        bst.Reaction('A + C + E -> H', reactant='E', X=0.2618),
        bst.Reaction('A + E -> F', reactant='E', X=0.0013),
        bst.Reaction('3 D -> 2 F', reactant='D', X=0.0008),
    ])
    M1 = bst.Mixer('M1', ins=[A_feed, D_feed, E_feed, recycle, stripper_overhead], rigorous=True)
    R1 = bst.SinglePhaseReactor(
        'R1', ins=M1-0, T=393.55, P=P_reactor, tau=0.1, kW_per_m3=0,
        reactions=reactions,
    )
    F1 = bst.Flash('F1', ins=R1-0, T=353.25, P=P_separator)
    S1 = bst.Splitter('S1', ins=F1-0, outs=['', 'purge'], split=1 - 15.1 / (1201.5 + 15.1))
    bst.IsentropicCompressor('K1', ins=S1-0, outs=recycle, P=P_stripper, eta=0.75)
    bst.Pump('P1', ins=F1-1, outs=stripper_feed, P=P_stripper)
    bst.MultiStageEquilibrium(
        'stripper', ins=[stripper_feed, C_feed], outs=[stripper_overhead, 'product'],
        N_stages=4, feed_stages=[0, -1], phases=('g', 'l'), P=P_stripper,
        stage_specifications={-1: ('Temperature', 338.85)},
    )
    return bst.System.from_units(
        'tennessee_eastman_sys', bst.F.unit, method='anderson',
        molar_tolerance=1e-3, relative_molar_tolerance=1e-6,
    )

def assert_tennessee_eastman_results(system):
    f = system.flowsheet
    s = f.stream
    feeds = [s.A_feed, s.D_feed, s.E_feed, s.C_feed]
    products = [s.product, s.purge]
    assert_allclose(sum([i.F_mass for i in products]), sum([i.F_mass for i in feeds]), rtol=1e-5)
    assert_allclose(sum([i.imol['B'] for i in products]), sum([i.imol['B'] for i in feeds]), rtol=1e-4)
    # Flows in kmol/hr and mol fractions from Table 1 of [1]
    reactor_feed = f.unit.R1.ins[0]
    assert_allclose(reactor_feed.F_mol, 1890.8, rtol=0.15)
    assert_allclose(
        reactor_feed.get_molar_fraction(IDs),
        [0.32188, 0.08893, 0.26383, 0.06882, 0.18776, 0.01657, 0.03561, 0.01659],
        atol=0.04,
    )
    vapor, liquid = f.unit.F1.outs
    assert_allclose(liquid.F_mol, 259.5, rtol=0.06)
    assert_allclose(
        liquid.get_molar_fraction(IDs),
        [0., 0., 0., 0.00222, 0.13704, 0.01669, 0.47269, 0.37136],
        atol=0.02,
    )
    assert_allclose(s.recycle.F_mol, 1201.5, rtol=0.20)
    # A and C are not compared in the purge because none leaves in the product
    assert_allclose(
        s.purge.get_molar_fraction(['D', 'E', 'F', 'G', 'H']),
        [0.01257, 0.18579, 0.02263, 0.04844, 0.02299],
        atol=0.03,
    )
    assert_allclose(s.stripper_overhead.F_mol, 465.7, rtol=0.05)
    # 7038 kg/hr of G and of H in the product
    assert_allclose(s.product.imass['G', 'H'], [7038, 7038], rtol=0.02)
    assert_allclose(s.product.imol['D', 'E', 'F'] / s.product.F_mol, [0.00018, 0.00836, 0.00099], atol=0.005)

def test_tennessee_eastman_process():
    system = create_tennessee_eastman_system()
    system.converge()
    assert system.flowsheet.unit.stripper.residual() < 1e-6
    assert_tennessee_eastman_results(system)

if __name__ == '__main__':
    test_tennessee_eastman_process()
