# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Cavett separation problem: four flash drums with three nested recycles.

A light hydrocarbon mixture with nitrogen, carbon dioxide, and hydrogen
sulfide is split into a gas (P1) and a stabilized oil (P2). The feed enters
flash F2. The vapor of F2 is partially condensed at high pressure in F1, and
the condensate (R1) returns to F2. The liquid of F2 goes through F3 and F4 at
lower pressures; the vapor of F3 (R2) returns to F2 and the vapor of F4 (R3)
returns to F3. The flowsheet is equivalent to a four stage, nearly isothermal
distillation and is a standard test of tearing, sequencing, and recycle
convergence methods [1]_.

Two statements of the problem are available:

* 'Rosen' (default): The statement of [2]_ and [3]_, with 16 components,
  flashes at 800, 270, 49, and 13 psia, and no mixers, compressors, pumps,
  valves, or heat exchangers between flashes. The reference results are the
  product flows of [3]_ (VMGSim with a Peng-Robinson equation of state). The
  feed is at 270 psia as in [3]_ (49 psi in the input of [2]_), which has no
  effect on the material balance. The same flowsheet appears in [4]_ with all
  pressures 14.7 psi higher (814.7, 284.7, 63.7, and 27.7 psia) and no solution.
  Each flash also absorbs the pressure change of its feed, so only the
  material and energy balances are solved (no design or costing).

* 'DWSIM': The sample flowsheet distributed with DWSIM [5]_, which uses the
  pressures of [4]_, lumps undecane with decane, scales the feed to 400 kg/s,
  and adds compressors (75% adiabatic efficiency) and valves between pressure
  levels. The reference results are those stored in the sample. The property
  package follows the sample: the Peng-Robinson (1976) equation of state with
  the critical constants, acentric factors, ideal gas heat capacities, and
  binary interaction parameters stored in it, and liquid enthalpies given by
  the ideal gas enthalpy plus the liquid departure. In the sample, the liquid
  of flash F1 is stored 0.97 K below the temperature of the flash, so the
  outlet temperature of the valve that follows (V1) is not compared.

References
----------
.. [1] Cavett, R. H. Application of Numerical Methods to the Convergence of
    Simulated Processes Involving Recycle Loops. Proc. Am. Pet. Inst. 1963,
    43, 57–76.
.. [2] Rosen, E. M.; Pauls, A. C. Computer Aided Chemical Process Design: The
    FLOWTRAN System. Comput. Chem. Eng. 1977, 1 (1), 11–21.
.. [3] Rosen, E. M. VMGSim: Revisiting the Cavett Problem. CACHE News, Fall
    2005. https://cache.org/sites/default/files/fall2005_rosen_cavett.pdf
.. [4] Seader, J. D.; Henley, E. J. Separation Process Principles; Wiley:
    New York, 1998; Exercise 10.35.
.. [5] Wagner, D. DWSIM Open Source Process Simulator, sample flowsheet
    "Cavett's Problem". https://dwsim.org

"""
import biosteam as bst
import thermosteam as tmo
from math import exp
from thermo.interaction_parameters import IPDB
from numpy.testing import assert_allclose

def create_cavett_system(statement='Rosen'):
    bst.F.set_flowsheet('cavett_separation')
    IDs = ['N2', 'CO2', 'H2S', 'Methane', 'Ethane', 'Propane', 'Isobutane', 'Butane',
           'Isopentane', 'Pentane', 'Hexane', 'Heptane', 'Octane', 'Nonane', 'Decane']
    if statement == 'Rosen':
        IDs.append('Undecane')
        bst.settings.set_thermo(IDs, cache=True, pkg='Peng Robinson')
        psi = 6894.757
        feed_flows = [358.2, 4965.6, 339.4, 2995.5, 2395.5, 2291.0, 604.1, 1539.9,
                      790.4, 1129.9, 1764.7, 2606.7, 1844.5, 1669.0, 831.7, 1214.5]
        feed = bst.Stream('feed', units='lbmol/hr', **dict(zip(IDs, feed_flows)))
        # 100, 120, 96, and 85 °F
        T1, T2, T3, T4 = 310.928, 322.039, 308.706, 302.594
        P1, P2, P3, P4 = 800 * psi, 270 * psi, 49 * psi, 13 * psi
    elif statement == 'DWSIM':
        # Critical temperature [K], critical pressure [Pa], acentric factor, and
        # coefficients A, B, C, D, E of the ideal gas heat capacity [J/kmol/K],
        # A + exp(B/T + C + D*T + E*T^2), as stored in [5] (ChemSep database)
        data = {
            'N2': (126.2, 3398000, 0.037, 29103.63, -2305.946, 11.31935, -0.00100557, 1.706099e-07),
            'CO2': (304.21, 7383000, 0.223621, 28933, -494.28, 10.658, -2.7375e-05, 3.3268e-09),
            'H2S': (373.53, 8962910, 0.0941677, 33121.9, -869.6079, 9.605736, 0.00110059, -3.859399e-07),
            'Methane': (190.56, 4599000, 0.011, 33151.9, -1220.001, 12.0907, -0.000384791, 9.896403e-08),
            'Ethane': (305.32, 4872000, 0.099, 35666.22, -616.5198, 11.69914, 0.000444525, -1.541942e-07),
            'Propane': (369.83, 4248000, 0.152, 37840.4, -445.5789, 11.83871, 0.000653764, -2.200137e-07),
            'Isobutane': (407.85, 3640000, 0.186, 39746.03, -371.573, 12.02593, 0.000755039, -2.59608e-07),
            'Butane': (425.12, 3796000, 0.199, 44749.95, -338.1412, 11.81452, 0.00097744, -3.359129e-07),
            'Isopentane': (460.39, 3381000, 0.229, 59843, -493.27, 12.516, 0.00046099, -1.5305e-07),
            'Pentane': (469.7, 3370000, 0.251, 81062, -706.86, 12.962, -4.9298e-05, 2.8357e-09),
            'Hexane': (507.6, 3025000, 0.297, 94649, -698.41, 13.164, -0.00011992, 2.9719e-08),
            'Heptane': (540.2, 2740000, 0.35, 109310, -704.2, 13.352, -0.00017922, 4.6992e-08),
            'Octane': (568.7, 2490000, 0.397, 123360, -700.1, 13.486, -0.00019118, 4.5401e-08),
            'Nonane': (594.6, 2290000, 0.443, 137710, -699.52, 13.613, -0.00021735, 5.3695e-08),
            'Decane': (617.7, 2110000, 0.491, 152020, -697.29, 13.714, -0.00021747, 4.9426e-08),
        }
        chemicals = []
        for ID, (Tc, Pc, omega, A, B, C, D, E) in data.items():
            chemical = tmo.Chemical(ID, Tc=Tc, Pc=Pc, omega=omega)
            chemical.Cn.g.add_method(lambda T, A=A, B=B, C=C, D=D, E=E: (A + exp(B / T + C + D * T + E * T * T)) / 1000., name='DWSIM')
            chemical.reset_free_energies()
            chemicals.append(chemical)
        # Binary interaction parameters as stored in [5]; pairs not listed are zero.
        # CO2 and H2S are listed in both orders, and each order has its own value.
        kijs = {
            ('N2', 'Methane'): 0.0289, ('N2', 'Ethane'): 0.0344, ('N2', 'CO2'): -0.0222,
            ('N2', 'H2S'): 0.1789, ('N2', 'Propane'): 0.0878, ('N2', 'Isobutane'): 0.1033,
            ('N2', 'Butane'): 0.0711, ('N2', 'Isopentane'): 0.0922, ('N2', 'Pentane'): 0.1,
            ('N2', 'Hexane'): 0.1496, ('N2', 'Heptane'): 0.1441, ('N2', 'Octane'): -0.4,
            ('N2', 'Decane'): 0.1122, ('Methane', 'Ethane'): -0.0033, ('Methane', 'CO2'): 0.0793,
            ('Methane', 'Propane'): 0.0119, ('Methane', 'Isobutane'): 0.0256, ('Methane', 'Butane'): 0.0244,
            ('Methane', 'Isopentane'): -0.0056, ('Methane', 'Pentane'): 0.023, ('Methane', 'Hexane'): 0.04,
            ('Methane', 'Heptane'): 0.0401, ('Methane', 'Octane'): 0.0496, ('Methane', 'Nonane'): 0.0474,
            ('Methane', 'Decane'): 0.0489, ('CO2', 'Ethane'): 0.1326, ('CO2', 'H2S'): 0.0978,
            ('CO2', 'Propane'): 0.1315, ('CO2', 'Isobutane'): 0.13, ('CO2', 'Butane'): 0.1352,
            ('CO2', 'Isopentane'): 0.1219, ('CO2', 'Pentane'): -0.01, ('CO2', 'Hexane'): 0.11,
            ('CO2', 'Heptane'): 0.1, ('CO2', 'Decane'): 0.1141, ('Ethane', 'H2S'): 0.0822,
            ('Ethane', 'Propane'): 0.0011, ('Ethane', 'Isobutane'): -0.0067, ('Ethane', 'Butane'): 0.0089,
            ('Ethane', 'Pentane'): 0.0078, ('Ethane', 'Hexane'): -0.04, ('Ethane', 'Heptane'): 0.0074,
            ('Ethane', 'Octane'): 0.0185, ('Ethane', 'Decane'): 0.0144, ('H2S', 'Propane'): 0.06,
            ('H2S', 'Isobutane'): 0.0474, ('H2S', 'Pentane'): 0.063, ('H2S', 'Decane'): 0.0333,
            ('H2S', 'CO2'): 0.1, ('Propane', 'Isobutane'): -0.0078, ('Propane', 'Butane'): 0.0033,
            ('Propane', 'Isopentane'): 0.0111, ('Propane', 'Pentane'): 0.0267, ('Propane', 'Hexane'): 0.0007,
            ('Propane', 'Heptane'): 0.0056, ('Isobutane', 'Butane'): -0.0004, ('Butane', 'Pentane'): 0.0174,
            ('Butane', 'Hexane'): -0.0056, ('Butane', 'Heptane'): 0.0033, ('Butane', 'Octane'): 0.0074,
            ('Butane', 'Decane'): 0.0078, ('Isopentane', 'Pentane'): 0.06, ('Pentane', 'Heptane'): 0.0074,
            ('Hexane', 'Heptane'): -0.0078,
        }
        CAS = {i.ID: i.CAS for i in chemicals}
        table = {}
        for (i, j), kij in kijs.items():
            table.setdefault(f'{CAS[j]} {CAS[i]}', dict(kij=kij))
            table[f'{CAS[i]} {CAS[j]}'] = dict(kij=kij)
        IPDB.tables['DWSIM Cavett'] = table
        IPDB.metadata['DWSIM Cavett'] = dict(symmetric=False, missing=dict(kij=0.))
        class Mixture(tmo.PRMixture): chemsep_db = 'DWSIM Cavett'
        class Phi(tmo.equilibrium.PRFugacityCoefficients): chemsep_db, cache = 'DWSIM Cavett', {}
        class Gamma(tmo.equilibrium.PRActivityCoefficients): chemsep_db = 'DWSIM Cavett'
        chemicals = tmo.Chemicals(chemicals)
        bst.settings.set_thermo(tmo.Thermo(chemicals, mixture=Mixture.from_chemicals(chemicals, ideal_gas_reference=True), Phi=Phi, Gamma=Gamma))
        z_feed = [0.013120, 0.181986, 0.012419, 0.109772, 0.087919, 0.083931, 0.022133, 0.056383,
                  0.028943, 0.041361, 0.064094, 0.095140, 0.067499, 0.061190, 0.074109]
        feed = bst.Stream('feed', total_flow=5908.212, units='mol/s', **dict(zip(IDs, z_feed)))
        T1, T2, T3, T4 = 310.92, 322.03, 308.7, 302.6
        P1, P2, P3, P4 = 5617161, 1962938, 439196, 190985
    feed.vle(T=322.039, P=P2)
    gas = bst.Stream('P1')
    oil = bst.Stream('P2')
    R1 = bst.Stream('R1')
    R2 = bst.Stream('R2')
    R3 = bst.Stream('R3')
    M1 = bst.Mixer('M1', ins=[feed, R1, R2])
    F2 = bst.Flash('F2', ins=M1-0, T=T2, P=P2)
    if statement == 'Rosen':
        bst.Flash('F1', ins=F2-0, outs=[gas, R1], T=T1, P=P1)
        M2 = bst.Mixer('M2', ins=[F2-1, R3])
        F3 = bst.Flash('F3', ins=M2-0, outs=[R2, ''], T=T3, P=P3)
        bst.Flash('F4', ins=F3-1, outs=[R3, oil], T=T4, P=P4)
    elif statement == 'DWSIM':
        K1 = bst.IsentropicCompressor('K1', ins=F2-0, P=P1, eta=0.75, vle=True)
        F1 = bst.Flash('F1', ins=K1-0, outs=[gas, ''], T=T1, P=P1)
        bst.IsenthalpicValve('V1', ins=F1-1, outs=R1, P=P2, vle=True)
        V2 = bst.IsenthalpicValve('V2', ins=F2-1, P=P3, vle=True)
        M2 = bst.Mixer('M2', ins=[V2-0, R3])
        F3 = bst.Flash('F3', ins=M2-0, T=T3, P=P3)
        bst.IsentropicCompressor('K2', ins=F3-0, outs=R2, P=P2, eta=0.75, vle=True)
        V3 = bst.IsenthalpicValve('V3', ins=F3-1, P=P4, vle=True)
        F4 = bst.Flash('F4', ins=V3-0, outs=['', oil], T=T4, P=P4)
        bst.IsentropicCompressor('K3', ins=F4-0, outs=R3, P=P3, eta=0.75, vle=True)
    return bst.System.from_units(
        f'cavett_separation_{statement}', bst.F.unit, method='anderson',
        molar_tolerance=1e-9, relative_molar_tolerance=1e-12,
        temperature_tolerance=1e-9, relative_temperature_tolerance=1e-12,
    )

def test_cavett_separation():
    system = create_cavett_system()
    system.converge()
    s = system.flowsheet.stream
    IDs = system.feeds[0].chemicals.IDs
    assert_allclose(s.P1.mol + s.P2.mol, s.feed.mol, rtol=1e-9, atol=1e-6)
    # Product flows in lbmol/hr from Figure 3 of [3]
    assert_allclose(
        s.P1.get_flow('lbmol/hr', IDs),
        [358.2, 4961.79, 334.95, 2995.35, 2378.28, 1876.66, 197.73, 311.86,
         38.61, 41.41, 11.14, 4.04, 0.7, 0.15, 0.02, 0.01],
        atol=8,
    )
    assert_allclose(
        s.P2.get_flow('lbmol/hr', IDs),
        [0, 3.81, 4.45, 0.15, 17.22, 414.34, 406.37, 1228.04,
         751.79, 1088.49, 1753.56, 2602.66, 1843.8, 1668.85, 831.68, 1214.49],
        atol=8,
    )
    assert_allclose(s.P1.get_total_flow('lbmol/hr'), 13510.9, rtol=0.001)
    assert_allclose(s.P2.get_total_flow('lbmol/hr'), 13829.7, rtol=0.001)

def test_cavett_separation_DWSIM_statement():
    system = create_cavett_system('DWSIM')
    system.simulate()
    f = system.flowsheet
    s = f.stream
    IDs = system.feeds[0].chemicals.IDs
    assert_allclose(s.P1.mol + s.P2.mol, s.feed.mol, rtol=1e-9, atol=1e-6)
    # Flows in mol/s and mole fractions from [5]
    assert_allclose(s.P1.get_total_flow('mol/s'), 2731.876, rtol=0.001)
    assert_allclose(s.P2.get_total_flow('mol/s'), 3176.336, rtol=0.001)
    assert_allclose([i.get_total_flow('mol/s') for i in (s.R1, s.R2, s.R3)], [290.182, 1382.022, 328.300], rtol=0.005)
    assert_allclose(
        s.P1.get_molar_fraction(IDs),
        [0.028375, 0.388303, 0.023017, 0.237256, 0.178405, 0.101044, 0.011391, 0.021311,
         0.004141, 0.004392, 0.001598, 0.000638, 0.000102, 0.000020, 0.000007],
        atol=5e-5,
    )
    assert_allclose(
        s.P2.get_molar_fraction(IDs),
        [0.000001, 0.004553, 0.003305, 0.000138, 0.010101, 0.069212, 0.031370, 0.086544,
         0.050272, 0.073154, 0.117842, 0.176413, 0.125462, 0.113797, 0.137837],
        atol=5e-5,
    )
    # Compressor outlet temperatures [K] and shaft work [kW] from [5]
    assert_allclose([f.unit[i].outs[0].T for i in ('K1', 'K2', 'K3')], [403.952, 395.801, 341.360], atol=0.05)
    assert_allclose([f.unit[i].Hnet / 3600 for i in ('K1', 'K2', 'K3')], [10936.8, 7297.8, 924.8], rtol=0.002)
    # Valve outlet temperatures [K] and flash duties [kW] from [5]
    assert_allclose([f.unit[i].outs[0].T for i in ('V2', 'V3')], [305.895, 301.653], atol=0.05)
    assert_allclose([f.unit[i].Hnet / 3600 for i in ('F2', 'F1', 'F3', 'F4')], [-12414.8, -21764.3, 534.5, 885.4], rtol=0.02)

if __name__ == '__main__':
    test_cavett_separation()
    test_cavett_separation_DWSIM_statement()
