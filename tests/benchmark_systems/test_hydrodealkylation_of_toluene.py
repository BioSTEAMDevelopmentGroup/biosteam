# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Hydrodealkylation of toluene to benzene (HDA process).

Toluene and hydrogen react in the gas phase at 1150 °F and 500 psia to
benzene and methane; benzene reacts further to diphenyl. The reactor
effluent preheats the reactor feed and is flashed at 100 °F and 465 psia.
The flash vapor (hydrogen and methane) is recycled through a compressor,
with a purge that removes the methane. The flash liquid is separated in a
stabilizer (light ends), a benzene column (product), and a toluene column
(toluene recycle and diphenyl by-product). The flowsheet has a gas recycle,
a liquid recycle, and a feed-effluent heat exchanger around an adiabatic
exothermic reactor.

The base case of [1]_ (Appendix B, a modified version of the 1967 AIChE
Student Contest problem) is used: 273.4 mol/hr of fresh toluene, 492.5
mol/hr of makeup gas (95% hydrogen, 5% methane), 75% conversion of toluene
per pass, a selectivity of S = 1 - 0.0036 / (1 - x)^1.544 mol of benzene per
mol of toluene converted, 12.8% of the flash vapor purged, a benzene purity
of 0.9997 with 99.5% recovery at 1.2 times the minimum reflux, and 99.5%
recoveries of toluene and diphenyl in the toluene column at 1.5 times the
minimum reflux. The reference values are the material balances of [1]_,
which neglect the aromatics in the gas recycle and the light gases in the
flash liquid; tolerances are set accordingly.

The stabilizer is not designed in [1]_ beyond its pressure of 150 psia with
a partial condenser; recoveries of 99.99% of the methane overhead (so that
light gases do not limit the benzene purity) and 99.5% of the benzene in the
bottoms are assumed here. A 10 K approach in the
feed-effluent heat exchanger is also assumed.

References
----------
.. [1] Douglas, J. M. Conceptual Design of Chemical Processes;
    McGraw-Hill: New York, 1988; Appendix B, pp 518–542.

"""
import biosteam as bst
from numpy.testing import assert_allclose

def create_hydrodealkylation_system():
    bst.F.set_flowsheet('hydrodealkylation_of_toluene')
    bst.settings.set_thermo(['H2', 'Methane', 'Benzene', 'Toluene', 'Biphenyl'], cache=True, pkg='Peng Robinson')
    psi = 6894.757
    toluene = bst.Stream('toluene', Toluene=273.4, T=298.15, P=555 * psi)
    hydrogen = bst.Stream('hydrogen', H2=0.95 * 492.5, Methane=0.05 * 492.5, T=310.93, P=555 * psi, phase='g')
    gas_recycle = bst.Stream('gas_recycle')
    toluene_recycle = bst.Stream('toluene_recycle')
    # Reactor effluent of [1] (Table B-3) as the initial estimate
    effluent = bst.Stream(
        'effluent', H2=1549, Methane=2323, Benzene=265, Toluene=91, Biphenyl=4,
        T=958.15, P=500 * psi, phase='g',
    )
    x = 0.75
    S = 1 - 0.0036 / (1 - x)**1.544
    hydrodealkylation = bst.Reaction('Toluene + H2 -> Benzene + Methane', reactant='Toluene', X=x)
    diphenyl_formation = bst.Reaction('2 Benzene -> Biphenyl + H2', reactant='Benzene', X=1 - S)
    M1 = bst.Mixer('M1', ins=[toluene, hydrogen, gas_recycle, toluene_recycle], rigorous=True)
    H1 = bst.HXprocess('H1', ins=[M1-0, effluent], dT=10)
    H2 = bst.HXutility('H2', ins=H1-0, T=894.26, rigorous=True)
    reactions = bst.SeriesReaction([hydrodealkylation, diphenyl_formation])
    R1 = bst.SinglePhaseReactor(
        'R1', ins=H2-0, outs=effluent, P=500 * psi, tau=0.039, kW_per_m3=0, adiabatic=True,
        reactions=reactions,
    )
    @R1.add_specification(run=True)
    def adjust_diphenyl_formation():
        # Selectivity is defined per mol of toluene converted, while the
        # conversion of the second reaction is per mol of benzene present
        feed = R1.ins[0]
        converted = x * feed.imol['Toluene']
        reactions.X[1] = (1 - S) * converted / (feed.imol['Benzene'] + converted)

    F1 = bst.Flash('F1', ins=H1-1, T=310.93, P=465 * psi)
    S1 = bst.Splitter('S1', ins=F1-0, outs=['', 'purge'], split=1 - 0.128)
    bst.IsentropicCompressor('K1', ins=S1-0, outs=gas_recycle, P=555 * psi, eta=0.8)
    V1 = bst.IsenthalpicValve('V1', ins=F1-1, P=150 * psi, vle=True)
    D1 = bst.ShortcutColumn(
        'D1', ins=V1-0, outs=['light_ends', ''], LHK=('Methane', 'Benzene'),
        Lr=0.9999, Hr=0.995, k=1.2, P=150 * psi, partial_condenser=True,
    )
    V2 = bst.IsenthalpicValve('V2', ins=D1-1, P=101325, vle=True)
    D2 = bst.BinaryDistillation(
        'D2', ins=V2-0, outs=['benzene', ''], LHK=('Benzene', 'Toluene'),
        y_top=0.9997, x_bot=0.013, k=1.2, P=101325, partial_condenser=False,
    )
    D3 = bst.ShortcutColumn(
        'D3', ins=D2-1, outs=['', 'diphenyl'], LHK=('Toluene', 'Biphenyl'),
        Lr=0.995, Hr=0.995, k=1.5, P=101325, partial_condenser=False,
    )
    bst.Pump('P1', ins=D3-0, outs=toluene_recycle, P=555 * psi)
    return bst.System.from_units(
        'hydrodealkylation_sys', bst.F.unit, method='anderson',
        molar_tolerance=1e-3, relative_molar_tolerance=1e-6,
    )

def assert_hydrodealkylation_results(system):
    f = system.flowsheet
    s = f.stream
    feeds = [s.toluene, s.hydrogen]
    products = [s.benzene, s.diphenyl, s.purge, s.light_ends]
    chemicals = bst.settings.chemicals
    for element in 'CH':
        atoms = [i.atoms.get(element, 0) for i in chemicals]
        assert_allclose(
            sum([i.mol @ atoms for i in products]),
            sum([i.mol @ atoms for i in feeds]),
            rtol=1e-5,
        )
    # Material balances in mol/hr from [1] (Eqs. B-4 to B-33 and Table B-3)
    assert_allclose(s.benzene.F_mol, 265, rtol=0.05)
    assert_allclose(s.benzene.imol['Benzene'] / s.benzene.F_mol, 0.9997, atol=5e-5)
    assert_allclose(s.diphenyl.imol['Biphenyl'], 4.18, rtol=0.15)
    assert_allclose(s.purge.F_mol, 496.7, rtol=0.05)
    assert_allclose(s.purge.imol['H2'] / s.purge.F_mol, 0.4, atol=0.03)
    assert_allclose(s.gas_recycle.F_mol, 3376, rtol=0.05)
    reactor_feed, reactor_effluent = f.unit.R1.ins[0], f.unit.R1.outs[0]
    assert_allclose(reactor_feed.imol['Toluene'], 365, rtol=0.05)
    # The ratio of hydrogen to aromatics of 5 in [1] does not count recycled benzene
    assert_allclose(reactor_feed.imol['H2'] / reactor_feed.imol['Toluene'], 5, rtol=0.05)
    # Adiabatic reactor outlet at 1265 °F with the simplified heat capacities of [1]
    assert_allclose(reactor_effluent.T, 958.15, atol=25)
    vapor, liquid = f.unit.F1.outs
    assert_allclose(vapor.imol['H2', 'Methane'], [1547, 2312], rtol=0.10)
    assert_allclose(liquid.imol['Benzene', 'Toluene', 'Biphenyl'], [235.4, 87.4, 4], rtol=0.15)
    assert_allclose(s.toluene_recycle.imol['Toluene'], 87.1, rtol=0.10)

def test_hydrodealkylation_of_toluene():
    system = create_hydrodealkylation_system()
    system.simulate()
    assert_hydrodealkylation_results(system)

if __name__ == '__main__':
    test_hydrodealkylation_of_toluene()
