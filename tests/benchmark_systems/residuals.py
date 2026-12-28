# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2026, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Residuals of a converged benchmark system: the equations each unit solves
(material balance, phase equilibrium, enthalpy balance, and entropy balance)
and the error left in the recycle streams.

All properties are evaluated with the property package of the system: the
enthalpies and entropies come from the streams, and the fugacities come from
the thermodynamic property package of each unit.

"""
import os
import numpy as np
import pandas as pd
import biosteam as bst
import thermosteam as tmo

def equilibrium_residuals(vapor, liquid):
    # Fugacity equality of each chemical in both phases: f_V = y * phi_V * P and f_L = x * phi_L * P
    T = vapor.T
    P = vapor.P
    thermo = vapor.thermo
    chemicals = tuple(thermo.chemicals)
    y = vapor.mol.to_array() / vapor.F_mol
    x = liquid.mol.to_array() / liquid.F_mol
    y_index, = np.where(y > 0)
    x_index, = np.where(x > 0)
    f_V = np.zeros(len(chemicals))
    f_L = np.zeros(len(chemicals))
    f_V[y_index] = tmo.equilibrium.GasFugacities([chemicals[i] for i in y_index], thermo)(y[y_index], T, P)
    f_L[x_index] = tmo.equilibrium.LiquidFugacities([chemicals[i] for i in x_index], thermo)(x[x_index], T, P)
    index, = np.where((y > 0) & (x > 0))
    relative = np.log(f_V[index] / f_L[index])
    absolute = (f_V[index] - f_L[index]) / P
    IDs = thermo.chemicals.IDs
    i = abs(relative).argmax()
    j = abs(absolute).argmax()
    return [
        ('Equilibrium, ln(f_V / f_L)', relative[i], '-', IDs[index[i]]),
        ('Equilibrium, (f_V - f_L) / P', absolute[j], '-', IDs[index[j]]),
    ]

def create_residual_table(system, save=True):
    """
    Return a DataFrame with the residuals of each unit and of the recycle
    streams of a converged system. Each residual is the largest one (by
    absolute value) among chemicals, and the chemical is noted.

    Unit residuals are evaluated at the state left by the recycle solver, so
    the units fed by recycle streams carry the error left in those streams.
    The recycle errors are the changes in the recycle streams after one more
    pass through the system, which is run last (the system is left one pass
    ahead). Enthalpy and entropy residuals are per kmol of feed to the unit.

    Parameters
    ----------
    system : System
        Converged system.
    save : bool, optional
        Whether to save the table as '<system ID>_residuals.xlsx' in the
        folder of this module. Defaults to True.

    """
    rows = []
    IDs = system.units[0].chemicals.IDs
    F_mass = sum([i.F_mass for i in system.feeds])
    error = sum([i.F_mass for i in system.products]) - F_mass
    rows.extend([
        (system.ID, 'System', 'Overall mass balance', error, 'kg/hr', ''),
        (system.ID, 'System', 'Overall mass balance / total feed', error / F_mass, '-', ''),
    ])
    for unit in system.units:
        name = type(unit).__name__
        ins = [i for i in unit.ins if not i.isempty()]
        outs = [i for i in unit.outs if not i.isempty()]
        F_mol = sum([i.F_mol for i in ins])
        H_in = sum([i.H for i in ins])
        H_out = sum([i.H for i in outs])
        unit_rows = []
        if isinstance(unit, (bst.Mixer, bst.Splitter, bst.Flash, bst.HXutility, bst.HXprocess,
                             bst.Pump, bst.IsenthalpicValve, bst.IsentropicCompressor)):
            error = sum([i.mol.to_array() for i in outs]) - sum([i.mol.to_array() for i in ins])
            i = abs(error).argmax()
            unit_rows.append(('Material balance', error[i], 'kmol/hr', IDs[i]))
            unit_rows.append(('Material balance / total feed', error[i] / F_mol, '-', IDs[i]))
        else:
            # Reactions change the flow of each chemical but not the mass
            error = sum([i.F_mass for i in outs]) - sum([i.F_mass for i in ins])
            unit_rows.append(('Mass balance', error, 'kg/hr', ''))
        if isinstance(unit, bst.Flash):
            vapor, liquid = unit.outs
            if vapor in outs and liquid in outs: unit_rows.extend(equilibrium_residuals(vapor, liquid))
        elif (isinstance(unit, (bst.IsenthalpicValve, bst.IsentropicCompressor)) and unit.vle
              or isinstance(unit, (bst.Mixer, bst.HXutility, bst.HXprocess)) and unit.rigorous):
            for stream in outs:
                if stream.phases == ('g', 'l') and not (stream['g'].isempty() or stream['l'].isempty()):
                    unit_rows.extend(equilibrium_residuals(stream['g'], stream['l']))
        if isinstance(unit, (bst.Mixer, bst.IsenthalpicValve, bst.HXprocess)):
            # Adiabatic: H_out = H_in
            unit_rows.append(('Enthalpy balance', (H_out - H_in) / F_mol, 'kJ/kmol', ''))
        elif isinstance(unit, bst.IsentropicCompressor):
            feed, = ins
            out, = outs
            # Shaft work: H_out - H_in = (H_isentropic - H_in) / eta
            work = unit.design_results['Ideal power'] * 3600 / unit.eta
            unit_rows.append(('Enthalpy balance', (H_out - H_in - work) / F_mol, 'kJ/kmol', ''))
            # Isentropic outlet recovered from the actual outlet: H_isentropic = H_in + eta * (H_out - H_in)
            isentropic = out.copy()
            H_isentropic = H_in + unit.eta * (H_out - H_in)
            if unit.vle:
                isentropic.vle(H=H_isentropic, P=out.P)
            else:
                isentropic.H = H_isentropic
            unit_rows.append(('Entropy balance of isentropic outlet', (isentropic.S - feed.S) / F_mol, 'kJ/kmol/K', ''))
        elif isinstance(unit, bst.Pump) and unit.power_utility.rate:
            # Shaft work: H_out - H_in = power
            unit_rows.append(('Enthalpy balance', (H_out - H_in - unit.power_utility.rate * 3600) / F_mol, 'kJ/kmol', ''))
        elif isinstance(unit, (bst.Flash, bst.HXutility)) and unit.heat_utilities:
            # Duty: H_out - H_in = heat from utilities
            duty = sum([i.unit_duty for i in unit.heat_utilities])
            unit_rows.append(('Enthalpy balance', (H_out - H_in - duty) / F_mol, 'kJ/kmol', ''))
        elif isinstance(unit, bst.MultiStageEquilibrium):
            unit_rows.append(('Stage residual', unit.residual(), '-', ''))
        if isinstance(unit, (bst.IsenthalpicValve, bst.IsentropicCompressor)):
            # Adiabatic: S_out >= S_in
            unit_rows.append(('Entropy generation', (outs[0].S - ins[0].S) / F_mol, 'kJ/kmol/K', ''))
        rows.extend([(unit.ID, name, *i) for i in unit_rows])
    recycles = system.get_all_recycles()
    last = [(i.mol.to_array(), i.T) for i in recycles]
    system.run()
    for recycle, (mol, T) in zip(recycles, last):
        error = recycle.mol.to_array() - mol
        i = abs(error).argmax()
        rows.extend([
            (system.ID, 'System', f'Recycle {recycle.ID}, flow', error[i], 'kmol/hr', IDs[i]),
            (system.ID, 'System', f'Recycle {recycle.ID}, flow / total flow', error[i] / recycle.F_mol, '-', IDs[i]),
            (system.ID, 'System', f'Recycle {recycle.ID}, temperature', recycle.T - T, 'K', ''),
        ])
    table = pd.DataFrame(rows, columns=['ID', 'Type', 'Equation', 'Residual', 'Units', 'Chemical'])
    table = table.set_index(['ID', 'Type', 'Equation'])
    if save:
        folder = os.path.dirname(os.path.abspath(__file__))
        table.to_excel(os.path.join(folder, f'{system.ID}_residuals.xlsx'))
    return table
