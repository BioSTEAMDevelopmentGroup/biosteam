# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
# 
# This module is under the UIUC open-source license. See 
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
"""
from .. import Unit, units
from ..utils import format_unit_name
from . import decorators
from warnings import warn
import pandas as pd
import numpy as np

_add_cost = decorators.add_cost

__all__ = ('df2unit', 'unit2df', 'xl2dct', 'xl2mod', 'xl2txt')

def df2unit(clsname, cost_items, *, supercls=None, metacls=None):
    """Return Unit subclass from cost_options DataFrame."""
    if not supercls: supercls = Unit
    if not metacls: metacls = type(supercls)
    cls = metacls.__new__(metacls, clsname, (supercls,), {})
    for ID in cost_items:
        _add_cost(cls, ID, *[(None if i is False else i) for i in cost_items[ID]], None, None, None, None)
    return cls

def unit2df(unit):
    """
    Return a DataFrame of the cost items of a unit operation, with columns 
    ordered as in `df2unit` and the excel files read by `xl2dct`.
    
    Parameters
    ----------
    unit : Unit
        Unit operation with exponential scaling cost items 
        (i.e., decorated with `bst.decorators.cost`).
    
    """
    cls = type(unit)
    base = cls.__bases__[0]
    name = cls.__name__ if base is Unit else f"{base.__name__}-{cls.__name__}"
    lifetime = unit.equipment_lifetime
    columns = []
    data = []
    for ID, item in unit.cost_items.items():
        columns.append((name, ID))
        data.append([
            item.basis,
            item.units,
            item.S,
            False if item.lb is None else item.lb,
            False if item.ub is None else item.ub,
            item.CE,
            item.cost,
            item.n,
            item.kW,
            unit.F_BM[ID],
            item.N or False,
            lifetime.get(ID, False) if isinstance(lifetime, dict) else lifetime,
        ])
    index = [
        'Basis',
        'Units',
        'Size',
        'Lower bound',
        'Upper bound',
        'CEPCI',
        'Cost (USD)',
        'Exponent',
        'Electricity (kW)',
        'Installation factor',
        'Number',
        'Lifetime (yr)',
    ]
    return pd.DataFrame(
        np.array(data, dtype=object).T, 
        index=index,
        columns=pd.MultiIndex.from_tuples(columns, names=('Unit', 'Item')),
    )

def df2dct(df):
    dct = {}
    for name_sim in df.columns.levels[0]:
        if name_sim == 'Unit': continue
        cost_items = df[name_sim]
        if '-' in name_sim:
            sim, name = name_sim.split('-')
            is_static = False
        else:
            name = name_sim
            sim = 'Unit'
            is_static = True
        name = format_unit_name(name)
        try:
            if is_static:
                supercls = Unit
            else:
                supercls = getattr(units, sim)
        except:
            supername = ''.join([i.capitalize() for i in sim.split(' ')])
            try: supercls = getattr(units, supername)
            except AttributeError:
                raise ValueError(f"invalid simulation option '{sim}'")
        dct[name] = df2unit(name, cost_items, supercls=supercls)
    return dct

def df2txt(df):
    txt = ""
    for name_sim in df.columns.levels[0]:
        if name_sim == 'Unit': continue
        cost_items = df[name_sim]
        if '-' in name_sim:
            sim, name = name_sim.split('-')
            is_static = False
        else:
            name = name_sim
            sim = 'Unit'
            is_static = True
        name = format_unit_name(name)
        try:
            if is_static:
                supercls = Unit
            else:
                supercls = getattr(units, sim)
        except:
            supername = ''.join([i.capitalize() for i in sim.split(' ')])
            try: supercls = getattr(units, supername)
            except AttributeError:
                raise ValueError(f"invalid simulation option '{sim}'")
        supercls = supercls.__name__
        for ID in cost_items:
            basis, S_units, S, lb, ub, CE, cost, n, kW, BM, N, lifetime = [(None if i is False else i) for i in cost_items[ID]]
            txt += (
                f"@cost('{basis}', '{ID}', S={S}, units='{S_units}',\n"
                f"      CE={CE}, cost={cost}, n={n}, BM={BM}"
            )
            if kW: txt += f", kW={round(kW, 9)}"
            line = ""
            if lb is not None: line += f", lb={lb}"
            if ub is not None: line += f", ub={ub}"
            if N is not None: line += f", N={N}"
            if lifetime is not None: line += f", lifetime={lifetime}"
            if line: txt += "\n      " + line[2:]
            txt += ')\n'
            
        txt += f"class {name}({supercls}): pass\n\n"
    return txt

def xl2df(file, sheet_name=0, stacklevel=2):
    """Return a data frame of unit subclasses from excel file."""
    df_raw = pd.read_excel(file, header=[0, 1], index_col=0, nrows=12, dtype=object)
    
    # Pandas 1.2 has problems with reading excel file; columns that do not exist
    # are sometimes created with all NaN values. This block removes these columns
    # and warns when columns with real (user-specified) values are removed due 
    # to NaN values.
    df = df_raw.dropna(axis=1) 
    removed_columns = set(df_raw).difference(df)
    removed_columns = [i for i in removed_columns if not pd.isnull(df_raw[i]).all()]
    if removed_columns:
        warn(f"cost items {removed_columns} removed due to failure in reading "
              "column in excel file",
             stacklevel=stacklevel)
    index = [
        'Basis',
        'Units',
        'Size',
        'Lower bound',
        'Upper bound',
        'CEPCI',
        'Cost (USD)',
        'Exponent',
        'Electricity (kW)',
        'Installation factor',
        'Number',
        'Lifetime (yr)',
    ]
    if list(df.index) != index:
        raise RuntimeError(f"could not read '{file}'; index at column A must "
                           f"have the following entries {index}")
    return df

def xl2dct(file, sheet_name=0, stacklevel=2):
    """Return dictionary of unit subclasses from excel file."""
    df = xl2df(file, sheet_name=0, stacklevel=2)
    return df2dct(df)

def xl2mod(file, module, sheet_name=0):
    dct = xl2dct(file, sheet_name, stacklevel=3)
    for i, j in dct.items():
        setattr(module, i, j)
        j.__module__ = module.__name__
    if not hasattr(module, '__all__'):
        module.__all__ = tuple(dct)
    
def xl2txt(file, sheet_name=0):
    df = xl2df(file, sheet_name=0, stacklevel=2)
    return df2txt(df)
        
    
    
    
    