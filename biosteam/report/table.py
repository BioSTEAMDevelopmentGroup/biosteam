# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
# 
# This module is under the UIUC open-source license. See 
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
"""
import numpy as np
import pandas as pd
import thermosteam as tmo
import biosteam as bst
from .._heat_utility import HeatUtility

DataFrame = pd.DataFrame
ExcelWriter = pd.ExcelWriter

__all__ = ('stream_table', 'stream_tables', 
           'cost_table', 'unit_reaction_tables',
           'unit_result_tables', 'heat_utility_tables',
           'power_utility_table', 'tables_to_excel', 'voc_table',
           'other_utilities_table', 
           'lca_displacement_allocation_table', 
           'lca_inventory_table',
           'lca_property_allocation_factor_table',
           'lca_displacement_allocation_factor_table',
           'lca_characterization_factor_table',
           'water_mass_balance_table',
           'mass_balance_table',
           'environmental_impacts_table',
           'scaled_up_equipment_table',
           'FOCTableBuilder')

def _stream_key(s): # pragma: no coverage
    num = s.ID[1:]
    if num.isnumeric(): return int(num)
    else: return -1

def _reformat(name):
    name = name.replace('_', ' ')
    if name.islower(): name= name.capitalize()
    return name

# %%

class FOCTableBuilder:
    __slots__ = ('index', 'data', 'costs')
    
    def __init__(self):
        self.index = []
        self.data = []
        self.costs = []
        
    def entry(self, index, costs, notes='-'):
        self.index.append(index)
        self.data.append([notes, *costs])
        self.costs.append(costs)
    
    def table(self, names, dataframe=True):
        data = self.data
        index = self.index.copy()
        index.append('Fixed operating cost (FOC)')
        data.append(("", *sum(self.costs)))
        columns = ('Notes', *[i + '\n[MM$ / yr]' for i in names])
        if dataframe:
            return pd.DataFrame(
                np.array(data), 
                index=index,
                columns=columns,
            )
        else:
            return data, index, columns
        
# %% Multiple system tables

def voc_table(
        systems, product_IDs, 
        system_names=None, functional_unit='MT',
        with_products=False, dataframe=True, monetary_units=None,
    ):
    # Not ready for users yet
    if monetary_units is None:
        currency, symbol, exchange_rate = 'USD', '$', 1
    else:
        currency, exchange_rate = monetary_units
        symbol = currency
    isa = isinstance
    if isa(systems, bst.System): systems = [systems]
    if isa(product_IDs, str): product_IDs = [product_IDs]
    product_IDs = [(i.ID if hasattr(i, 'ID') else i) for i in product_IDs]
    cost_dct = {}
    revenue_dct = {}
    prices = bst.stream_prices
    factor = 1 / tmo.units_of_measure.convert(1, 'kg', functional_unit)
    price_factor = factor * exchange_rate
    
    def getsubdct(dct, name):
        if name in dct:
            subdct = dct[name]
        else:
            dct[name] = subdct = {}
        return subdct
    
    for sys in systems:
        electricity_cost = sys.power_utility.cost * sys.operating_hours
        if electricity_cost > 0.: 
            dct = getsubdct(cost_dct, 'Electricity')
            dct[sys] = (f"{bst.PowerUtility.price * exchange_rate} {symbol}/kWh", electricity_cost)
        else:
            dct = getsubdct(revenue_dct, 'Electricity production')
            dct[sys] = (f"{bst.PowerUtility.price * exchange_rate} {symbol}/kWh", -electricity_cost)
        inlet_flows = sys.get_inlet_cost_flows()
        for name, flow in inlet_flows.items():
            price = prices[name]
            if price > 0:
                dct = getsubdct(cost_dct, name)
                dct[sys] = (price * price_factor, factor * price * flow)
            else:
                price *= -1
                dct = getsubdct(revenue_dct, name)
                dct[sys] = (price * price_factor, factor * price * flow)
        outlet_flows = sys.get_outlet_revenue_flows()
        for name, flow in outlet_flows.items():
            price = prices[name]
            if price > 0:
                dct = getsubdct(revenue_dct, name)
                dct[sys] = (price * price_factor, factor * price * flow)
            else:
                price *= -1
                dct = getsubdct(cost_dct, name)
                dct[sys] = (price * price_factor, factor * price * flow)
        
    def reformat(name):
        name = name.replace('_', ' ')
        if name.islower(): name= name.capitalize()
        return name
    
    cost = sorted(cost_dct)
    revenue = sorted(revenue_dct)
    system_heat_utilities = [bst.HeatUtility.sum_by_agent(sys.heat_utilities) for sys in systems]
    feeds = sorted({i.ID for i in sum([i.feeds for i in systems], []) if any([sys.has_market_value(i) for sys in systems])})
    coproducts = sorted({i.ID for i in sum([i.products for i in systems], []) if any([sys.has_market_value(i) for sys in systems]) and i.ID not in product_IDs})
    heating_agents = sorted(set(sum([[i.agent.ID for i in hus if i.cost and i.flow * i.duty > 0. and abs(i.flow) > 1e-6] for hus in system_heat_utilities], [])))
    cooling_agents = sorted(set(sum([[i.agent.ID for i in hus if i.cost and i.flow * i.duty < 0. and abs(i.flow) > 1e-6] for hus in system_heat_utilities], [])))
    index = {j: i for (i, j) in enumerate(feeds + heating_agents + cooling_agents + cost + coproducts + revenue)}
    table_index = [*[('Raw materials', reformat(i)) for i in feeds],
                   *[('Heating utilities', reformat(i)) for i in heating_agents],
                   *[('Cooling utilities', reformat(i)) for i in cooling_agents],
                   *[('Other utilities & fees', i) for i in cost],
                   *[('Co-products & credits', reformat(i)) for i in coproducts],
                   *[('Co-products & credits', reformat(i)) for i in revenue]]
    table_index.append(('Variable operating cost', ''))
    if with_products:
        table_index.extend(
            [('Products', reformat(i)) for i in product_IDs]
        )
        for i, ID in enumerate(reversed(product_IDs)): index[ID] = -(i + 1)
    N_cols = len(systems) + 1
    N_rows = len(table_index)
    data = np.zeros([N_rows, N_cols], dtype=object)
    N_coproducts = len(coproducts) + len(revenue)
    for col, sys in enumerate(systems):
        for stream in sys.feeds + sys.products:
            if stream.ID in product_IDs and not with_products: continue
            cost = sys.get_market_value(stream)
            if cost:
                ind = index[stream.ID]
                data[ind, 0] = stream.price * price_factor # currency / functional unit
                data[ind, col + 1] = cost / 1e6 # million USD / yr
        for hu in system_heat_utilities[col]:
            try:
                ind = index[hu.agent.ID]
            except:
                continue
            cost = sys.operating_hours * hu.cost
            price = ""
            if hu.agent.heat_transfer_price:
                price += f"{hu.agent.heat_transfer_price * exchange_rate} {currency}/kJ"
            if hu.agent.regeneration_price:
                if price: price += ", "
                price += f"{hu.agent.regeneration_price * exchange_rate} {currency}/kmol"
            data[ind, 0] = price 
            data[ind, col + 1] = cost / 1e6 # million USD / yr
        for sysdct in (cost_dct, revenue_dct):
            for i, dct in sysdct.items():
                if sys not in dct: continue
                price, cost = dct[sys]
                ind = index[i]
                data[ind, 0] = price
                data[ind, col + 1] = cost / 1e6 # million USD / yr
    N_consumed = N_rows - N_coproducts - 1
    N_products = len(product_IDs) if with_products else 0
    VOC_index = N_rows - N_products - 1
    data[VOC_index, 1:] = data[:N_consumed, 1:].sum(axis=0) - data[N_consumed:VOC_index, 1:].sum(axis=0)
    data[:, 1:] *= exchange_rate
    if system_names is None:
        if len(systems) == 1:
            columns = [f"Cost [MM{symbol}/yr]"]
        else:
            system_names = [i.ID for i in systems]
            columns = [i + f" [MM{symbol}/yr]" for i in system_names]
    else:
        columns = [i + f" [MM{symbol}/yr]" for i in system_names]
    if dataframe:
        return pd.DataFrame(data, 
                            index=pd.MultiIndex.from_tuples(table_index),
                            columns=(f'Price [{symbol}/{functional_unit}]', *columns))
    else:
        return data, table_index, (f'Price [{symbol}/{functional_unit}]', *columns)

def lca_characterization_factor_table(systems, keys=None):
    isa = isinstance
    if isa(systems, bst.System): systems = [systems]
    feed_streams = sum([i.feeds for i in systems], [])
    product_streams = sum([i.products for i in systems], [])
    impact_indicators = bst.settings.impact_indicators
    if isa(keys, str): keys = (keys,)
    if keys is None: keys = tuple(impact_indicators)
    PowerUtility = bst.PowerUtility
    other_utilities = []
    other_byproducts = []
    process_items = []
    other_values = {}
    def set_value(name, value):
        other_values[name] = value
            
    cfs = [PowerUtility.get_CF(key, production=False) for key in keys]
    if any(cfs) and any([i.power_utility.rate > 0 for i in systems]):
        other_utilities.append('Electricity consumption')
        values = [(f'{i} [{impact_indicators[j]}/kWh]' if i else 0) for i, j in zip(cfs, keys)]
        set_value('Electricity consumption', values)
    cfs = [PowerUtility.get_CF(key, consumption=False) for key in keys]
    if any(cfs) and any([i.power_utility.rate < 0 for i in systems]):
        other_byproducts.append('Electricity production')
        values = [(f'{i} [{impact_indicators[j]}/kWh]' if i else 0) for i, j in zip(cfs, keys)]
        set_value('Electricity production', values)
    for sys in systems:
        for key, process_impact_items in sys.process_impact_items.items():
            if key not in keys: continue
            for item in process_impact_items:
                if item.name not in process_items: process_items.append(item.name)
                value = item.inventory() * item.CF
                if not value: continue
                value = [0] * len(keys)    
                if item.basis != 'kg':
                    value[keys.index(key)] = f"{item.CF:.3g} [{impact_indicators[key]}/{item.basis}]"
                else:
                    value[keys.index(key)] = item.CF
                set_value(item.name, value)
        
    def reformat(name):
        name = name.replace('_', ' ')
        if name.islower(): name= name.capitalize()
        return name
    
    feeds = sorted({i.ID for i in feed_streams if any([i.has_impact(k) for k in keys])})
    coproducts = sorted({i.ID for i in product_streams if any([i.has_impact(k) for k in keys])})
    hus = bst.HeatUtility.sum_by_agent(sum([sys.heat_utilities for sys in systems], []))
    input_heating_agents = sorted(set([
        i.agent.ID for i in hus
        if any([i.has_impact(k) for k in keys])
        and i.flow * i.duty > 0. and i.flow > 1e-6
    ]))
    input_cooling_agents = sorted(set([
        i.agent.ID for i in hus
        if any([i.has_impact(k) for k in keys])
        and i.flow * i.duty < 0. and i.flow > 1e-6
    ]))
    output_heating_agents = sorted(set(
        [i.agent.ID for i in hus
         if any([i.has_impact(k) for k in keys])
         and i.flow * i.duty > 0. and i.flow < -1e-6
    ]))
    output_cooling_agents = sorted(set([
        i.agent.ID for i in hus
        if any([i.has_impact(k) for k in keys])
        and i.flow * i.duty < 0. and i.flow < -1e-6
    ]))
    index = {j: i for (i, j) in enumerate(feeds + input_heating_agents + input_cooling_agents + other_utilities + coproducts + other_byproducts + output_heating_agents + output_cooling_agents + process_items)}
    table_index = [*[('Inputs', reformat(i)) for i in feeds + input_heating_agents + input_cooling_agents + other_utilities],
                   *[('Outputs', reformat(i)) for i in coproducts + other_byproducts + output_heating_agents + output_cooling_agents],
                   *[(i, '') for i in process_items]]
    N_cols = len(keys)
    N_rows = len(table_index)
    data = np.zeros([N_rows, N_cols], dtype=object)
    for col, key in enumerate(keys):
        for stream in feed_streams + product_streams:
            try: ind = index[stream.ID]
            except: continue
            data[ind, col] = stream.get_CF(key)
        for hu in hus:
            try: ind = index[hu.agent.ID]
            except: continue
            CF, units = hu.get_CF(hu.agent.ID, key)
            data[ind, col] = f"{CF:.3g} [{impact_indicators[key]}/{units}]"
        for i, value in other_values.items():
            ind = index[i]
            data[ind, col] = value[col]
    columns = [f'{i} [{impact_indicators[i]}/kg]' for i in keys]
    return pd.DataFrame(data, 
                        index=pd.MultiIndex.from_tuples(table_index),
                        columns=columns)

def lca_inventory_table(systems, keys=None, items=None, system_names=None):
    isa = isinstance
    if isa(keys, str): keys = (keys,)
    if keys is None: keys = tuple(bst.settings.impact_indicators)
    if items:
        item = items[0]
        if isa(item, list): 
            items = sum(items, [])
        elif isa(item, tuple): 
            items = sum(items, ())
    items = frozenset(items)
    if isa(systems, bst.System): systems = [systems]
    PowerUtility = bst.PowerUtility
    other_utilities = []
    other_byproducts = []
    process_items = []
    other_values = {}
    def set_value(name, sys, value):
        if name in other_values:
            dct = other_values[name]
        else:
            other_values[name] = dct = {}
        dct[sys] = value
        
    for sys in systems:
        electricity_consumption = sys.power_utility.rate * sys.operating_hours
        if electricity_consumption > 0.: 
            if any([PowerUtility.get_CF(i, production=False) for i in keys]):
                if 'Electricity [kWhr/yr]' not in other_utilities: other_utilities.append('Electricity [kWhr/yr]')
                set_value('Electricity [kWhr/yr]', sys, electricity_consumption)
        elif electricity_consumption < 0.:
            if any([PowerUtility.get_CF(i, consumption=False) for i in keys]):
                if 'Electricity [kWhr/yr]' not in other_byproducts: other_byproducts.append('Electricity [kWhr/yr]')
                set_value('Electricity [kWhr/yr]', sys, -electricity_consumption)
        for key in keys:
            try: process_impact_items = sys.process_impact_items[key]
            except: continue
            for item in process_impact_items:
                if item.name not in process_items: process_items.append(item.name)
                value = item.inventory()
                if item.basis != 'kg':
                    value = f"{value} [{item.basis}/yr]"
                set_value(item.name, sys, value)
        
    def reformat(name):
        name = name.replace('_', ' ')
        if name.islower(): name= name.capitalize()
        return name
    
    feeds = sorted({i.ID for i in sum([i.feeds for i in systems], []) if any([i.has_impact(k) for k in keys]) and not i.isempty()})
    coproducts = sorted({i.ID for i in sum([i.products for i in systems], []) if (any([i.has_impact(k) for k in keys]) or i in items) and not i.isempty()})
    system_heat_utilities = [bst.HeatUtility.sum_by_agent(sys.heat_utilities) for sys in systems]
    input_heating_agents = sorted(set(sum([[i.agent.ID for i in hus if any([i.has_impact(k) for k in keys]) and i.flow * i.duty > 0. and i.flow > 1e-6] for hus in system_heat_utilities], [])))
    input_cooling_agents = sorted(set(sum([[i.agent.ID for i in hus if any([i.has_impact(k) for k in keys]) and i.flow * i.duty < 0. and i.flow > 1e-6] for hus in system_heat_utilities], [])))
    output_heating_agents = sorted(set(sum([[i.agent.ID for i in hus if any([i.has_impact(k) for k in keys]) and i.flow * i.duty > 0. and i.flow < -1e-6] for hus in system_heat_utilities], [])))
    output_cooling_agents = sorted(set(sum([[i.agent.ID for i in hus if any([i.has_impact(k) for k in keys]) and i.flow * i.duty < 0. and i.flow < -1e-6] for hus in system_heat_utilities], [])))
    index = {j: i for (i, j) in enumerate(feeds + input_heating_agents + input_cooling_agents + other_utilities + coproducts + other_byproducts + output_heating_agents + output_cooling_agents + process_items)}
    table_index = [*[('Inputs', reformat(i)) for i in feeds + input_heating_agents + input_cooling_agents + other_utilities],
                   *[('Outputs', reformat(i)) for i in coproducts + other_byproducts + output_heating_agents + output_cooling_agents],
                   *[(i, '') for i in process_items]]
    N_cols = len(systems)
    N_rows = len(table_index)
    data = np.zeros([N_rows, N_cols], dtype=object)
    for col, sys in enumerate(systems):
        for stream in sys.feeds + sys.products:
            try: ind = index[stream.ID]
            except: continue
            data[ind, col] = sys.get_mass_flow(stream)
        for hu in system_heat_utilities[col]:
            try: ind = index[hu.agent.ID]
            except: continue
            for key in keys:
                flow, units = hu.get_inventory(key)
                if flow:
                    flow = sys.operating_hours * flow
                    units = units.split('/')[0] + '/yr'
                    if units == 'kg/yr':
                        data[ind, col] = flow
                    else:
                        data[ind, col] = f"{flow} [{units}]"
                    continue
        for i, subdct in other_values.items():
            if sys not in subdct: continue
            value = subdct[sys]
            ind = index[i]
            data[ind, col] = value
    if system_names is None and len(systems) == 1:
        columns = ["Inventory [kg/yr]"]
    else:
        if system_names is None:
            system_names = [i.ID for i in systems]
        sys_units = " inventory [kg/yr]"
        columns = [i + sys_units for i in system_names]
    return pd.DataFrame(data, 
                        index=pd.MultiIndex.from_tuples(table_index),
                        columns=columns)

def lca_displacement_allocation_table(systems, key, items, 
                                      item_name=None, system_names=None):
    # Not ready for users yet
    isa = isinstance
    if isa(systems, bst.System): systems = [systems]
    PowerUtility = bst.PowerUtility
    other_utilities = []
    other_byproducts = []
    process_inventory = []
    other_values = {}
    impact_units = str(bst.settings.get_impact_indicator_units(key))
    def set_value(name, sys, CF, value):
        if name in other_values:
            dct = other_values[name]
        else:
            other_values[name] = dct = {}
        dct[sys] = (CF, value)
        
    for sys in systems:
        electricity_consumption = sys.power_utility.rate * sys.operating_hours
        if electricity_consumption > 0.: 
            cf = PowerUtility.get_CF(key, production=False)
            if cf:
                if 'Electricity' not in other_utilities: other_utilities.append('Electricity')
                set_value('Electricity', sys, f"{cf} {impact_units}/kWhr", electricity_consumption * cf)
        elif electricity_consumption < 0.:
            cf = PowerUtility.get_CF(key, consumption=False)
            if cf: 
                if 'Electricity' not in other_byproducts: other_byproducts.append('Electricity')
                set_value('Electricity', sys, f"{cf} {impact_units}/kWhr", - electricity_consumption * cf)
        try: process_impact_items = sys.process_impact_items[key]
        except: continue
        for item in process_impact_items:
            if item.name not in process_inventory: process_inventory.append(item.name)
            CF = item.CF
            value = item.impact()
            basis = item.basis
            if basis != 'kg':
                CF = f"{CF} [{impact_units}/{basis}"
                value = f"{value} [{basis}/yr]"
            set_value(item.name, sys, CF, value)
    
    if item_name is None: 
        item = items[0]
        if hasattr(item , 'ID'):
            item_name = item.ID.replace('_', ' ')
        else:
            item_name = item[0].ID.replace('_', ' ')
    feeds = sorted({i.ID for i in sum([i.feeds for i in systems], []) if i.has_impact(key)})
    coproducts = sorted({i.ID for i in sum([i.products for i in systems], []) if i.has_impact(key)})
    system_heat_utilities = [bst.HeatUtility.sum_by_agent(sys.heat_utilities) for sys in systems]
    input_heating_agents = sorted(set(sum([[i.agent.ID for i in hus if i.has_impact(key) and i.flow * i.duty > 0. and i.flow > 1e-6] for hus in system_heat_utilities], [])))
    input_cooling_agents = sorted(set(sum([[i.agent.ID for i in hus if i.has_impact(key) and i.flow * i.duty < 0. and i.flow > 1e-6] for hus in system_heat_utilities], [])))
    output_heating_agents = sorted(set(sum([[i.agent.ID for i in hus if i.has_impact(key) and i.flow * i.duty > 0. and i.flow < -1e-6] for hus in system_heat_utilities], [])))
    output_cooling_agents = sorted(set(sum([[i.agent.ID for i in hus if i.has_impact(key) and i.flow * i.duty < 0. and i.flow < -1e-6] for hus in system_heat_utilities], [])))
    inputs = [*feeds, *input_heating_agents, *input_cooling_agents, *other_utilities]
    outputs = [*coproducts, *other_byproducts, *output_heating_agents, *output_cooling_agents]
    keys = [*inputs, 'Total inputs', *outputs, 'Total outputs displaced', *process_inventory, 'Total']
    index = {j: i for (i, j) in enumerate(keys)}
    table_index = [*[('Inputs', _reformat(i)) for i in feeds + input_heating_agents + input_cooling_agents + other_utilities],
                   ('Total inputs', ''),
                   *[('Outputs displaced', _reformat(i)) for i in coproducts + other_byproducts + output_heating_agents + output_cooling_agents],
                   ('Total outputs displaced', ''),
                   *[("Process impacts", i) for i in process_inventory],
                   ("Total", '')]
    N_cols = len(systems) + 1
    N_rows = len(table_index)
    data = np.zeros([N_rows, N_cols], dtype=object)
    isa = isinstance
    for col, sys in enumerate(systems):
        item = items[col]
        if isa(item, bst.Stream): item = [item]
        item_flow = sum([sys.get_mass_flow(i) for i in item]) 
        for stream in sys.feeds + sys.products:
            try: 
                ind = index[stream.ID]
                data[ind, 0] = stream.get_CF(key)
            except: continue
            impact = sys.get_material_impact(stream, key)
            data[ind, col + 1] = impact / item_flow
        for hu in system_heat_utilities[col]:
            try: ind = index[hu.agent.ID]
            except: continue
            impact = sys.operating_hours * hu.get_impact(key)
            cf, basis = hu.get_CF(hu.agent.ID, key)
            data[ind, 0] = f"{cf} [{impact_units}{basis}]"
            data[ind, col + 1] = impact / item_flow
        for i, subdct in other_values.items():
            if sys not in subdct: continue
            cf, impact = subdct[sys]
            ind = index[i]
            data[ind, 0] = cf
            data[ind, col + 1] = impact / item_flow
    total_inputs_index = index['Total inputs']
    data[total_inputs_index, 1:] = total_inputs = data[:total_inputs_index, 1:].sum(axis=0)
    data[total_inputs_index, 0] = ''
    total_outputs_index = index['Total outputs displaced']
    data[total_outputs_index, 1:] = total_outputs = data[total_inputs_index + 1:total_outputs_index, 1:].sum(axis=0)
    data[total_outputs_index, 0] = ''
    data[-1, 1:] = total_inputs - total_outputs + data[total_outputs_index + 1:-1, 1:].sum(axis=0)
    data[-1, 0] = ''
    if system_names is None and len(systems) == 1:
        columns = [f"{key} [{impact_units}/kg*{item_name}]"]
    else:
        if system_names is None:
            system_names = [i.ID for i in systems]
        sys_units = f" {key} [{impact_units}/kg*{item_name}]"
        columns = [i + sys_units for i in system_names]
    return pd.DataFrame(data, 
                        index=pd.MultiIndex.from_tuples(table_index),
                        columns=(f'Characterization factor [{impact_units}/kg]', *columns))

def lca_property_allocation_factor_table(
        systems, property, basis=None, system_names=None, groups=None, products=None,
    ):
    if groups is None: groups = {}
    system_allocation_factors = [i.get_property_allocation_factors(property, groups, products=products) for i in systems]
    table_index = sorted(set(sum([tuple(i) for i in system_allocation_factors], ())))
    index = {j: i for i, j in enumerate(table_index)}
    N_cols = len(systems)
    N_rows = len(table_index)
    data = np.zeros([N_rows, N_cols], dtype=object)
    for col, factors in enumerate(system_allocation_factors):
        for key, value in factors.items():
            data[index[key], col] = value
    if system_names is None and len(systems) == 1:
        columns = [f"{_reformat(property)} allocation factors"]
    else:
        if system_names is None:
            system_names = [i.ID for i in systems]
        sys_units = f" {property.replace('_', ' ')} allocation factors"
        columns = [i + sys_units for i in system_names]
    return pd.DataFrame(data, 
                        index=table_index,
                        columns=columns)

def lca_displacement_allocation_factor_table(
        systems, items, key, system_names=None, groups=None
    ):
    if groups is None: groups = {}
    system_allocation_factors = [i.get_displacement_allocation_factors(j, key, groups) for i, j in zip(systems, items)]
    table_index = sorted(set(sum([tuple(i) for i in system_allocation_factors], ())))
    index = {j: i for i, j in enumerate(table_index)}
    N_cols = len(systems)
    N_rows = len(table_index)
    data = np.zeros([N_rows, N_cols], dtype=object)
    for col, factors in enumerate(system_allocation_factors):
        for key, value in factors.items():
            data[index[key], col] = value
    if system_names is None and len(systems) == 1:
        columns = [f"{key} Displacement allocation factors"]
    else:
        if system_names is None:
            system_names = [i.ID for i in systems]
        sys_units = " displacement allocation factors"
        columns = [i + sys_units for i in system_names]
    return pd.DataFrame(data, 
                        index=table_index,
                        columns=columns)

def environmental_impacts_table(system, products, units, allocation_method, keys=None):
    impact_indicators = bst.settings.impact_indicators
    if keys is None: keys = tuple(impact_indicators)
    index = []
    impact = []
    for product, basis in zip(products, units):
        for key in keys:
            index.append(
                (product if isinstance(product, str) else product.ID, 
                 f'{key} [{impact_indicators[key]}/{basis}]')
            )
            impact.append(
                system.get_product_impact(
                    product, key, allocation_method, basis, 
                )       
            )
    return pd.DataFrame(impact, index=pd.MultiIndex.from_tuples(index), columns=['Environmental impacts'])

# %% Helpful functions

def tables_to_excel(tables, writer, sheet='Sheet1', n_row=1, row_spacing=2): 
    """
    Save a list of tables as an excel file and return the row number at which
    another consecutive table would start.
    
    Parameters
    ----------
    tables : iterable[pandas.DataFrame]
        Tables to save to excel.
    writer : pandas.ExcelWritter
        Writer to manage data stream to excel.
    sheet : str
        Name of sheet to save data.
    n_row : int
        Row number to begin saving data.
    row_spacing : int
        Number of rows between tables.
    
    Returns
    -------
    n_row : int
        Row number for next table.
        
    """
    row_spacing += 1 # Account for Python index offset
    for t in tables:
        label = t.columns.name
        t.to_excel(writer, sheet_name=sheet,
                   startrow=n_row, index_label=label)
        n_row += len(t.index) + row_spacing
    return n_row

# %% Units

def unit_reaction_tables(units):
    isa = isinstance
    tables = []
    rxntypes = (tmo.Reaction, tmo.ReactionSet)
    for u in units:
        all_reactions = {rxn for rxn in u.__dict__.values() if isa(rxn, rxntypes)}
        for rxn in tuple(all_reactions):
            if hasattr(rxn, '_parent'):
                if rxn._parent in all_reactions: all_reactions.discard(rxn)
            elif hasattr(rxn, '_parent_index'):
                parent, index = rxn._parent_index
                if parent in all_reactions: all_reactions.discard(rxn)
        for rxn in all_reactions:
            df = rxn.to_df()
            df.columns.name = '-'.join([u.ID, u.line])
            tables.append(df)
    return tables

def scaled_up_equipment_table(units, transpose=True):
    """
    Return a table of the cost items (exponential scaling factors) of the
    unit operation classes in `units`. Parameters that are False for all
    cost items (e.g., no bounds) are left out.

    Parameters
    ----------
    units : iterable[Unit]
        Unit operations; only the first unit of each class is used and units
        without cost items are ignored.
    transpose : bool, optional
        Whether to list cost items as rows and parameters as columns.
        Defaults to True.

    Returns
    -------
    table : DataFrame

    """
    from ..units.factories import unit2df
    first_units = {}
    for u in units:
        if hasattr(u, 'cost_items'): first_units.setdefault(type(u), u)
    if not first_units: return pd.DataFrame()
    table = pd.concat([unit2df(u) for u in first_units.values()], axis=1)
    all_false = [all([value is False for value in row]) for row in table.itertuples(index=False)]
    table = table[[not i for i in all_false]]
    if transpose: table = table.T
    return table

def unit_result_tables(units,
                       include_utilities=False, 
                       include_total_cost=False,
                       include_installed_cost=False,
                       monetary_units=None): 
    """
    Return a list of results tables for each unit type.

    Parameters
    ----------
    units : iterable[Unit]
    monetary_units : tuple[str, float], optional
        Name of currency and its exchange rate per USD (e.g., ('SGD', 1.3)).
        Defaults to USD.
        
    Returns
    -------
    tables : list[DataFrame]
    
    """
    units = sorted(units, key=(lambda u: u.line))
    
    # Organize units by units of measure:
    organized = {}
    for u in units:
        uom = (*u._units.keys(), u.line)
        if uom in organized: organized[uom].append(u)
        else: organized[uom] = [u]
    
    # Make a list of tables, keeping all results with same keys in one table
    tables = []
    key = lambda u: u.ID
    for all_units in organized.values():
        # First table with units of measures
        all_units = sorted(all_units, key=key)
        u, *units = all_units
        empty_heat_utilities = []
        key_hook = None
        if all([i.line == 'Heat Exchanger' for i in all_units]):
            key_hook = lambda key: ('Purchase cost', 'Heat Exchanger') if key[0]=='Purchase cost' else key
            all_heat_utilities = sum([i.heat_utilities for i in all_units], ())
            for i in set([i.agent for i in all_heat_utilities]):
                if not i: continue
                heat_utility = HeatUtility()
                heat_utility.load_agent(i)
                empty_heat_utilities.append(heat_utility)
        empty_heat_utilities = tuple(empty_heat_utilities)
        table = u.results(include_utilities=include_utilities,
                          include_total_cost=include_total_cost,
                          include_installed_cost=include_installed_cost,
                          include_zeros=False,
                          external_utilities=empty_heat_utilities,
                          key_hook=key_hook)
        if table is None: continue
        for u in units:
            table[u.ID] = u.results(with_units=False, 
                                    include_utilities=include_utilities,
                                    include_total_cost=include_total_cost,
                                    include_installed_cost=include_installed_cost,
                                    include_zeros=False,
                                    external_utilities=empty_heat_utilities,
                                    key_hook=key_hook)
        if monetary_units is not None:
            currency, exchange_rate = monetary_units
            is_monetary = table['Units'].isin(('USD', 'USD/hr'))
            table.loc[is_monetary, table.columns[1:]] *= exchange_rate
            table.loc[is_monetary, 'Units'] = table.loc[is_monetary, 'Units'].str.replace('USD', currency)
        table.columns.name = (u.line, '')
        tables.append(table)
    return tables
    
def cost_table(tea, monetary_units=None): 
    """
    Return a cost table as a pandas DataFrame object.

    Parameters
    ----------
    tea : TEA
    monetary_units : tuple[str, float], optional
        Name of currency and its exchange rate per USD (e.g., ('SGD', 1.3)).
        Defaults to USD.
        
    Returns
    -------
    table : DataFrame

    """
    if monetary_units is None:
        currency, exchange_rate = 'USD', 1
    else:
        currency, exchange_rate = monetary_units
    factor = exchange_rate / 1e6
    columns = ('Unit operation',
               f'Purchase cost (10^6 {currency})',
               f'Utility cost (10^6 {currency}/yr)')
    units = sorted([i for i in tea.system.units if i._design or i._cost], key=lambda x: x.line)
    operating_days = tea.operating_days
    N_units = len(units)
    array = np.empty((N_units, 3), dtype=object)
    IDs = []
    types = array[0:, 0]
    C_cap = array[0:, 1]
    C_op = array[0:, 2]
    
    # Get data
    for i in range(N_units):
        unit = units[i]
        types[i] = unit.line
        C_cap[i] = unit.purchase_cost * factor
        C_op[i] = unit.utility_cost * operating_days * 24 * factor
        IDs.append(unit.ID)
    
    df = DataFrame(array, columns=columns, index=IDs)    
    if not tea.lang_factor:
        df[f'Installed cost (10^6 {currency})'] = [u.installed_cost * factor for u in units]
    
    return df

def heat_utility_tables(units, monetary_units=None): 
    """Return a list of utility tables for each heat utility source.
    
    Parameters
    ----------
    units : iterable[Unit]
    monetary_units : tuple[str, float], optional
        Name of currency and its exchange rate per USD (e.g., ('SGD', 1.3)).
        Defaults to USD.
        
    Returns
    -------
    tables : list[DataFrame]
        
    """
    if monetary_units is None:
        currency, exchange_rate = 'USD', 1
    else:
        currency, exchange_rate = monetary_units
    # Sort heat utilities by unit type, then by utility Type
    units = sorted(units, key=(lambda u: type(u).__name__))
    source = {}
    heat_utils = []
    for u in units:
        hus = u.heat_utilities
        if not hus: continue
        for i in hus: source[i] = u
        heat_utils.extend(hus)

    # Organize heatutility by ID
    heat_utils_dict = {}
    for i in heat_utils:
        ID = i.ID
        if ID in heat_utils_dict: heat_utils_dict[ID].append(i)
        else: heat_utils_dict[ID] = [i]
    
    # Make a list of tables, keeping all results with same Type in one table
    tables = []
    for Type, heat_utils in heat_utils_dict.items():
        data = []; index = []
        for hu in heat_utils:
            data.append((source[hu].line, hu.duty, hu.flow, hu.cost * exchange_rate))
            index.append(source[hu].ID)
        table = DataFrame(data, index=index,
                          columns=('Unit operation',
                                   'Duty (kJ/hr)',
                                   'Flow (kmol/hr)',
                                   f'Cost ({currency}/hr)'))
        table.columns.name = Type
        tables.append(table)
    return tables
    

def power_utility_table(units, monetary_units=None): 
    """
    Return a pandas DataFrame object of power utilities.
    
    Parameters
    ----------
    units : iterable[Unit]
    monetary_units : tuple[str, float], optional
        Name of currency and its exchange rate per USD (e.g., ('SGD', 1.3)).
        Defaults to USD.
        
    """
    if monetary_units is None:
        currency, exchange_rate = 'USD', 1
    else:
        currency, exchange_rate = monetary_units
    # Sort power utilities by unit type
    units = sorted(units, key=(lambda u: type(u).__name__))
    units = [u for u in units if u.power_utility]
    power_utilities = [u.power_utility for u in units]
    length = len(power_utilities)
    data = []
    for i, u, pu in zip(range(length), units, power_utilities):
        data.append((u.line, pu.rate, pu.cost * exchange_rate))
    df = DataFrame(data, index=[u.ID for u in units if u.power_utility],
                   columns=('Unit Operation', 'Rate (kW)', f'Cost ({currency}/hr)'))
    df.columns.name = 'Electricity'
    return df

def other_utilities_table(units, monetary_units=None):
    if monetary_units is None:
        currency, exchange_rate = 'USD', 1
    else:
        currency, exchange_rate = monetary_units
    # Sort fees by unit type, then by 
    units = sorted(units, key=(lambda u: type(u).__name__))
    
    # Make a list of tables, keeping all results with same Type in one table
    tables = []
    for name, price in bst.stream_prices.items():
        data = []; index = []
        for u in units:
            if name in u._inlet_utility_indices:
                s = u.ins[u._inlet_utility_indices[name]]
                if s.price or s.isempty(): continue
                flow = s.F_mass
                cost = flow * price * exchange_rate
                data.append(
                    (u.line, flow, cost)
                )
                index.append(u.ID)
            if name in u._outlet_utility_indices:
                s = u.outs[u._outlet_utility_indices[name]]
                if s.price or s.isempty(): continue
                flow = s.F_mass
                cost = flow * price * exchange_rate
                data.append(
                    (u.line, flow, -cost)
                )
                index.append(u.ID)
        if not data: continue
        table = DataFrame(data, index=index,
                          columns=('Unit operation',
                                   'Flow (kg/hr)',
                                   f'Cost ({currency}/hr)'))
        table.columns.name = name
        tables.append(table)
    return tables
    
# def lca_tables(sys):
#     all_feeds = [i for i in sys.feeds if i.characterization_factors]
#     all_products = [i for i in sys.products if i.characterization_factors]
#     net_electricity = bst.PowerUtility.sum([i.power_utility for i in sys.cost_units])
#     keys = list(net_electricity.characterization_factors)
#     keys = set(sum([list(i.characterization_factors) for i in (all_feeds + all_products)], keys))
#     tables = []
#     for key in keys:
#         feeds = [i for i in all_feeds if i.has_impact(key)]
#         mass_flows = [i.F_mass for i in feeds]
        
#         df = DataFrame(data, index=[])
#         tables.append(df)

# %% Streams

def stream_tables(streams, **stream_properties):
    streams_by_chemicals = {}
    stream_tables = []
    for i in streams:
        if not i: continue
        chemicals = i.chemicals
        if chemicals in streams_by_chemicals:
            streams_by_chemicals[chemicals].append(i)
        else:
            streams_by_chemicals[chemicals] = [i]
    for chemicals, streams in streams_by_chemicals.items():
        stream_tables.append(stream_table(streams, chemicals=chemicals, T='K', **stream_properties))
    return stream_tables

def stream_table(streams, flow='kg/hr', percent=True, chemicals=None, **props):
    """
    Return a stream table as a pandas DataFrame object.

    Parameters
    ----------
    streams : array_like[Stream]
    flow : str
        Units for flow rate.
    props : str
        Additional stream properties and units as key-value pairs
    
    """
    
    # Prepare rows and columns
    ss = sorted(sorted([i for i in streams if i.ID], key=lambda i: i.ID), key=_stream_key)
    if not chemicals: 
        all_chemicals = tuple(set([i.chemicals for i in ss]))
        sizes = [(i, chemical.size) for i, chemical in enumerate(all_chemicals)]
        index, size = max(sizes, key=lambda x: x[1])
        chemicals = all_chemicals[index]
    n = len(ss)
    m = chemicals.size
    p = len(props)
    array = np.empty((m+p+5, n), dtype=object)
    IDs = n*[None]
    sources = array[0, :]
    sinks = array[1, :]
    phases = array[2, :]
    prop_molar_data = array[3:3+p+1,:]
    flows = array[p+3, :]
    array[p+4, :] = ''
    fracs = array[p+5:m+p+5, :]
    for j in range(n):
        s = ss[j]
        sources[j] = s.source.ID if s.source else '-'
        sinks[j] = s.sink.ID if s.sink else '-'
        IDs[j] = s.ID
        phase = ''
        for i in s.phase:
            if i == 'l':
                phase += 'liquid|'
            elif i == 'L':
                phase += 'LIQUID|'
            elif i == 'g':
                phase += 'gas|'
            elif i == 's':
                phase += 'solid|'
            elif i == 'S':
                phase += 'SOLID|'
        phase = phase.rstrip('|')
        phases[j] = phase
        flow_j = s.get_flow(units=flow)
        flows[j] = net_j = flow_j.sum()
        if percent: net_j /= 100.
        fracs_j = flow_j/net_j if net_j > 1e-24 else 0
        if s.chemicals is chemicals:
            fracs[:, j] = fracs_j
        else:
            fracs[:, j] = 0.
            fracs[chemicals.get_index(s.chemicals.IDs), j] = fracs_j
        i = 0
        for attr, units in props.items():
            prop_molar_data[i, j] = s.get_property(attr, units)
            i += 1
    index = (
        'Source', 
        'Sink',
        'Phase', 
        *[f'{attr} ({units})' for attr, units in props.items()], 
        f'flow ({flow})',
        ('Composition [%]:' if percent else 'Composition:'),
        *chemicals.IDs
    )
    return DataFrame(array, columns=IDs, index=index)

def water_mass_balance_table(system):
    return mass_balance_table(system, 'Water')

def mass_balance_table(system, ID):
    ### Example table ###
    # Inputs, Stream-name:
    # - dilution water
    # Treated/recycled water, Stream-name:
    # - RO water
    # Lost, Stream-name:
    # - emissions
    # - brine
    # Reacted, Unit-name: 
    # - boiler combustion
    # - fermentation
    # Mass balance error (Inputs - Treated water - Lost - Reacted)
    name = tmo.utils.format_title
    index = []
    values = []
    ignored = {
        'cooling_water',
        'return_cooling_water',
        'chilled_water',
        'return_chilled_water',
        'recirculated_chilled_water',
        'fire_water',
    }
    def feed_(stream):
        try:
            value = stream.imass[ID]
        except:
            value = 0
        if not value or stream.ID in ignored: return 0
        values.append(
            value
        )
        index.append(
            ('Feeds', name(stream.ID))
        )
        return value
    
    def recycle_(stream):
        try:
            value = stream.imass[ID]
        except:
            value = 0
        if not value: return 0
        values.append(
            value
        )
        index.append(
            ('Treated/recycled', name(stream.ID))
        )
        return value
        
    def lost_(stream):
        try:
            value = stream.imass[ID]
        except:
            value = 0
        if abs(value) < 0.01 or stream.ID in ignored: return 0
        values.append(
            value
        )
        index.append(
            ('Losses', name(stream.ID))
        )
        return value
    
    def reacted_(unit):
        try:
            reacted = (
                sum([i.imass[ID] for i in unit.ins])
                - sum([i.imass[ID] for i in unit.outs])
            )
        except:
            reacted = 0
        if abs(reacted) < 0.1: return 0
        index.append(
            ('Reacted', name('_'.join([unit.line, unit.ID])))
        )
        values.append(
            reacted
        )
        return reacted
    
    try:
        PWC = system.flowsheet(bst.ProcessWaterCenter)
    except:
        recycled = 0
        PWC = None
    else:
        recycled = 0
        for s in (PWC.recycled_reverse_osmosis_grade_water, 
                  PWC.recycled_process_water):
            if isinstance(s.source, bst.Mixer):
                for i in s.source.ins: recycled += recycle_(i)
            else:
                recycled += recycle_(s)
    feed = 0
    for s in system.feeds:
        if s.sink is PWC: continue
        feed += feed_(s)
    lost = 0
    for i in system.products:
        if i.source is PWC: continue
        lost += lost_(i)
    reacted = 0
    for i in system.units:
        reacted += reacted_(i)
    index.append(
        ('Mass balance error (Feeds - Recycled - Losses - Reacted)', '')
    )
    values.append(
        round(feed - recycled - lost - reacted, 1)
    )
    return pd.DataFrame(
        values, pd.MultiIndex.from_tuples(index), columns=[f'{ID} (kg/hr)'],
    )
    