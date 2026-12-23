# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Machine-readable reports: folders of text files (an index.md file, an ASCII
flowsheet, and a CSV file for each table) that AI agents and version control
can read.
"""
import os
from warnings import warn

__all__ = ()

sheet_descriptions = {
    'Flowsheet': (
        'ASCII diagram of the flowsheet. Units are shown in brackets (by ID); '
        'only feeds and products are labeled (by stream ID).'
    ),
    'Itemized costs': 'Equipment costs for all unit operations.',
    'Cash flow': 'Cash flow analysis by year.',
    'Stream table': 'Material flow rates and thermal conditions of all streams.',
    'Utilities': 'Utility requirements and costs for each unit operation.',
    'Design requirements': 'Detailed design results for each unit operation.',
    'Equipment scale-up': 'Exponential scaling factors of equipment purchase costs.',
    'Reactions': 'Stoichiometric reactions modeled in the system.',
    'Water mass balance': 'Mass balance of water including input, output, and reacted streams.',
    'CAPEX': 'Capital expenditures accounting.',
    'OPEX': 'Operating expenditures accounting.',
    'LCA Inventory': 'All input/output flows with environmental impacts.',
    'Allocation factors': 'Allocation factors for each product.',
    'Environmental impacts': 'Environmental impacts for each product.',
}

def file_name(name):
    """Return name with characters other than letters, digits, '-', and '.'
    replaced by underscores."""
    name = ''.join([i if (i.isalnum() or i in '-.') else '_' for i in str(name)])
    while '__' in name: name = name.replace('__', '_')
    return name.strip('_')

def table_label(table):
    """Return the label of a table (the name of its columns) as a string or None."""
    label = table.columns.name
    if isinstance(label, tuple):
        label = ' '.join([str(i) for i in label if i not in ('', None)])
    return str(label) if label else None

def flat_table(table):
    """Return table with columns flattened to a single header row (levels
    joined by ' | ')."""
    columns = table.columns
    if columns.nlevels > 1:
        table = table.copy()
        table.columns = [
            ' | '.join([str(j) for j in i if j not in ('', None)])
            for i in columns
        ]
    return table

def save_machine_readable_report(folder, title, description, tables,
                                 summary=(), diagram=None):
    """
    Save a report as a folder with an index (index.md), an ASCII flowsheet
    (flowsheet.txt), and a CSV file for each table.

    Parameters
    ----------
    folder : str
        Path of folder.
    title : str
        Title of index.
    description : str
        Description placed below the title of the index.
    tables : Iterable[tuple[str, Iterable[DataFrame]]]
        Sheet names (see `sheet_descriptions`) and tables. Empty tables are
        not saved. Files are named by sheet and table label (name of columns).
    summary : Iterable[tuple[str, Callable, str]]
        Name, getter, and units of metrics in the summary. Metrics that
        cannot be computed (or are None) are not included.
    diagram : Callable[str], optional
        Function that saves the ASCII flowsheet given the file path.

    """
    os.makedirs(folder, exist_ok=True)
    sections = [] # (sheet name, [(file name, table label, table), ...])
    if diagram is not None:
        try:
            diagram(os.path.join(folder, 'flowsheet.txt'))
        except Exception as error:
            warn(RuntimeWarning(f'failed to generate ASCII flowsheet; {error}'), stacklevel=3)
        else:
            sections.append(('Flowsheet', [('flowsheet.txt', None, None)]))
    used = {'index.md', 'flowsheet.txt'}
    for sheet, sheet_tables in tables:
        sheet_tables = [i for i in sheet_tables if not i.empty]
        if not sheet_tables: continue
        prefix = file_name(sheet).lower()
        files = []
        for n, table in enumerate(sheet_tables, 1):
            label = table_label(table)
            if label:
                name = f'{prefix}_{file_name(label)}'
            elif len(sheet_tables) == 1:
                name = prefix
            else:
                name = f'{prefix}_{n}'
            file = name + '.csv'
            n = 2
            while file in used:
                file = f'{name}_{n}.csv'
                n += 1
            used.add(file)
            table = flat_table(table)
            index_label = label if table.index.nlevels == 1 and table.index.name is None else None
            table.to_csv(os.path.join(folder, file), index_label=index_label)
            files.append((file, label, table))
        sections.append((sheet, files))
    with open(os.path.join(folder, 'index.md'), 'w', encoding='utf-8') as f:
        f.write(_index(title, description, summary, sections))

def _index(title, description, summary, sections):
    lines = [f'# {title}', '', description, '']
    rows = []
    for name, getter, units in summary:
        try: value = getter()
        except: continue # Metric is not available (e.g., missing operating hours)
        if value is None: continue
        rows.append(f'| {name} | {value:.6g} | {units} |')
    if rows:
        lines.extend([
            '## Summary', '',
            '| Metric | Value | Units |',
            '| --- | --- | --- |',
            *rows, '',
        ])
    for sheet, files in sections:
        lines.extend([f'## {sheet}', '', sheet_descriptions[sheet], ''])
        for file, label, table in files:
            if table is None:
                lines.append(f'- `{file}`')
            else:
                line = f'- `{file}` ({table.shape[0]} rows x {table.shape[1]} columns)'
                if label: line += f': {label}'
                lines.append(line)
        lines.append('')
    return '\n'.join(lines)
