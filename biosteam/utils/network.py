# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2024, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Graph tools for unit operation networks.

This module has no dependencies (it does not import biosteam or thermosteam).
Units and streams are duck-typed: units are expected to have `ins`, `outs`,
`_outs`, `_universal`, `_interaction`, and `disconnect(join_ends)`; streams
are expected to have `sink`, `_sink`, `_source`, and `get_connection()`.
The :class:`~biosteam.Network` class, which builds on these tools, is defined
in `biosteam._network`.

"""
from __future__ import annotations

__all__ = (
    'disjunctions',
    'feed_complexity',
    'sort_feeds_big_to_small',
    'find_linear_and_cyclic_paths_with_recycle',
    'find_paths_with_and_without_recycle',
    'fill_path',
    'path_with_recycle_to_cyclic_path_with_recycle',
    'simplified_linear_paths',
    'remove_interaction_units',
)

#: Outlet ports of streams marked as disjunctions.
disjunctions = []

# %% Feed sorting

def feed_complexity(stream):
    if hasattr(stream, 'mol'):
        return stream.F_mass * (stream.mol != 0).sum()** 2
    else:
        return stream.F_mass

def sort_feeds_big_to_small(feeds, feed_priorities=None):
    """
    Sort feeds in place by priority. Feeds in `feed_priorities` (a dictionary
    of feed-priority pairs) are sorted by the given priority; other feeds are
    sorted from most to least complex (see `feed_complexity`).

    """
    if feeds:
        if feed_priorities is None: feed_priorities = {}
        feed_complexities = {i: feed_complexity(i) for i in feeds}
        def feed_priority(feed):
            if feed in feed_priorities:
                return feed_priorities[feed]
            elif feed:
                try:
                    return 1. - feed_complexities[feed] / max_complexity if max_complexity else 1.
                except:
                    return 2
            else:
                return 2.
        max_complexity = max(feed_complexities.values())
        feeds.sort(key=feed_priority)

# %% Path tools

def find_linear_and_cyclic_paths_with_recycle(feed, ends, units):
    paths_with_recycle, linear_paths = find_paths_with_and_without_recycle(
        feed, ends, units
    )
    cyclic_paths_with_recycle = [
        path_with_recycle_to_cyclic_path_with_recycle(i)
        for i in paths_with_recycle
    ]
    # Sorting is stable with reverse=True (ties keep their order).
    cyclic_paths_with_recycle.sort(key=lambda x: len(x[0]), reverse=True)
    return simplified_linear_paths(linear_paths), cyclic_paths_with_recycle

def find_paths_with_and_without_recycle(feed, ends, units):
    paths_without_recycle  = []
    paths_with_recycle = []
    fill_path(feed, [], paths_with_recycle, paths_without_recycle, ends, units)
    return paths_with_recycle, paths_without_recycle

def fill_path(feed, path, paths_with_recycle,
              paths_without_recycle,
              ends, units):
    # Depth-first search with an explicit stack (no recursion limit). Branches
    # are visited in the same order as a recursive search: the 2nd, 3rd, ...
    # outlets (each with a copy of the path) and lastly the 1st outlet (which
    # extends the path in place).
    stack = [(feed, path)]
    pop = stack.pop
    push = stack.append
    without_recycle = paths_without_recycle.append
    while stack:
        feed, path = pop()
        unit = feed.sink
        if not unit or unit._universal or unit not in units or feed in ends:
            without_recycle(path)
        elif unit in path:
            outs = unit.outs
            if len(outs) == 1 and outs[0] in ends:
                without_recycle(path)
            else:
                ends.add(feed)
                paths_with_recycle.append((path, feed))
        else:
            path.append(unit)
            outlets = unit._outs
            if outlets:
                push((outlets[0], path))
                for i in range(len(outlets) - 1, 0, -1):
                    push((outlets[i], path.copy()))

def path_with_recycle_to_cyclic_path_with_recycle(path_with_recycle):
    path, recycle = path_with_recycle
    unit = recycle.sink
    recycle_index = path.index(unit)
    return (path[recycle_index:], recycle)

def simplified_linear_paths(linear_paths):
    if not linear_paths: return linear_paths
    linear_paths.sort(key=len)
    # A unit is kept only in the last (longest) path that contains it.
    last = {}
    for i, path in enumerate(linear_paths):
        for unit in path: last[unit] = i
    simplified_paths = []
    for i, path in enumerate(linear_paths):
        path[:] = [unit for unit in path if last[unit] == i]
        if path: simplified_paths.append(path)
    simplified_paths.reverse()
    return simplified_paths


# %% Interaction units

def remove_interaction_units(units):
    new_units = []
    old_connections = []
    interaction_units = []
    for u in units:
        if u._interaction:
            for inlet, outlet in zip(u.ins, u.outs):
                old_connections.append(inlet.get_connection())
                old_connections.append(outlet.get_connection())
            interaction_units.append(u)
            continue
        new_units.append(u)
    for u in interaction_units:
        u.disconnect(join_ends=True)
    return new_units, old_connections
