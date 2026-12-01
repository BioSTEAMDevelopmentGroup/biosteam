# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Tests for the layout of ASCII flowsheets (`System.diagram(format='ascii')`).

Tests are in order of increasing complexity. Each test covers one new feature;
later tests only combine features already tested. Flowsheets are given as
nodes and edges, so biosteam is not loaded. When this module is run, each
flowsheet is also plotted with matplotlib.

"""
import os
import sys
import importlib.util

path = os.path.join(os.path.dirname(__file__), os.pardir, 'biosteam', 'digraph', 'ascii.py')
spec = importlib.util.spec_from_file_location('ascii_flowsheet', path)
ascii_flowsheet = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ascii_flowsheet)
PLOT = False # Whether to plot each flowsheet with matplotlib (True when this module is run)

def assert_flowsheet(nodes, edges, expected):
    """
    Assert the ASCII flowsheet of the given nodes (unit IDs in processing
    order) and edges (source, source index, label, sink index, sink; None for
    feeds and products) is as expected.
    """
    assert len(set(nodes)) == len(nodes), 'each unit must have a different name'
    actual = ascii_flowsheet.ascii_flowsheet([(i, i) for i in nodes], edges)
    if PLOT: ascii_flowsheet.ascii_plot(actual, title=sys._getframe(1).f_code.co_name)
    expected = expected.strip('\n')
    assert actual == expected, f"\nactual:\n{actual}\n\nexpected:\n{expected}"

def test_single_unit():
    nodes = ['P1']
    edges = [
        (None, 0, 'feed', 0, 'P1'),
        ('P1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[P1]->product
""")

def test_stream_labels():
    """Feeds and products are labeled by the first letters of their ID (up to 10 by default) followed by any digits; repeated labels are numbered. Full names are restored where they fit (labels at the edge of the diagram grow past it)."""
    nodes = ['M1', 'M2']
    edges = [
        (None, 0, 'sugarcane_juice', 0, 'M1'),
        ('M1', 0, '', 0, 'M2'),
        ('M1', 1, 'cooling_water_in', 0, None),
        ('M2', 1, 'cooling_water_out', 0, None),
        ('M2', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
sugarcane_juice->[M1]-------->[M2]->product
                  |            |
                  v            v
                  coolingwat1  cooling_water_out
""")

def test_unit_labels():
    """Units are labeled like streams (up to 10 letters by default)."""
    nodes = ['flash_tank_vessel_a', 'flash_tank_vessel_b']
    edges = [
        (None, 0, 'feed', 0, 'flash_tank_vessel_a'),
        ('flash_tank_vessel_a', 0, '', 0, 'flash_tank_vessel_b'),
        ('flash_tank_vessel_b', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[flashtankv1]->[flashtankv2]->product
""")

def test_units_in_series():
    nodes = ['P1', 'P2', 'P3']
    edges = [
        (None, 0, 'feed', 0, 'P1'),
        ('P1', 0, '', 0, 'P2'),
        ('P2', 0, '', 0, 'P3'),
        ('P3', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[P1]->[P2]->[P3]->product
""")

def test_multiple_feeds():
    """Feeds enter the left side, then the bottom and top of the unit (at its first letter)."""
    nodes = ['M1']
    edges = [
        (None, 0, 'feed1', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        (None, 0, 'feed3', 2, 'M1'),
        ('M1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
    feed3
        |
        v
feed1->[M1]->product
        ^
        |
    feed2
""")

def test_two_feeds():
    """A second feed enters the bottom of the unit."""
    nodes = ['M1']
    edges = [
        (None, 0, 'feed1', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        ('M1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed1->[M1]->product
        ^
        |
    feed2
""")

def test_multiple_products():
    """Products leave the right side, then the bottom and top of the unit (at its first letter)."""
    nodes = ['S1']
    edges = [
        (None, 0, 'feed', 0, 'S1'),
        ('S1', 0, 'product1', 0, None),
        ('S1', 1, 'product2', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[S1]->product1
       |
       v
       product2
""")

def test_too_many_feeds():
    """Feeds merge through a manifold when they do not fit on the unit."""
    nodes = ['M1']
    edges = [
        (None, 0, 'feed1', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        (None, 0, 'feed3', 2, 'M1'),
        (None, 0, 'feed4', 3, 'M1'),
        ('M1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed1--
      |
feed2-+>[M1]->product
      |
feed3-+
      |
feed4--
""")

def test_too_many_products():
    """Products split through a manifold when they do not fit on the unit."""
    nodes = ['S1']
    edges = [
        (None, 0, 'feed', 0, 'S1'),
        ('S1', 0, 'product1', 0, None),
        ('S1', 1, 'product2', 0, None),
        ('S1', 2, 'product3', 0, None),
        ('S1', 3, 'product4', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[S1]+->product1
          |
          +->product2
          |
          +->product3
          |
          -->product4
""")

def test_unconnected_sections():
    """Sections without connections between them are drawn separately."""
    nodes = ['P1', 'P2', 'P3']
    edges = [
        (None, 0, 'feed1', 0, 'P1'),
        ('P1', 0, 'product1', 0, None),
        (None, 0, 'feed2', 0, 'P2'),
        ('P2', 0, '', 0, 'P3'),
        ('P3', 0, 'product2', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed2->[P2]->[P3]->product2

feed1->[P1]->product1
""")

def test_feed_to_downstream_unit():
    """Feeds to a unit that already has an inlet from upstream come from below."""
    nodes = ['P1', 'M1']
    edges = [
        (None, 0, 'feed1', 0, 'P1'),
        ('P1', 0, '', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        ('M1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed1->[P1]->[M1]->product
              ^
              |
          feed2
""")

def test_split_to_two_units():
    """Outlets to units split through a manifold."""
    nodes = ['S1', 'P1', 'P2']
    edges = [
        (None, 0, 'feed', 0, 'S1'),
        ('S1', 0, '', 0, 'P1'),
        ('S1', 1, '', 0, 'P2'),
        ('P1', 0, 'product1', 0, None),
        ('P2', 0, 'product2', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[S1]->[P1]->product1
       |
       v
      [P2]->product2
""")

def test_merge_from_two_units():
    """Units off the main line with one outlet go straight up or down into the unit they feed."""
    nodes = ['P1', 'P2', 'M1']
    edges = [
        (None, 0, 'feed1', 0, 'P1'),
        (None, 0, 'feed2', 0, 'P2'),
        ('P1', 0, '', 0, 'M1'),
        ('P2', 0, '', 1, 'M1'),
        ('M1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed1->[P1]->[M1]->product
              ^
              |
      feed2->[P2]
""")

def test_parallel_streams():
    """Parallel streams between the same units are drawn as one line."""
    nodes = ['A1', 'B1']
    edges = [
        (None, 0, 'feed', 0, 'A1'),
        ('A1', 0, '', 0, 'B1'),
        ('A1', 1, '', 1, 'B1'),
        ('B1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[A1]->[B1]->product
""")

def test_manifolds_in_same_column():
    """Combines: multiple products, split to two units, feeds to downstream unit."""
    nodes = ['X1', 'Y1', 'M1']
    edges = [
        (None, 0, 'feed1', 0, 'X1'),
        (None, 0, 'feed2', 0, 'Y1'),
        ('X1', 0, 'product1', 0, None),
        ('X1', 1, '', 0, 'M1'),
        ('Y1', 0, 'product2', 0, None),
        ('Y1', 1, '', 1, 'M1'),
        ('M1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
      feed2->[Y1]->product2
              |
              v
feed1->[X1]->[M1]->product
        |
        v
        product1
""")

def test_manifold_beside_label():
    """Combines: multiple products, split to two units (lines keep clear of labels)."""
    nodes = ['S1', 'F1', 'H1', 'G1', 'P1']
    edges = [
        (None, 0, 'feed', 0, 'S1'),
        ('S1', 0, '', 0, 'F1'),
        ('S1', 1, 'fiber_fines', 0, None),
        ('F1', 0, '', 0, 'H1'),
        ('F1', 1, '', 0, 'P1'),
        ('H1', 0, '', 0, 'G1'),
        ('G1', 0, 'fines', 0, None),
        ('G1', 1, 'product', 0, None),
        ('P1', 0, 'side', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
            [P1]->side
             ^
             |
feed->[S1]->[F1]->[H1]->[G1]->fines
       |                 |
       v                 v
       fiber_fines       product
""")

def test_bypass_over_manifold():
    """Combines: multiple products, split to two units (a stream that skips units)."""
    nodes = ['B1', 'C1', 'D1']
    edges = [
        (None, 0, 'feed', 0, 'B1'),
        ('B1', 0, '', 0, 'C1'),
        ('B1', 1, '', 1, 'D1'),
        ('C1', 0, '', 0, 'D1'),
        ('C1', 1, 'p1', 0, None),
        ('C1', 2, 'p2', 0, None),
        ('D1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
             p2
             ^
             |
feed->[B1]->[C1]->[D1]->product
       |     |     ^
       |     v     |
       |     p1    |
       |           |
       -------------
""")

def test_products_on_separate_rows():
    """Products are never on rows right next to each other."""
    nodes = ['X1', 'G1', 'P1']
    edges = [
        (None, 0, 'feed', 0, 'X1'),
        ('X1', 0, '', 0, 'G1'),
        ('X1', 1, '', 0, 'P1'),
        ('G1', 0, 'product', 0, None),
        ('G1', 1, 'waste', 0, None),
        ('P1', 0, 'side', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[X1]->[G1]->product
       |     |
       |     v
       |     waste
       v
      [P1]->side
""")

def test_feeds_on_separate_rows():
    """Feeds are never on rows right next to each other."""
    nodes = ['M1', 'M2', 'P1']
    edges = [
        (None, 0, 'feed1', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        (None, 0, 'water', 0, 'M2'),
        ('M1', 0, '', 0, 'P1'),
        ('M2', 0, '', 1, 'P1'),
        ('P1', 0, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed1->[M1]->[P1]->product
        ^     ^
        |     |
    feed2     |
              |
      water->[M2]
""")

def test_simple_recycle():
    """Recycles go around the main line."""
    nodes = ['M1', 'S1']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'S1'),
        ('S1', 0, 'product', 0, None),
        ('S1', 1, '', 1, 'M1'),
    ]
    assert_flowsheet(nodes, edges, """
       -------
       |     |
       v     |
feed->[M1]->[S1]->product
""")

def test_recycle_through_unit():
    """Units in the return path of a recycle loop go on their own row."""
    nodes = ['M1', 'S1', 'H1']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'S1'),
        ('S1', 0, 'product', 0, None),
        ('S1', 1, '', 0, 'H1'),
        ('H1', 0, '', 1, 'M1'),
    ]
    assert_flowsheet(nodes, edges, """
       -----[H1]
       |     ^
       v     |
feed->[M1]->[S1]->product
""")

def test_recycle_through_many_units():
    """Long return paths of recycle loops wrap around the main line."""
    nodes = ['M1', 'S1', 'H1', 'H2', 'H3']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'S1'),
        ('S1', 0, 'product', 0, None),
        ('S1', 1, '', 0, 'H1'),
        ('H1', 0, '', 0, 'H2'),
        ('H2', 0, '', 0, 'H3'),
        ('H3', 0, '', 1, 'M1'),
    ]
    assert_flowsheet(nodes, edges, """
      [H3]<-[H2]
       |     ^
       |     |
       |    [H1]
       |     ^
       v     |
feed->[M1]->[S1]->product
""")

def test_overlapping_recycles():
    """Combines: units in series, simple recycle."""
    nodes = ['A1', 'B1', 'C1', 'D1']
    edges = [
        (None, 0, 'feed', 0, 'A1'),
        ('A1', 0, '', 0, 'B1'),
        ('B1', 0, '', 0, 'C1'),
        ('C1', 0, '', 0, 'D1'),
        ('C1', 1, '', 1, 'A1'),
        ('D1', 0, '', 1, 'B1'),
        ('D1', 1, 'product', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
             -------------
             |           |
             v           |
feed->[A1]->[B1]->[C1]->[D1]->product
       ^           |
       |           |
       -------------
""")

def test_section_in_empty_space():
    """Combines: unconnected sections, simple recycle (sections fill empty space)."""
    nodes = ['M1', 'S1', 'HX']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'S1'),
        ('S1', 0, 'product', 0, None),
        ('S1', 1, '', 1, 'M1'),
    ]
    assert_flowsheet(nodes, edges, """
       -------     [HX]
       |     |
       v     |
feed->[M1]->[S1]->product
""")

def test_manifold_into_unit_above():
    """Combines: split to two units, simple recycle."""
    nodes = ['M1', 'C1', 'S1', 'B1']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'C1'),
        ('C1', 0, '', 0, 'S1'),
        ('C1', 1, '', 0, 'B1'),
        ('B1', 0, 'waste', 0, None),
        ('S1', 0, 'product', 0, None),
        ('S1', 1, '', 1, 'M1'),
    ]
    assert_flowsheet(nodes, edges, """
       -------------
       |           |
       v           |
feed->[M1]->[C1]->[S1]->product
             |
             v
            [B1]->waste
""")

def test_manifold_into_unit_below():
    """Combines: split to two units, feed to downstream unit (the bus goes straight down into units below whose left side has a feed)."""
    nodes = ['C1', 'S2', 'C2']
    edges = [
        (None, 0, 'feed', 0, 'C1'),
        ('C1', 0, '', 0, 'S2'),
        ('C1', 1, '', 0, 'C2'),
        ('S2', 0, 'product', 0, None),
        (None, 0, 'wash', 1, 'C2'),
        ('C2', 0, 'cake', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
feed->[C1]->[S2]->product
       |
       v
wash->[C2]->cake
""")

# %% Combined features (each already tested)

def test_recycle_to_same_unit():
    """Combines: multiple products, simple recycle."""
    nodes = ['ST']
    edges = [
        (None, 0, 'feed', 0, 'ST'),
        ('ST', 0, 'vapor', 0, None),
        ('ST', 1, '', 1, 'ST'),
        ('ST', 2, 'liquid', 0, None),
    ]
    assert_flowsheet(nodes, edges, """
       ----
       |  |
       v  |
feed->[ST]+->vapor
          |
          -->liquid
""")

def test_recycle_through_unit_with_side_feed():
    """Combines: units in series, feed to downstream unit, recycle through unit."""
    nodes = ['S1', 'M1', 'O1', 'H1']
    edges = [
        (None, 0, 'feed', 0, 'S1'),
        ('S1', 0, '', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        ('M1', 0, '', 0, 'O1'),
        ('O1', 0, 'product', 0, None),
        ('O1', 1, '', 0, 'H1'),
        ('H1', 0, '', 1, 'S1'),
    ]
    assert_flowsheet(nodes, edges, """
       -----------[H1]
       |           ^
       v           |
feed->[S1]->[M1]->[O1]->product
             ^
             |
         feed2
""")

def test_two_recycle_loops():
    """Combines: units in series, simple recycle, recycle through unit."""
    nodes = ['M1', 'M2', 'S1', 'S2', 'H1']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'M2'),
        ('M2', 0, '', 0, 'S1'),
        ('S1', 0, '', 0, 'S2'),
        ('S2', 0, 'product', 0, None),
        ('S2', 1, '', 1, 'M2'),
        ('S1', 1, '', 0, 'H1'),
        ('H1', 0, '', 1, 'M1'),
    ]
    assert_flowsheet(nodes, edges, """
             -------------
             |           |
             v           |
feed->[M1]->[M2]->[S1]->[S2]->product
       ^           |
       |           v
       -----------[H1]
""")

def test_long_recycle_loop_with_inner_recycle():
    """Combines: units in series, feed to downstream unit, simple recycle,
    recycle through many units."""
    nodes = ['S1', 'M1', 'O1', 'R1', 'X1', 'G1', 'A1', 'F1', 'H1', 'B1', 'C1']
    edges = [
        (None, 0, 'feed', 0, 'S1'),
        ('S1', 0, '', 0, 'M1'),
        (None, 0, 'feed2', 1, 'M1'),
        ('M1', 0, '', 0, 'O1'),
        ('O1', 0, '', 0, 'R1'),
        ('R1', 0, '', 0, 'X1'),
        ('X1', 0, '', 0, 'G1'),
        ('G1', 0, 'product', 0, None),
        ('R1', 1, '', 2, 'M1'),
        ('O1', 1, '', 0, 'A1'),
        ('A1', 0, '', 0, 'F1'),
        ('F1', 0, '', 0, 'H1'),
        ('H1', 0, '', 0, 'B1'),
        ('B1', 0, '', 0, 'C1'),
        ('C1', 0, '', 1, 'S1'),
    ]
    assert_flowsheet(nodes, edges, """
              -------------
              |           |
              v           |
feed->[S1]-->[M1]->[O1]->[R1]->[X1]->[G1]->product
       ^      ^     |
       |      |     v
       |  feed2    [A1]
      [C1]          |
       ^            |
       |            v
      [B1]<-[H1]<--[F1]
""")

def test_connectors_before_extensions():
    """A stream between units on opposite sides of the main line ([R1] above,
    [S1] below) is split between connectors ([R1]->[S1*] and [R1*]->[S1])
    instead of extending streams of the main line so the line can cross it
    (connectors take priority over extensions). Lines of any length are
    better than connectors ([S1]->[S2] goes around the end of the main line).
    Combines: units in series, recycle through many units, overlapping
    recycles."""
    nodes = ['M1', 'M2', 'M3', 'M4', 'M5', 'M6', 'M7', 'M8', 'M9', 'R1', 'S1', 'R2', 'S2']
    edges = [
        (None, 0, 'feed', 0, 'M1'),
        ('M1', 0, '', 0, 'M2'),
        ('M2', 0, '', 0, 'M3'),
        ('M3', 0, '', 0, 'M4'),
        ('M4', 0, '', 0, 'M5'),
        ('M5', 0, '', 0, 'M6'),
        ('M6', 0, '', 0, 'M7'),
        ('M7', 0, '', 0, 'M8'),
        ('M8', 0, '', 0, 'M9'),
        ('M9', 0, 'product', 0, None),
        ('M6', 1, '', 0, 'R1'),
        ('R1', 0, '', 0, 'S1'),
        ('S1', 0, '', 1, 'M2'),
        ('R1', 1, 'purge', 0, None),
        ('M7', 1, '', 0, 'R2'),
        ('R2', 0, '', 0, 'S2'),
        ('S2', 0, '', 1, 'M3'),
        ('S1', 1, '', 1, 'S2'),
    ]
    assert_flowsheet(nodes, edges, """
                   --------------------------------------
                   |                                    |
                   |               [S1*]                |
                   |                 ^                  |
                   |                 |           [R2]->[S2]
                   |                [R1]->purge   ^     ^
                   |                 ^            |     |
                   |                 |     --------     -------------
                   v                 |     |                        |
feed->[M1]->[M2]->[M3]->[M4]->[M5]->[M6]->[M7]->[M8]->[M9]->product |
             ^                                                      |
             |                                                      |
             ---------------------------[S1]<-[R1*]                 |
                                         |                          |
                                         ----------------------------
""")

def test_sugarcane_biorefinery():
    """Combines all features: the structure of the sugarcane-to-ethanol biorefinery
    in biorefineries.sugarcane (biosteam is not loaded)."""
    nodes = ['U101', 'U102', 'U103', 'U201', 'S201', 'M201', 'T202', 'H201', 'T203', 'P201', 'T204', 'T205', 'P202', 'M202', 'H202', 'T206', 'C201', 'C202', 'P203', 'S202', 'F301', 'P306', 'M301', 'H301', 'R301', 'T301', 'C301', 'S302', 'D301', 'M302', 'P301', 'H302', 'D302', 'P302', 'M303', 'D303', 'H303', 'U301', 'H304', 'T302', 'P304', 'T303', 'P305', 'M304', 'T304', 'P303', 'M305', 'U202', 'M401', 'HXN', 'CWP', 'CT', 'BT', 'PWC']
    edges = [
        (None, None, 'sugarcane', 0, 'U101'),
        ('U101', 0, 's1', 0, 'U102'),
        ('U102', 0, 's2', 0, 'U103'),
        ('U102', 1, 's3', None, None),
        ('U103', 0, 'stream_1', 0, 'U201'),
        ('M201', 0, 's4', 1, 'U201'),
        ('U201', 0, 's5', 0, 'U202'),
        ('U201', 1, 's6', 0, 'S201'),
        ('S201', 0, 's8', 0, 'T202'),
        ('S201', 1, 's7', 0, 'M201'),
        (None, None, 'imbibition_water', 1, 'M201'),
        ('T202', 0, 'stream', 0, 'H201'),
        ('H201', 0, 's9', 0, 'T203'),
        (None, None, 'H3PO4', 1, 'T203'),
        ('T203', 0, 's10', 0, 'P201'),
        ('P201', 0, 's11', 0, 'T205'),
        (None, None, 'lime', 0, 'T204'),
        ('T204', 0, 's12', 1, 'T205'),
        ('T205', 0, 's13', 0, 'P202'),
        ('P202', 0, 's14', 0, 'M202'),
        ('P203', 0, 's15', 1, 'M202'),
        ('M202', 0, 's16', 0, 'H202'),
        ('H202', 0, 's17', 0, 'T206'),
        (None, None, 'polymer', 1, 'T206'),
        ('T206', 0, 's18', 0, 'C201'),
        ('C201', 0, 'stream_2', 0, 'S202'),
        ('C201', 1, 's19', 0, 'C202'),
        (None, None, 'rvf_wash_water', 1, 'C202'),
        ('C202', 0, 'filter_cake', None, None),
        ('C202', 1, 's20', 0, 'P203'),
        ('S202', 0, 'juice', 0, 'F301'),
        ('S202', 1, 'fiber_fines', None, None),
        ('F301', 0, 's21', 0, 'P306'),
        ('F301', 1, 'evaporator_condensate', 1, 'M305'),
        ('P306', 0, 's22', 0, 'M301'),
        (None, None, 'dilution_water', 1, 'M301'),
        ('M301', 0, 's23', 0, 'H301'),
        ('H301', 0, 's24', 0, 'R301'),
        ('S302', 0, 's29', 1, 'R301'),
        ('R301', 0, 'CO2', 1, 'D301'),
        ('R301', 1, 's25', 0, 'T301'),
        ('T301', 0, 's26', 0, 'C301'),
        ('C301', 0, 's27', 0, 'S302'),
        ('C301', 1, 's28', 0, 'M302'),
        ('S302', 1, 'yeast', None, None),
        (None, None, 'stripping_water', 0, 'D301'),
        ('D301', 0, 'vent', None, None),
        ('D301', 1, 's30', 1, 'M302'),
        ('M302', 0, 'beer', 0, 'P301'),
        ('P301', 0, 's31', 0, 'H302'),
        ('P302', 0, 's33', 1, 'H302'),
        ('H302', 0, 's34', 0, 'D302'),
        ('H302', 1, 'vinasse', None, None),
        ('D302', 0, 'distilled_beer', 0, 'M303'),
        ('D302', 1, 's32', 0, 'P302'),
        ('U301', 0, 's39', 1, 'M303'),
        ('M303', 0, 's35', 0, 'D303'),
        ('D303', 0, 's36', 0, 'H303'),
        ('D303', 1, 's37', 0, 'P303'),
        ('H303', 0, 's38', 0, 'U301'),
        ('U301', 1, 's40', 0, 'H304'),
        ('H304', 0, 's41', 0, 'T302'),
        ('T302', 0, 's42', 0, 'P304'),
        ('P304', 0, 's43', 1, 'M304'),
        (None, None, 'denaturant', 0, 'T303'),
        ('T303', 0, 's44', 0, 'P305'),
        ('P305', 0, 's45', 0, 'M304'),
        ('M304', 0, 's46', 0, 'T304'),
        ('T304', 0, 'ethanol', None, None),
        ('P303', 0, 'recycle_process_water', 0, 'M305'),
        ('M305', 0, 's47', 2, 'PWC'),
        ('U202', 0, 'bagasse', 0, 'M401'),
        ('M401', 0, 's48', 0, 'BT'),
        (None, None, 'cooling_tower_makeup_water', 0, 'CT'),
        (None, None, 'cooling_tower_chemicals', 1, 'CT'),
        ('CT', 0, 'cooling_tower_blowdown', None, None),
        ('CT', 1, 'cooling_tower_evaporation', None, None),
        (None, None, 's49', 1, 'BT'),
        (None, None, 'boiler_makeup_water', 2, 'BT'),
        (None, None, 'natural_gas', 3, 'BT'),
        (None, None, 's50', 4, 'BT'),
        (None, None, 's51', 5, 'BT'),
        (None, None, '', 6, 'BT'),
        ('BT', 0, 'emissions', None, None),
        ('BT', 1, 'rejected_water_and_blowdown', None, None),
        ('BT', 2, 'ash_disposal', None, None),
        (None, None, 's52', 0, 'PWC'),
        (None, None, 'makeup_RO_water', 1, 'PWC'),
        (None, None, 's53', 3, 'PWC'),
        ('PWC', 0, 's54', None, None),
        ('PWC', 1, 's55', None, None),
        ('PWC', 2, 's56', None, None),
    ]
    assert_flowsheet(nodes, edges, """
                             imbibition_water                                                       ------------------------[P203]
                                            |                                                       |                        ^
                                            v                                                       |                        |
                                    -------[M201]                                                   |      rvf_wash_water->[C202]->filter_cake                                  ---------------[S302]->yeast            -------[P302]   -------------------------
                                    |       ^                                                       |                       ^                                                   |               ^                       |       ^       |                       |
                                    v       |                                                       v                       |                                                   v               |                       v       |       v                       |
sugarcane->[U101]->[U102]->[U103]->[U201]->[S201]->[T202]->[H201]->[T203]->[P201]->[T205]->[P202]->[M202]->[H202]->[T206]->[C201]->[S202]----->[F301]->[P306]->[M301]->[H301]->[R301]->[T301]->[C301]->[M302]->[P301]->[H302]->[D302]->[M303]->[D303]->[H303]->[U301]->[H304]->[T302]->[P304]->[M304]->[T304]->ethanol
                    |               |                               ^               ^                               ^               |           |               ^               |                       ^               |                       |                                               ^
                    v               |                               |               |                               |               v           |               |               |                       |               v        ---------------|--------                                       |
                    s3              |                           H3PO4        lime->[T204]                     polymer               fiberfines  |  dilution_water               |                       |               vinasse  |              |       |                  denaturant->[T303]->[P305]
                                    v                                                                                                           |                               |                       |                        |              v       v
                                   [U202]->[M401]->[BT]+->emissions                                                                             |                               |  ----------------------                        |             [P303]->[M305]->[PWC]+->s54
                                                    ^  |                                                                                        |                               v  |                                             |                              ^   |
                                                    |  +->rejected_water_and_blowdown                                                           |             stripping_water->[D301]->vent                                      |                              |   +->s55
                                                s49-+  |                                                                                        |                                                                                |                          s52-+   |
                                                    |  -->ash_disposal                                                                          ----------------------------------------------------------------------------------                              |   -->s56
                                boiler_makeup_water-+                                                                                                                                                                                           makeup_RO_water-+
                                                    |                                                                                                                                                                                                           |
                                        natural_gas-+                                                           cooling_tower_evaporation                                                                                                                   s53--
                                                    |                                                           ^
                                                s50-+                                                           |
                                                    |                              cooling_tower_makeup_water->[CT]->cooling_tower_blowdown
                                                s51-+                                                           ^
                                                    |                                                           |
                                                   --                                     cooling_tower_chemicals                                                                                                                                                                                         [HXN]  [CWP]
""")

def test_corn_biorefinery():
    """Combines all features: the structure of the corn-to-ethanol biorefinery
    in biorefineries.corn (biosteam is not loaded)."""
    nodes = ['MH101', 'V102', 'MH103', 'M104', 'V105', 'W106', 'V107', 'V403', 'P404', 'V317', 'P318', 'V301', 'P302', 'V319', 'P320', 'V303', 'P304', 'V305', 'V307', 'P311', 'E312', 'E313', 'V314', 'P308', 'HX101', 'V310', 'E316', 'V321', 'P322', 'E401', 'E402', 'V405', 'P406', 'MX', 'P407', 'V412', 'PX', 'P301', 'E413', 'T501', 'P502', 'V601', 'P602', 'C603', 'S1', 'V605', 'P606', 'Ev607', 'C603_2', 'MH604', 'MX6', 'D610', 'MH612', 'X611', 'MX3', 'T503_T507', 'HX500', 'X504', 'HX501', 'V511', 'P512', 'V509', 'P510', 'MX4', 'V513', 'P508', 'V409', 'P410', 'MX5', 'other_facilities', 'T608']
    edges = [
        (None, None, 'corn', 0, 'MH101'),
        ('MH101', 0, 's1', 0, 'V102'),
        ('V102', 0, 's2', 0, 'MH103'),
        ('MH103', 0, 's3', 0, 'M104'),
        ('MH103', 1, 's4', None, None),
        ('M104', 0, 's5', 0, 'V105'),
        ('V105', 0, 's6', 0, 'W106'),
        ('W106', 0, 's7', 0, 'V107'),
        ('V107', 0, 's8', 0, 'V307'),
        (None, None, 'yeast', 0, 'V403'),
        ('V403', 0, 's34', 0, 'P404'),
        ('P404', 0, 's35', 1, 'V405'),
        (None, None, 'gluco_amylase', 0, 'V317'),
        ('V317', 0, 's25', 0, 'P318'),
        ('P318', 0, 's26', 0, 'V321'),
        (None, None, 'alpha_amylase', 0, 'V301'),
        ('V301', 0, 's9', 0, 'P302'),
        ('P302', 0, 's10', 1, 'V307'),
        (None, None, 'sulfuric_acid', 0, 'V319'),
        ('V319', 0, 's27', 0, 'P320'),
        ('P320', 0, 's28', 1, 'V321'),
        (None, None, 'ammonia', 0, 'V303'),
        ('V303', 0, 's11', 0, 'P304'),
        ('P304', 0, 's12', 2, 'V307'),
        (None, None, 'lime', 0, 'V305'),
        ('V305', 0, 's13', 3, 'V307'),
        (None, None, 'recycled_process_water', 4, 'V307'),
        ('S1', 0, 'backwater', 5, 'V307'),
        ('V307', 0, 's14', 0, 'P311'),
        ('P311', 0, 's15', 0, 'E312'),
        ('P308', 0, 's20', 1, 'E312'),
        ('E312', 0, 's16', 0, 'E313'),
        ('E312', 1, 's17', 0, 'HX101'),
        (None, None, 'steam', 1, 'E313'),
        ('E313', 0, 's18', 0, 'V314'),
        ('V314', 0, 's19', 0, 'P308'),
        ('HX101', 0, 's21', 0, 'V310'),
        ('V310', 0, 's22', 0, 'E316'),
        ('P407', 0, 's38', 1, 'E316'),
        ('E316', 0, 's23', 2, 'V321'),
        ('E316', 1, 's24', 0, 'V412'),
        ('V321', 0, 's29', 0, 'P322'),
        ('P322', 0, 's30', 0, 'E401'),
        ('MX', 0, 's44', 1, 'E401'),
        ('E401', 0, 's31', 0, 'E402'),
        ('E401', 1, 's32', 0, 'P407'),
        ('E402', 0, 's33', 0, 'V405'),
        ('V405', 0, 'CO2', 1, 'V409'),
        ('V405', 1, 's36', 0, 'P406'),
        ('P406', 0, 's37', 0, 'MX'),
        ('V412', 0, 's39', 0, 'PX'),
        ('PX', 0, 's40', 0, 'P301'),
        ('P301', 0, 's45', 0, 'E413'),
        ('P502', 0, 's47', 1, 'E413'),
        ('E413', 0, 's48', 0, 'T501'),
        ('E413', 1, 'stillage', 0, 'V601'),
        ('T501', 0, 'distilled_beer', 0, 'MX3'),
        ('T501', 1, 's46', 0, 'P502'),
        ('V601', 0, 's61', 0, 'P602'),
        ('P602', 0, 's62', 0, 'C603'),
        ('C603', 0, 's63', 0, 'MH604'),
        ('C603', 1, 's64', 0, 'S1'),
        ('S1', 1, 's66', 0, 'V605'),
        ('V605', 0, 's67', 0, 'P606'),
        ('P606', 0, 's68', 0, 'Ev607'),
        ('Ev607', 0, 's69', 0, 'C603_2'),
        ('Ev607', 1, 's70', 0, 'MX5'),
        ('C603_2', 0, 'crude_oil', None, None),
        ('C603_2', 1, 's71', 0, 'MX6'),
        ('MH604', 0, 's65', 1, 'MX6'),
        ('MX6', 0, 's73', 0, 'D610'),
        (None, None, 'dryer_air', 1, 'D610'),
        (None, None, 'natural_gas', 2, 'D610'),
        ('D610', 0, 's74', 0, 'MH612'),
        ('D610', 1, 's75', 0, 'X611'),
        ('D610', 2, 's76', None, None),
        ('MH612', 0, 'DDGS', None, None),
        (None, None, 'oxidizer_air', 1, 'X611'),
        (None, None, 's77', 2, 'X611'),
        ('X611', 0, 's78', None, None),
        ('X504', 0, 's53', 1, 'MX3'),
        ('MX3', 0, 's49', 0, 'T503_T507'),
        ('T503_T507', 0, 's50', 0, 'HX500'),
        ('T503_T507', 1, 's51', 0, 'P508'),
        ('HX500', 0, 's52', 0, 'X504'),
        ('X504', 1, 's54', 0, 'HX501'),
        ('HX501', 0, 's55', 0, 'V511'),
        ('V511', 0, 's56', 0, 'P512'),
        ('P512', 0, 's57', 1, 'MX4'),
        (None, None, 'denaturant', 0, 'V509'),
        ('V509', 0, 's58', 0, 'P510'),
        ('P510', 0, 's59', 0, 'MX4'),
        ('MX4', 0, 's60', 0, 'V513'),
        ('V513', 0, 'ethanol', None, None),
        ('P508', 0, 'recycle_process_water', 2, 'MX5'),
        (None, None, 'scrubber_water', 0, 'V409'),
        ('V409', 0, 's41', None, None),
        ('V409', 1, 's42', 0, 'P410'),
        ('P410', 0, 's43', 1, 'MX5'),
        ('MX5', 0, 's72', 0, 'T608'),
        (None, None, '', 0, 'other_facilities'),
        ('other_facilities', 0, 's79', None, None),
        (None, None, 'makeup_water', 1, 'T608'),
        (None, None, '', 2, 'T608'),
        (None, None, '', 3, 'T608'),
        ('T608', 0, 'process_water', None, None),
        ('T608', 1, 'wastewater', None, None),
        ('T608', 2, '', None, None),
    ]
    assert_flowsheet(nodes, edges, """
                                                                                                                                                       [MX5*]
                                                                                                                                                          ^
                                                                                                                                                          |
                                                                                                                                                         [P508]
                                                                                                                                        --[P502]          ^
                                                          lime->[V305]                                                                  |  ^       -------|---------------------           denaturant->[V509]->[P510]                            s77
                                                                 |                                                                      |  |       |      |                    |                                |                                  |
                                                                 -------                                                                |  |       v      |                    |                                v                                  v
                                                                       |                                                                | [T501]->[MX3]->[TT503507]->[HX500]->[X504]->[HX501]->[V511]->[P512]->[MX4]->[V513]->ethanol oxidizerai->[X611]->s78
                                         alpha_amylase->[V301]->[P302] |                                                                |  ^                                                                                                       ^
                                                                 |     |                                                                |  |                                                                [MH604*]                               |
                                                                 +-----+----------------------------------------------------------------|--|-----------------------------                                        |             ---------------------
                                                                 v                                                                      v  |                            |                                        v             |
corn->[MH101]->[V102]->[MH103]->[M104]->[V105]->[W106]->[V107]->[V307]->[P311]->[E312]->[HX101]->[V310]->[E316]->[V412]->[PX]->[P301]->[E413]->[V601]->[P602]->[C603]->[S1]->[V605]->[P606]->[Ev607]->[C6032]-->[MX6]-------->[D610]+->[MH612]->DDGS
                        |                                        ^  ^            |  ^                     |  ^                                                  |                             |        |                       ^    |
                        v                                        |  |            |  |                     ---|-------------------------------                   -->[MH604*]       -------------        v                       |    -->s76
                        s4                  recycled_process_water  |            |  --------------           |                              |                                     |                    crude_oil     dryer_air-+
                                                                    |            v               |           |                              |             yeast->[V403]->[P404]   |                                            |
                                                                    |    steam->[E313]->[V314]->[P308]     ---                              v                             |       | --[P508*]                      natural_gas--
                                                                    |                                      |   glucoamyla->[V317]->[P318]->[V321]->[P322]                 |       | |
                                                  ammonia->[V303]->[P304]                                  |                                ^       |                     |       v v
                                                                                                           |                                |       |                     |      [MX5]-------->[T608]+->process_water
                                                                                                           |                                |       |                     |       ^             ^    |
                                                                                                           |     sulfuric_acid->[V319]->[P320]      |                     |       |             |    +->wastewater
                                                                                                           |                                        |                     |       |  makeupwate-+    |
                                                                                                           |                                        |                     |       |             |    -->
                                                                                                           |                                        |                     |       |            -+
                                                                                                           |                                        |                     |       |             |
                                                                                                           |                                        |                     |       |            --
                                                                                                           |                                        |                     |       |                    [MX6*]
                                                                                                           |                                        | --[MX*]             |       |                       ^
                                                                                                           |                                        | |                   |       -------------           |
                                                                                                           |                                        v v                   v                   |      [MH604]
                                                                                                           |                                       [E401]------->[E402]->[V405]----->[V409]->[P410]   ^
                                                                                                           |                                         |                    |           ^  |            |
                                                                                                           |                                         |                    |           |  v        [C603*]
                                                                                                           |                                         v                    |  scrubberwa  s41
                                                                                                           -----------------------------------------[P407]                |
                                                                                                                                                                          v
->[otherfacil]->s79                                                                                                                                   [E401*]<-[MX]<-----[P406]
""")

# %% Plots

def test_plot():
    """
    Flowsheets are plotted with matplotlib: units (in brackets) and feeds and
    products are drawn as text, and lines from unit to unit (lines go straight
    through crossings and end at junctions, arrowheads, units, and labels).
    Where lines cross, the horizontal line hops over the vertical one.
    Underscores in labels are drawn as spaces. Recycle streams (going back
    to upstream units) are drawn in red, and the brackets of units can have
    another color (the same colors are used for text in terminals).
    """
    def shapes(text):
        units, labels, lines, junctions = ascii_flowsheet.ascii_shapes(text)
        r = lambda x: round(x, 2)
        return ([(label, *map(r, box)) for label, *box in units],
                [(label, r(x), r(y)) for label, x, y in labels],
                [([(r(x), r(y)) for x, y in points], arrowhead) for points, arrowhead, _ in lines],
                [(r(x), r(y)) for x, y in junctions])
    recycle = (
        "       -------\n"
        "       |     |\n"
        "       v     |\n"
        "feed->[M1]->[S1]->product"
    )
    assert shapes(recycle) == (
        [('M1', 6.15, 9.85, 2.8, 4.2), ('S1', 12.15, 15.85, 2.8, 4.2)],
        [('feed', 2.0, 3.5), ('product', 21.5, 3.5)],
        [([(13.5, 2.8), (13.5, 0.5), (7.5, 0.5), (7.5, 2.8)], True),
         ([(4.15, 3.5), (6.15, 3.5)], True),
         ([(9.85, 3.5), (12.15, 3.5)], True),
         ([(15.85, 3.5), (17.85, 3.5)], True)],
        [],
    )
    manifold = (
        "feed->[M1]+->product1\n"
        "          |\n"
        "          +->product2"
    )
    assert shapes(manifold) == (
        [('M1', 6.15, 9.85, -0.2, 1.2)],
        [('feed', 2.0, 0.5), ('product1', 17.0, 0.5), ('product2', 17.0, 2.5)],
        [([(4.15, 0.5), (6.15, 0.5)], True),
         ([(10.5, 0.5), (12.85, 0.5)], True),
         ([(10.5, 0.5), (10.5, 2.5), (12.85, 2.5)], True),
         ([(10.5, 0.5), (9.85, 0.5)], False)],
        [(10.5, 0.5)],
    )
    crossing = (
        "    [A1]\n"
        "     |\n"
        "  ---|->[B1]\n"
        "     |\n"
        "     v\n"
        "    [C1]"
    )
    assert shapes(crossing) == (
        [('A1', 4.15, 7.85, -0.2, 1.2), ('B1', 8.15, 11.85, 1.8, 3.2),
         ('C1', 4.15, 7.85, 4.8, 6.2)],
        [],
        [([(5.5, 1.2), (5.5, 4.8)], True), ([(2.5, 2.5), (8.15, 2.5)], True)],
        [],
    )
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    fig = ascii_flowsheet.ascii_plot(recycle, title='recycle')
    ax = fig.axes[0]
    assert not ax.axison
    assert ax.get_title() == 'recycle'
    assert len([i for i in ax.patches if isinstance(i, Polygon)]) == 4 # Arrowheads
    assert len(ax.patches) == 6 # Arrowheads and boxes of units (in place of brackets)
    assert ''.join([i.get_text() for i in ax.texts]) == 'M1S1feedproduct' # One character each
    if not PLOT: plt.close(fig)
    fig = ascii_flowsheet.ascii_plot(crossing, title='crossing')
    segments = fig.axes[0].collections[0].get_segments()
    assert [len(i) for i in segments] == [2, 11] # The horizontal line hops (9 points)
    if not PLOT: plt.close(fig)
    fig = ascii_flowsheet.ascii_plot("cooling_water->[M1]")
    assert ''.join([i.get_text() for i in fig.axes[0].texts]) == 'M1coolingwater' # No underscores
    plt.close(fig)
    # Recycle streams and colors
    import re
    from matplotlib.colors import to_hex
    nodes = ['M1', 'S1']
    edges = [(None, 0, 'feed', 0, 'M1'), ('M1', 0, '', 0, 'S1'),
             ('S1', 0, 'product', None, None), ('S1', 1, 'recycle', 1, 'M1')]
    text, recycles = ascii_flowsheet.ascii_flowsheet([(i, i) for i in nodes], edges, recycles=['recycle'])
    assert text == recycle
    assert sorted(recycles) == sorted([(x, 0) for x in range(7, 14)] + [(7, 1), (7, 2), (13, 1), (13, 2)])
    lines = ascii_flowsheet.ascii_shapes(text, recycles)[2]
    assert [is_recycle for *_, is_recycle in lines] == [True, False, False, False]
    colors = dict(color='gray', stream_color='blue', unit_label_color='green')
    fig = ascii_flowsheet.ascii_plot(text, recycles=recycles, unit_periphery_color='orange', **colors)
    ax = fig.axes[0]
    assert [to_hex(i) for i in ax.collections[0].get_colors()] == ['#f1777f'] + 3 * [to_hex('blue')]
    from matplotlib.patches import Rectangle
    boxes = [i for i in ax.patches if isinstance(i, Rectangle)]
    assert [to_hex(i.get_edgecolor()) for i in boxes] == 2 * [to_hex('orange')]
    assert [to_hex(i.get_color()) for i in ax.texts[:2]] == 2 * [to_hex('green')] # M1
    assert to_hex(ax.texts[-1].get_color()) == to_hex('gray') # product
    plt.close(fig)
    colored = ascii_flowsheet.ascii_color(text, recycles, bracket_color='orange', **colors)
    assert re.sub(r'\x1b\[[0-9;]*m', '', colored) == text
    assert colored.split('\n')[0] == '       \x1b[38;2;241;119;127m-------\x1b[0m' # Recycle
    # Color inside units and transparent edges (brackets in text are shown as spaces)
    fig = ascii_flowsheet.ascii_plot(text, unit_color='yellow', unit_periphery_color='none')
    ax = fig.axes[0]
    boxes = [i for i in ax.patches if isinstance(i, Rectangle)]
    assert [to_hex(i.get_facecolor()) for i in boxes] == 2 * [to_hex('yellow')]
    assert [i.get_edgecolor()[3] for i in boxes] == [0, 0]
    plt.close(fig)
    colored = ascii_flowsheet.ascii_color(text, unit_color='yellow', bracket_color='none')
    assert re.sub(r'\x1b\[[0-9;]*m', '', colored) == text.replace('[', ' ').replace(']', ' ')
    assert '\x1b[48;2;255;255;0mM1' in colored # Yellow background
    # Title (and a blank row) above the flowsheet; the background of
    # everything else is left to the terminal (rows are not padded)
    colored = ascii_flowsheet.ascii_color(text, unit_color='yellow', background='black', title='Recycle')
    plain = re.sub(r'\x1b\[[0-9;]*m', '', colored).split('\n')
    assert plain == ['Recycle', '', *text.split('\n')]
    assert '\x1b[48;2;0;0;0m' not in colored and '\x1b[48;2;255;255;0m' in colored

if __name__ == '__main__':
    import matplotlib.pyplot as plt
    plt.rcParams['figure.max_open_warning'] = 0 # One figure for each test
    PLOT = False
    test_single_unit()
    test_stream_labels()
    test_unit_labels()
    test_units_in_series()
    test_multiple_feeds()
    test_two_feeds()
    test_multiple_products()
    test_too_many_feeds()
    test_too_many_products()
    test_unconnected_sections()
    test_feed_to_downstream_unit()
    test_split_to_two_units()
    test_merge_from_two_units()
    test_parallel_streams()
    test_manifolds_in_same_column()
    test_manifold_beside_label()
    test_bypass_over_manifold()
    test_products_on_separate_rows()
    test_feeds_on_separate_rows()
    test_simple_recycle()
    test_recycle_through_unit()
    test_recycle_through_many_units()
    test_overlapping_recycles()
    test_section_in_empty_space()
    test_manifold_into_unit_above()
    test_manifold_into_unit_below()
    test_recycle_to_same_unit()
    test_recycle_through_unit_with_side_feed()
    test_two_recycle_loops()
    test_long_recycle_loop_with_inner_recycle()
    test_connectors_before_extensions()
    test_sugarcane_biorefinery()
    test_corn_biorefinery()
    test_plot()
    plt.show()
