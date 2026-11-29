# -*- coding: utf-8 -*-
"""
Tests for biosteam.utils.network, which must work without biosteam or
thermosteam (units and streams are duck-typed).
"""
import os
import sys
import subprocess
import importlib.util

network_path = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    'biosteam', 'utils', 'network.py'
)

def load_network_module():
    spec = importlib.util.spec_from_file_location('standalone_network', network_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

class Node:
    _universal = False
    _interaction = False

    def __init__(self, ID):
        self.ID = ID
        self.ins = []
        self.outs = []

    @property
    def _outs(self): return self.outs

    def __repr__(self): return self.ID

class Edge:

    def __init__(self, source, sink):
        self.source = self._source = source
        self.sink = self._sink = sink
        if source: source.outs.append(self)
        if sink: sink.ins.append(self)

    def __repr__(self): return f'{self.source}-{self.sink}'

def test_standalone_import():
    code = (
        "import importlib.util, sys\n"
        f"spec = importlib.util.spec_from_file_location('n', {network_path!r})\n"
        "m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)\n"
        "assert 'biosteam' not in sys.modules, 'biosteam was imported'\n"
        "assert 'thermosteam' not in sys.modules, 'thermosteam was imported'\n"
    )
    subprocess.run([sys.executable, '-I', '-c', code], check=True)

def test_paths_with_recycle():
    network = load_network_module()
    # feed -> M1 -> S1 -> product
    #          ^     |
    #          +-----+ recycle
    M1, S1 = Node('M1'), Node('S1')
    feed = Edge(None, M1)
    Edge(M1, S1)
    product = Edge(S1, None)
    recycle = Edge(S1, M1)
    ends = set()
    linear_paths, cyclic_paths = network.find_linear_and_cyclic_paths_with_recycle(
        feed, ends, {M1, S1}
    )
    assert cyclic_paths == [([M1, S1], recycle)]
    assert linear_paths == [[M1, S1]]
    assert recycle in ends
    assert product not in ends

def test_simplified_linear_paths():
    network = load_network_module()
    A, B, C, D = [Node(i) for i in 'ABCD']
    paths = network.simplified_linear_paths([[A, B, C], [A, B, D, C]])
    assert paths == [[A, B, D, C]]

def test_sort_feeds_big_to_small():
    network = load_network_module()

    class Feed:
        def __init__(self, F_mass): self.F_mass = F_mass
        def __bool__(self): return bool(self.F_mass)

    small, big, empty, prioritized = Feed(1), Feed(10), Feed(0), Feed(5)
    feeds = [empty, small, big, prioritized]
    network.sort_feeds_big_to_small(feeds, {prioritized: -1})
    assert feeds == [prioritized, big, small, empty]
    feeds = [small, big]
    network.sort_feeds_big_to_small(feeds)
    assert feeds == [big, small]

if __name__ == '__main__':
    test_standalone_import()
    test_paths_with_recycle()
    test_simplified_linear_paths()
    test_sort_feeds_big_to_small()
