# -*- coding: utf-8 -*-
"""
Created on Sat Dec  5 13:25:23 2020

@author: yrc2
"""
import pytest
import biosteam as bst
import os

folder = os.path.dirname(__file__)
folder = os.path.join(folder, 'Diagram Sources')
DISPLAY = False
COMPARE_CONSISTENCY = False

def save_diagrams():
    import biorefineries.sugarcane as sc
    f = sc.C201.diagram(display=DISPLAY)
    file = os.path.join(folder, 'Clarifier.txt')
    expected_source = open(file, 'w')
    expected_source.write(f.source)
    for kind in ('thorough', 'cluster', 'surface', 'minimal'):
        f = sc.sugarcane_sys.diagram(kind, display=DISPLAY)
        file = os.path.join(folder, f'sugarcane {kind}.txt')
        expected_source = open(file, 'w')
        expected_source.write(f.source)
        expected_source.close()

# TODO: Find out what makes diagrams inconsistent in graphviz.
# For now, just make sure they run.
def test_unit_diagram():
    import biorefineries.sugarcane as sc
    sc.load() # Reload system to make sure all is consistent
    f = sc.C201.diagram(display=DISPLAY)
    if COMPARE_CONSISTENCY:
        file = os.path.join(folder, 'Clarifier.txt')
        with open(file) as f_expected:
            expected_source = f_expected.read()
            assert set(f.source.split()) == set(expected_source.split())
    bst.process_tools.default()

def test_system_thorough_diagram():
    import biorefineries.sugarcane as sc
    f = sc.sugarcane_sys.diagram('thorough', display=DISPLAY)
    file = os.path.join(folder, 'sugarcane thorough.txt')
    if COMPARE_CONSISTENCY:
        with open(file) as f_expected:
            expected_source = f_expected.read()
            assert set(f.source.split()) == set(expected_source.split())
    bst.process_tools.default()

def test_system_cluster_diagram():
    import biorefineries.sugarcane as sc
    f = sc.sugarcane_sys.diagram('cluster', display=DISPLAY)
    file = os.path.join(folder, 'sugarcane cluster.txt')
    if COMPARE_CONSISTENCY:
        with open(file) as f_expected:
            expected_source = f_expected.read()
            assert set(f.source.split()) == set(expected_source.split())
    bst.process_tools.default()

# TODO: Test does not work CI due to FileNotFoundError, but does work locally
# def test_saving():
#     import biorefineries.sugarcane as sc
#     with pytest.raises(TypeError):
#         sc.sugarcane_sys.diagram(file=1.11)
#     sc.sugarcane_sys.diagram(file=os.path.join(folder, 'sugarcane'))
#     os.remove(os.path.join(folder, 'sugarcane.svg'))

# TODO: Find out why this test is not working
# def test_system_surface_diagram():
#     import biorefineries.sugarcane as sc
#     f = sc.sugarcane_sys.diagram('surface', display=DISPLAY)
#     file = os.path.join(folder, 'sugarcane surface.txt')
#     with open(file) as f_expected:
#         expected_source = f_expected.read()
#         assert set(f.source.split()) == set(expected_source.split())
#     bst.process_tools.default()

# def test_system_minimal_diagram():
#     import biorefineries.sugarcane as sc
#     f = sc.sugarcane_sys.diagram('minimal', display=DISPLAY)
#     file = os.path.join(folder, 'sugarcane minimal.txt')
#     with open(file) as f_expected:
#         expected_source = f_expected.read()
#         assert set(f.source.split()) == set(expected_source.split())
#     bst.process_tools.default()

def test_ascii_flowsheet_interface():
    # The layout of ASCII flowsheets is tested in test_ascii_flowsheet.py;
    # here we test the interface with biosteam objects.
    import io
    import tempfile
    from contextlib import redirect_stdout
    bst.settings.set_thermo(['Water'], cache=True)
    with bst.Flowsheet('ascii_flowsheet_interface'):
        recycle = bst.Stream('recycle')
        M1 = bst.Mixer('M1', [bst.Stream('feed', Water=1), recycle])
        S1 = bst.Splitter('S1', M1-0, ['product', recycle], split=0.5)
        sys = bst.System.from_units('sys', [M1, S1])
        expected = (
            "       -------\n"
            "       |     |\n"
            "       v     |\n"
            "feed->[M1]->[S1]->product"
        )
        assert sys.diagram(format='ascii', display=False) == expected
        for kind in ('cluster', 'surface', 'stage'):
            assert sys.diagram(kind, format='ascii', display=False) == expected
        assert sys.diagram('minimal', format='ascii', display=False) == (
            "feed->[sys]->product"
        )
        # Diagram of a unit (streams to other units are feeds and products)
        assert M1.diagram(format='ascii', display=False) == (
            "feed->[M1]->s1\n"
            "       ^\n"
            "       |\n"
            " recycle"
        )
        # Text ('ascii' or 'ascii-txt') is returned without colors by default
        # (also when given as the kind) and with the same colors as plots if
        # `ascii_color` is True
        import re
        for format in ('ascii', 'ascii-txt'):
            text = sys.diagram(format=format)
            assert text == expected
            assert repr(text) == expected # Shown as the flowsheet in consoles
            assert sys.diagram(format) == expected
            assert sys.diagram(format=format, display=False) == expected
            output = io.StringIO()
            with redirect_stdout(output): sys.diagram(format=format)
            assert output.getvalue() == '' # Nothing is printed
            colored = sys.diagram(format, ascii_color=True)
            # Brackets are shown as spaces with no periphery color (in dark mode)
            plain = re.sub(r'\x1b\[[0-9;]*m', '', colored)
            plain = '\n'.join([i.rstrip() for i in plain.split('\n')]) # Rows are padded with background
            assert plain == expected.replace('[', ' ').replace(']', ' ')
            assert '\x1b[48;2;0;0;0m' not in colored # The background is left to the terminal
            assert '\x1b[38;2;241;119;127m-------' in colored # The recycle is red
        assert '\x1b[' in M1.diagram(format='ascii', ascii_color=True)
        with tempfile.TemporaryDirectory() as folder:
            file = os.path.join(folder, 'flowsheet.txt')
            sys.diagram(format='ascii', file=file)
            with open(file, encoding='utf-8') as f: assert f.read() == expected + '\n'
            file = os.path.join(folder, 'flowsheet') # The extension is added
            sys.diagram(format='ascii-txt', file=file)
            with open(file + '.txt', encoding='utf-8') as f: assert f.read() == expected + '\n'
        # Preferences
        with bst.preferences.temporary():
            bst.preferences.graphviz_format = 'ascii'
            assert sys.diagram(display=False) == expected
        # Plot ('ascii-plt'), shown or saved (as png, or as png or svg with
        # 'ascii-png' or 'ascii-svg')
        import matplotlib
        import matplotlib.pyplot as plt
        from matplotlib.colors import to_hex
        from unittest.mock import patch
        fig = sys.diagram(format='ascii-plt', display=False)
        ax = fig.axes[0]
        assert ''.join([i.get_text() for i in ax.texts]) == 'M1S1feedproduct' # Units are boxes
        plt.close(fig)
        with patch.object(plt, 'show') as show:
            sys.diagram(format='ascii-plt')
            assert show.call_count == 1
        plt.close('all')
        with tempfile.TemporaryDirectory() as folder:
            for format, extension in (('ascii-plt', 'png'), ('ascii-png', 'png'), ('ascii-svg', 'svg')):
                file = os.path.join(folder, format)
                sys.diagram(format=format, file=file)
                assert os.path.getsize(file + '.' + extension) > 0
        # Same colors as in graphviz diagrams (from preferences) in dark and
        # light mode: recycle streams are red, the background of units is the
        # unit color (the average of gradients, like in light mode), and
        # boxes of units have the color of the periphery of units (no edges
        # if it is 'none', like in dark mode)
        from matplotlib.colors import to_rgba
        from matplotlib.patches import Rectangle
        with bst.preferences.temporary():
            for mode in ('dark_mode', 'light_mode'):
                getattr(bst.preferences, mode)()
                preferences = bst.preferences
                fig = sys.diagram(format='ascii-plt', display=False)
                ax = fig.axes[0]
                assert to_hex(fig.get_facecolor()) == to_hex(preferences.background_color)
                fills = [to_rgba(i) for i in preferences.unit_color.split(':')]
                fill = to_hex(tuple([sum(i) / len(fills) for i in zip(*fills)]))
                boxes = [i for i in ax.patches if isinstance(i, Rectangle)]
                assert [to_hex(i.get_facecolor()) for i in boxes] == 2 * [fill]
                periphery = to_rgba(preferences.unit_periphery_color)
                assert [to_rgba(i.get_edgecolor()) for i in boxes] == 2 * [periphery]
                labels = [i for i in ax.texts if i.get_text() in 'MS1'] # [M1] and [S1]
                assert set([to_hex(i.get_color()) for i in labels]) == {to_hex(preferences.unit_label_color)}
                assert to_hex(ax.texts[-1].get_color()) == to_hex(preferences.label_color) # product
                colors = [to_hex(i) for i in ax.collections[0].get_colors()]
                assert colors == ['#f1777f'] + 3 * [to_hex(preferences.stream_color)]
                plt.close(fig)
                with tempfile.TemporaryDirectory() as folder: # Saved with the same background
                    file = os.path.join(folder, 'flowsheet.png')
                    sys.diagram(format='ascii-png', file=file)
                    corner = plt.imread(file)[0, 0, :3]
                    assert to_hex(corner) == to_hex(preferences.background_color)
        with pytest.raises(ValueError):
            sys.diagram(format='ascii-jpg')
        # ASCII flowsheets are plotted when graphviz fails
        import biosteam.digraph.digraph as digraph
        def fail(*args, **kwargs): raise RuntimeError('graphviz failed')
        with bst.preferences.temporary():
            bst.preferences.raise_exception = False
            with patch.object(digraph, 'display_digraph', fail), patch.object(plt, 'show') as show:
                with pytest.warns(RuntimeWarning, match='ASCII flowsheet plot instead'):
                    sys.diagram(format='png')
                assert show.call_count == 1
            plt.close('all')
            with patch.object(digraph, 'save_digraph', fail), tempfile.TemporaryDirectory() as folder:
                file = os.path.join(folder, 'flowsheet')
                with pytest.warns(RuntimeWarning, match='ASCII flowsheet plot instead'):
                    sys.diagram(format='svg', file=file)
                assert os.path.getsize(file + '.svg') > 0
    # Maximum lengths of unit and stream labels (full names of feeds and
    # products are restored where they fit; underscores are shown as spaces)
    with bst.Flowsheet('ascii_label_lengths'):
        S1 = bst.Splitter('Splitter1', bst.Stream('sugarcane_juice', Water=1),
                          ['', 'cooling_water_in'], split=0.5)
        S2 = bst.Splitter('Splitter2', S1-0, ['product', 'cooling_water_out'], split=0.5)
        sys = bst.System.from_units('sys', [S1, S2])
        assert sys.diagram(format='ascii', display=False) == (
            "sugarcane juice->[Splitter1]->[Splitter2]->product\n"
            "                  |            |\n"
            "                  v            v\n"
            "                  coolingw1    cooling water out"
        )
        # Label lengths can be set when drawing units directly (underscores
        # are only shown as spaces by `System.diagram`)
        from biosteam.digraph.ascii import ascii_from_units
        assert ascii_from_units([S1, S2], unit_label_length=3, stream_label_length=3) == (
            "sugarcane_juice->[Spl1]->[Spl2]->product\n"
            "                  |       |\n"
            "                  v       v\n"
            "                  coo1    cooling_water_out"
        )
        fig = sys.diagram(format='ascii-plt', display=False)
        assert '_' not in ''.join([i.get_text() for i in fig.axes[0].texts])
        plt.close(fig)

if __name__ == '__main__':
    # save_diagrams()
    test_unit_diagram()
    # test_system_surface_diagram()
    test_system_thorough_diagram()
    test_system_cluster_diagram()
    # test_system_minimal_diagram()
    # test_saving()
    test_ascii_flowsheet_interface()