# -*- coding: utf-8 -*-
# BioSTEAM: The Biorefinery Simulation and Techno-Economic Analysis Modules
# Copyright (C) 2020-2023, Yoel Cortes-Pena <yoelcortes@gmail.com>
#
# This module is under the UIUC open-source license. See
# github.com/BioSTEAMDevelopmentGroup/biosteam/blob/master/LICENSE.txt
# for license details.
"""
Plain-text (ASCII) flowsheet diagrams.

Units are drawn inline as ``[label]`` and streams as orthogonal lines with
arrowheads, for example::

           -------
           |     |
           v     |
    feed->[M1]->[S1]->[P1]->product
           ^           |
           |           v
       water           waste

Labels are the first letters of IDs (up to 10 for units and 8 for streams by
default) followed by any digits in the ID; repeated labels are numbered.
Full names of feeds and products are restored where they fit. Lines are drawn
with ``-`` and ``|`` (where lines cross, the vertical line is drawn on top)
and ``+`` is only used for junctions, where streams from the same source
split or streams to the same sink merge (e.g., several feeds or products of
a unit share a manifold). Only feeds and products are labeled; streams with
both a source and a sink are drawn without labels. ASCII flowsheets can also
be plotted with matplotlib, with lines drawn from unit to unit (see
`ascii_plot`).

The layout is inspired by graphviz's layered drawing:

1. The longest chain of units along the system path (the main line) is
   placed on one row, left to right.
2. Return paths of recycle loops (chains of units that lead back to an
   upstream unit) wrap around the main line, above or below it. Branches
   that feed into or leave the main line are placed on rows above or below.
3. Streams are routed orthogonally with an A* search that penalizes bends
   and crossings, and joins streams with the same source or sink.
4. Branches are added one at a time (the main line first): for each new
   branch, only its side of the main line, its spacing, the sides of its
   streams, and the positions of its units are chosen. The best layout has
   the smallest loss: errors (e.g., overlapping lines) plus fractions of an
   error for junctions, crossings, turns, and stretched lines; then the
   smallest height.

Unconnected sections of a flowsheet are drawn separately. The layout engine
does not depend on biosteam (see `ascii_flowsheet`).

"""
import heapq

__all__ = (
    'ascii_flowsheet',
    'ascii_from_units',
    'ascii_minimal',
    'ascii_surface',
    'ascii_plot',
    'ascii_shapes',
    'ascii_color',
)

# %% Layout engine (independent of biosteam objects)

RIGHT, DOWN, LEFT, UP = range(4)
DX = (1, 0, -1, 0)
DY = (0, 1, 0, -1)
BEND_COST = 4
CROSS_COST = 1 # Streams may cross (better than going around)
OVERLAP_COST = 500
PORT_BEND_COST = 25 # Bending right next to a port, junction, or arrow (an error)
ADJACENT_COST = 12 # Running right next to another line (an error)
JUNCTION_COST = 2 # Joining lines with the same source or sink
# Extra rows, extra columns, and extra rows between units off the main line
# (tried for the whole flowsheet once every branch is placed)
FINAL_SPACINGS = ((0, 0, 0), (1, 0, 0), (2, 0, 0), (0, 1, 0), (1, 1, 0))
# and the units next to them (they are as close as possible without them)
SPACINGS = tuple([(r, c, d) for r, c in ((0, 0), (1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (2, 1), (2, 2))
                  for d in sorted(set([0, r]))])

FREE, HORIZONTAL, VERTICAL, CROSSING, CORNER, BLOCKED = range(6)
MIXED = object() # Lines from different sources (or to different sinks)


class _Node:
    __slots__ = ('key', 'label', 'order', 'inlets', 'outlets', 'col', 'row',
                 'x', 'y', 'width', 'loop', 'in_side', 'out_side', 'interior', 'free')

    def __init__(self, key, label, order):
        self.key = key
        self.label = label
        self.order = order
        self.inlets = []
        self.outlets = []
        self.loop = False
        self.free = False
        self.in_side = 'L'
        self.out_side = 'R'

    def finalize(self):
        self.interior = max(len(self.label), 1)
        self.width = self.interior + 2

    def text(self):
        return '[' + self.label.center(self.interior) + ']'

    def internal_inlets(self):
        return [i for i in self.inlets if i.src is not None]

    def internal_outlets(self):
        return [i for i in self.outlets if i.dst is not None]


class _Edge:
    __slots__ = ('src', 'src_index', 'label', 'dst_index', 'dst',
                 'src_port', 'dst_port', 'back', 'name')

    def __init__(self, src, src_index, label, dst_index, dst):
        self.src = src
        self.src_index = src_index
        self.label = label
        self.dst_index = dst_index
        self.dst = dst
        self.src_port = None
        self.dst_port = None
        self.back = (src is not None and dst is not None and src.order >= dst.order)
        self.name = label


def _port_cell(node, port):
    side, i = port
    if side == 'L': return node.x - 1, node.y
    if side == 'R': return node.x + node.width, node.y
    if side == 'T': return node.x + i, node.y - 1
    return node.x + i, node.y + 1

_outward = {'L': LEFT, 'R': RIGHT, 'T': UP, 'B': DOWN}
_inward = {'L': RIGHT, 'R': LEFT, 'T': DOWN, 'B': UP}
_arrow = {'L': '>', 'R': '<', 'T': 'v', 'B': '^'}


class _Grid:
    __slots__ = ('width', 'height', 'chars', 'state', 'collisions',
                 'source', 'sink', 'orientation', 'no_junction', 'cells', 'vertical_only',
                 'tags')

    def __init__(self, width, height):
        self.width = width
        self.height = height
        self.collisions = 0
        self.chars = [[' '] * width for _ in range(height)]
        self.state = [[FREE] * width for _ in range(height)]
        self.source = [[None] * width for _ in range(height)] # Source of lines through cell
        self.sink = [[None] * width for _ in range(height)] # Sink of lines through cell
        self.orientation = [[None] * width for _ in range(height)] # HORIZONTAL, VERTICAL, or CORNER
        self.no_junction = set() # Cells right next to ports
        self.vertical_only = set() # Cells right above or below units (only '|' allowed)
        self.cells = {} # Line cells by source
        self.tags = set() # Cells of recycle lines (kept in place when the grid is compacted)

    def inside(self, x, y):
        return 0 <= x < self.width and 0 <= y < self.height

    def block_text(self, x, y, text):
        if not (0 <= y < self.height):
            self.collisions += len(text)
            return
        chars = self.chars[y]
        state = self.state[y]
        for i, c in enumerate(text):
            xi = x + i
            if 0 <= xi < self.width:
                if state[xi] != FREE and chars[xi] != c:
                    self.collisions += 1
                    if chars[xi] != ' ': continue # Never draw over other text
                chars[xi] = c
                state[xi] = BLOCKED
                if c == '|': self.orientation[y][xi] = VERTICAL # Bus of a manifold or stub
            else:
                self.collisions += 1

    def compact(self):
        """Remove columns that only lengthen horizontal lines or widen gaps."""
        chars = self.chars
        W = self.width
        H = self.height
        kept = []
        for x in range(W):
            if kept and x + 1 < W:
                left = kept[-1]
                removable = True
                for y in range(H):
                    row = chars[y]
                    c = row[x]
                    if c == ' ':
                        if row[left] != ' ' and row[x + 1] != ' ': removable = False; break
                    elif c == '-':
                        if row[left] != '-' and row[x + 1] != '-': removable = False; break
                    else:
                        removable = False; break
                if removable: continue
            kept.append(x)
        if len(kept) < W:
            self.chars = chars = [[row[x] for x in kept] for row in chars]
            self.width = W = len(kept)
            index = {x: i for i, x in enumerate(kept)}
            self.tags = set([(index[x], y) for x, y in self.tags if x in index])
        # Remove rows that only lengthen vertical lines or widen gaps
        kept = []
        for y in range(H):
            if kept and y + 1 < H:
                above = chars[kept[-1]]
                below = chars[y + 1]
                row = chars[y]
                removable = True
                for x in range(W):
                    c = row[x]
                    if c == ' ':
                        if above[x] != ' ' and below[x] != ' ': removable = False; break
                    elif c == '|':
                        if above[x] != '|' and below[x] != '|': removable = False; break
                    else:
                        removable = False; break
                if removable: continue
            kept.append(y)
        if len(kept) < H:
            self.chars = [chars[y] for y in kept]
            self.height = len(kept)
            index = {y: i for i, y in enumerate(kept)}
            self.tags = set([(x, index[y]) for x, y in self.tags if y in index])

    def render(self):
        self.compact()
        lines = [''.join(i).rstrip() for i in self.chars]
        top = 0
        while lines and not lines[0]:
            lines.pop(0)
            top += 1
        while lines and not lines[-1]: lines.pop()
        indent = min([len(i) - len(i.lstrip()) for i in lines if i], default=0)
        self.tags = set([(x - indent, y - top) for x, y in self.tags])
        return '\n'.join([i[indent:] for i in lines])


def _minimum_bends(x, y, d, gx, gy, gd):
    """Lower bound of the number of bends from (x, y) moving in direction d to
    (gx, gy) arriving in direction gd."""
    along = (gx - x) * DX[d] + (gy - y) * DY[d]
    if d == gd:
        across = (gy - y) if DX[d] else (gx - x)
        if along > 0: return 0 if across == 0 else 2
        return 4
    elif d == (gd + 2) % 4:
        return 2
    else:
        along_goal = (gx - x) * DX[gd] + (gy - y) * DY[gd]
        return 1 if along >= 0 and along_goal > 0 else 3


def _facing(e):
    """Return whether a stream leaves the top (or bottom) of a unit and enters the
    bottom (or top) of a unit right above (or below) it."""
    s = e.src_port[0]
    d = e.dst_port[0]
    if e.src.row > e.dst.row: return s == 'T' and d == 'B'
    if e.src.row < e.dst.row: return s == 'B' and d == 'T'
    return False


def _route(grid, starts, goal, goal_dir, goal_open, source, sink):
    """
    A* search for an orthogonal path to the goal port (arriving in the goal
    direction) or to a line going to the same sink (merging at a junction).
    The path may start at any of the given starts (x, y, direction, cost,
    junction, strict); a start with a junction branches off a line from the
    same source. Crossings, bends, and running next to other lines are
    penalized; overlapping other lines is heavily penalized (it is only done
    when there is no other way). Lines are never crossed by lines with the
    same source or sink to avoid confusing crossings with junctions.

    Return the path, the junction it starts from, and the junction it ends at
    (or None).

    """
    state = grid.state
    chars = grid.chars
    sources = grid.source
    sinks = grid.sink
    orientation = grid.orientation
    no_junction = grid.no_junction
    W = grid.width
    H = grid.height
    gx, gy = goal
    def h(x, y, d):
        if x == gx and y == gy: return 0
        return abs(x - gx) + abs(y - gy) + BEND_COST * _minimum_bends(x, y, d, gx, gy, goal_dir)
    best = {}
    parents = {}
    initial = {}
    heap = []
    for x, y, d, cost, junction, strict in starts:
        current = (x, y, d)
        if cost < best.get(current, float('inf')):
            best[current] = cost
            parents[current] = None
            initial[current] = (junction, strict)
            heapq.heappush(heap, (cost + h(x, y, d), cost, current))
    while heap:
        f, cost, current = heapq.heappop(heap)
        if best.get(current, None) != cost: continue
        if len(current) == 4: # Merged into a line going to the same sink
            _, mx, my, md = current
            current = parents[current]
            path = []
            while current is not None:
                path.append(current)
                current = parents[current]
            path.reverse()
            return path, initial[path[0]][0], (mx, my, md)
        x, y, d = current
        if x == gx and y == gy:
            if d == goal_dir:
                path = []
                while current is not None:
                    path.append(current)
                    current = parents[current]
                path.reverse()
                return path, initial[path[0]][0], None
            continue
        here = state[y][x]
        vertical_only = grid.vertical_only
        for nd in (d, (d + 1) % 4, (d - 1) % 4):
            step = 1
            if nd != d:
                if (x, y) in vertical_only: continue # No corners right above or below units
                if current in initial: # Leave ports and junctions straight
                    if initial[current][1]: continue
                    step += PORT_BEND_COST
                if here != FREE:
                    if here == BLOCKED: continue
                    step += OVERLAP_COST
                step += BEND_COST
            nx = x + DX[nd]
            ny = y + DY[nd]
            if not (0 <= nx < W and 0 <= ny < H): continue
            horizontal = nd in (LEFT, RIGHT)
            if horizontal and (nx, ny) in vertical_only: continue # Only '|' right above or below units
            if sink is not None and sinks[ny][nx] == sink:
                o = orientation[ny][nx]
                if ((nx, ny) not in no_junction and
                    (o == CORNER or (o == HORIZONTAL) != horizontal)):
                    new = (None, nx, ny, nd)
                    # Prefer joining close to the arrow
                    new_cost = cost + step + JUNCTION_COST + 2 * (abs(nx - gx) + abs(ny - gy))
                    if nd != d: new_cost += PORT_BEND_COST # Straight line before junctions
                    if new_cost < best.get(new, float('inf')):
                        best[new] = new_cost
                        parents[new] = current
                        heapq.heappush(heap, (new_cost, new_cost, new))
                continue
            if sources[ny][nx] == source: continue
            if nx == gx and ny == gy:
                if not goal_open or nd != goal_dir: continue
                if nd != d: continue # Straight line before arrows
            else:
                s = state[ny][nx]
                if s == BLOCKED:
                    continue
                elif s != FREE:
                    if (s == VERTICAL and horizontal) or (s == HORIZONTAL and not horizontal):
                        step += CROSS_COST
                    else:
                        step += OVERLAP_COST
            if horizontal:
                for yy in (ny - 1, ny + 1):
                    if 0 <= yy < H and (state[yy][nx] == CROSSING or orientation[yy][nx] in (HORIZONTAL, CORNER)):
                        step += ADJACENT_COST
            else:
                beside = False
                for xx in (nx - 1, nx + 1):
                    if not 0 <= xx < W: continue
                    if state[ny][xx] == CROSSING or orientation[ny][xx] in (VERTICAL, CORNER):
                        step += ADJACENT_COST
                    c = chars[ny][xx]
                    if c in '+^v<>': step += ADJACENT_COST # Only ' ' or '-' beside '|'
                    elif c not in ' -|': beside = True # Never right next to text
                if beside and not (nx == gx and ny == gy): continue
            new = (nx, ny, nd)
            new_cost = cost + step
            if new_cost < best.get(new, float('inf')):
                best[new] = new_cost
                parents[new] = current
                heapq.heappush(heap, (new_cost + h(nx, ny, nd), new_cost, new))
    return None, None, None


def _branches(grid, source):
    """Return starts that branch off lines from the given source."""
    starts = []
    state = grid.state
    orientation = grid.orientation
    no_junction = grid.no_junction
    W = grid.width
    H = grid.height
    for x, y in grid.cells.get(source, ()):
        if (x, y) in no_junction: continue
        o = orientation[y][x]
        for d in range(4):
            if o == HORIZONTAL and d in (LEFT, RIGHT): continue
            if o == VERTICAL and d in (UP, DOWN): continue
            nx = x + DX[d]
            ny = y + DY[d]
            if d in (LEFT, RIGHT) and (nx, ny) in grid.vertical_only: continue
            if 0 <= nx < W and 0 <= ny < H and state[ny][nx] == FREE:
                starts.append((nx, ny, d, JUNCTION_COST, (x, y), False))
    return starts


def _draw_path(grid, path, arrow, start_junction, end_junction, source, sink):
    """
    Draw path and return the number of crossings, overlaps, bends, jogs
    (consecutive bends or bends right next to ports, junctions, and arrows),
    and cells right next to parallel lines with a different source and sink
    (lines must have a blank row or column between them).
    """
    chars = grid.chars
    state = grid.state
    sources = grid.source
    sinks = grid.sink
    orientation = grid.orientation
    W = grid.width
    H = grid.height
    cells = grid.cells.setdefault(source, [])
    crossings = overlaps = bends = jogs = adjacent = 0
    own = set([(x, y) for x, y, _ in path])
    def next_to_line(x, y, horizontal):
        if horizontal:
            neighbors = ((x, y - 1), (x, y + 1))
            kinds = (HORIZONTAL, CORNER, CROSSING)
        else:
            neighbors = ((x - 1, y), (x + 1, y))
            kinds = (VERTICAL, CORNER, CROSSING)
        for nx, ny in neighbors:
            if (0 <= nx < W and 0 <= ny < H and (nx, ny) not in own
                and (state[ny][nx] == CROSSING or orientation[ny][nx] in kinds)
                and sources[ny][nx] != source and sinks[ny][nx] != sink):
                return True
        return False
    def claim(x, y):
        sources[y][x] = source if sources[y][x] in (None, source) else MIXED
        sinks[y][x] = sink if sinks[y][x] in (None, sink) else MIXED
        cells.append((x, y))
    if start_junction:
        x, y = start_junction
        chars[y][x] = '+'
        orientation[y][x] = CORNER
        if state[y][x] != BLOCKED: state[y][x] = CORNER
        sinks[y][x] = MIXED # Lines go to different sinks
    if end_junction:
        x, y, d = end_junction
        chars[y][x] = '+'
        orientation[y][x] = CORNER
        if state[y][x] != BLOCKED: state[y][x] = CORNER
        sources[y][x] = MIXED # Lines come from different sources
        path = path + [end_junction]
    n = len(path)
    for i, (x, y, d) in enumerate(path):
        if end_junction and i == n - 1: break
        s = state[y][x]
        if i == n - 1:
            chars[y][x] = arrow
            state[y][x] = BLOCKED
            continue
        nd = path[i + 1][2]
        if nd != d:
            if s != FREE: overlaps += 1
            if i == 0 or i == n - 2 or path[i - 1][2] != d: jogs += 1
            bends += 1
            chars[y][x] = '-' # '+' is reserved for junctions
            state[y][x] = orientation[y][x] = CORNER
        elif d in (LEFT, RIGHT):
            if s == VERTICAL:
                crossings += 1
                state[y][x] = CROSSING
            else:
                if s != FREE: overlaps += 1
                chars[y][x] = '-'
                state[y][x] = orientation[y][x] = HORIZONTAL
        else:
            if s == HORIZONTAL:
                crossings += 1
                state[y][x] = CROSSING
            else:
                if s != FREE: overlaps += 1
                state[y][x] = orientation[y][x] = VERTICAL
            chars[y][x] = '|'
        if state[y][x] != CROSSING:
            if next_to_line(x, y, d in (LEFT, RIGHT)): adjacent += 1
            claim(x, y)
    return crossings, overlaps, bends, jogs, adjacent


class _Layout:

    def __init__(self, nodes, edges):
        self.nodes = nodes
        self.edges = edges
        self.internal = [e for e in edges if e.src is not None and e.dst is not None]
        self.find_loops()
        self.assign_columns()
        self.find_main_line()
        self.find_groups()

    def find_main_line(self):
        if not self.internal:
            self.main = []
            return
        nodes = [n for n in self.nodes if n not in self.loop_nodes]
        best = {}
        parent = {}
        for n in nodes:
            best[n] = 1
            parent[n] = None
            for e in n.internal_inlets():
                if not e.back and e.src in best and best[e.src] + 1 > best[n]:
                    best[n] = best[e.src] + 1
                    parent[n] = e.src
        end = max(nodes, key=lambda n: (best[n], -n.order))
        main = []
        while end is not None:
            main.append(end)
            end = parent[end]
        self.main = main[::-1]

    def find_loops(self):
        """Find return paths of recycle loops (chains of units with one
        internal inlet and one internal outlet that end in a recycle)."""
        used = set()
        loops = []
        for e in sorted(self.internal, key=lambda e: e.src.order):
            if not e.back: continue
            target = e.dst
            chain = []
            current = e.src
            while True:
                if current in used or current is target: break
                ins = current.internal_inlets()
                outs = current.internal_outlets()
                if len(ins) != 1 or len(outs) != 1: break
                if len(outs) != len(current.outlets): break # Products stay on the main line
                if outs[0] is not e and outs[0].dst is not (chain[0] if chain else None): break
                chain.insert(0, current)
                previous = ins[0].src
                if previous in chain or ins[0].back: break
                current = previous
            if not chain: continue
            origin = chain[0].internal_inlets()[0].src
            if origin in chain or origin is target: continue
            loops.append((origin, chain, target))
            used.update(chain)
        self.loops = loops

    def assign_columns(self):
        nodes = self.nodes
        loop_nodes = set()
        for _, chain, _ in self.loops: loop_nodes.update(chain)
        for _ in range(2):
            others = [n for n in nodes if n not in loop_nodes]
            for n in others:
                n.col = max([e.src.col + 1 for e in n.internal_inlets()
                             if not e.back and e.src not in loop_nodes], default=0)
            for n in reversed(others): # Pull nodes toward their successors
                cols = [e.dst.col for e in n.internal_outlets()
                        if not e.back and e.dst not in loop_nodes]
                if cols:
                    col = min(cols) - 1
                    if col > n.col: n.col = col
            # Loop return paths wrap around the main line from the origin
            # back to the target (placed in `place_rows`)
            loops = []
            for origin, chain, target in self.loops:
                if origin.col > target.col:
                    for n in chain: n.loop = True
                    loops.append((origin, chain, target))
                else:
                    for n in chain:
                        n.loop = False
                        loop_nodes.discard(n)
            if len(loops) == len(self.loops): break
            self.loops = loops
        self.loop_nodes = loop_nodes

    def find_groups(self):
        """Groups of units placed together above or below the main line."""
        main = set(self.main)
        groups = [list(chain) for _, chain, _ in self.loops]
        rest = [n for n in self.nodes if n not in main and n not in self.loop_nodes]
        free = [n for n in rest if not (n.internal_inlets() or n.internal_outlets())]
        for n in free: n.free = True
        self.free_nodes = free
        rest = [n for n in rest if not n.free]
        rest_set = set(rest)
        seen = set()
        for n in rest:
            if n in seen: continue
            group = []
            stack = [n]
            seen.add(n)
            while stack:
                m = stack.pop()
                group.append(m)
                for e in m.internal_inlets() + m.internal_outlets():
                    other = e.src if e.dst is m else e.dst
                    if other in rest_set and other not in seen:
                        seen.add(other)
                        stack.append(other)
            group.sort(key=lambda n: n.order)
            groups.append(group)
        self.groups = groups
        self.n_loops = len(self.loops)

    def place_rows(self, signs):
        occupied = {}
        for n in self.nodes: n.row = None
        for n in self.main:
            n.row = 0
            occupied[n.col, 0] = n
        def free(col, row, width=0):
            return all([(c, row) not in occupied for c in range(col - width, col + width + 1)])
        n_loops = self.n_loops
        active = set(self.nodes)
        for index, (group, sign) in enumerate(zip(self.groups, signs)):
            if not group or index < n_loops or group[0] not in active: continue
            connected = [n for n in group if n.internal_inlets() or n.internal_outlets()]
            unconnected = [n for n in group if n not in connected]
            placed = set()
            pending = list(connected)
            for direction in (1, -1):
                remaining = []
                for n in (pending if direction == 1 else reversed(pending)):
                    if direction == 1:
                        rows = [e.src.row for e in n.internal_inlets() if e.src.row is not None]
                    else:
                        rows = [e.dst.row for e in n.internal_outlets() if e.dst.row is not None]
                    if not rows and direction == 1:
                        remaining.append(n)
                        continue
                    row = rows[0] if rows else 0
                    if row == 0 or (row > 0) != (sign > 0):
                        row = 0 if free(n.col, 0) else sign
                    while not free(n.col, row): row += sign
                    n.row = row
                    occupied[n.col, row] = n
                    placed.add(n)
                pending = remaining
            if unconnected:
                rows = [r for (_, r) in occupied]
                row = (max(rows) if sign > 0 else min(rows)) + sign
                for col, n in enumerate(unconnected):
                    n.col = col
                    n.row = row
                    occupied[col, row] = n
        for loop, sign in zip(self.loops, signs):
            if loop[1][0] not in active: continue
            self.place_loop(*loop, sign, occupied, free)
        if self.free_nodes: # Units without connections to other units
            row = max([r for (_, r) in occupied]) + 1 if occupied else 0
            for n in self.free_nodes: n.row = row

    def place_loop(self, origin, chain, target, sign, occupied, free):
        """
        Place the return path of a recycle loop on a U-shaped sequence of
        cells: away from the main line at the origin's column, back along
        a row toward the target's column, and into the target. Units are
        placed as close to the origin (the source of the loop) as possible.
        """
        X = origin.col
        Y = target.col
        m = len(chain)
        h = max(1, -(-(m - (X - Y - 1)) // 2))
        if sign < 0:
            r0 = min(origin.row, target.row)
        else:
            r0 = max(origin.row, target.row)
        rows = [r for (_, r) in occupied]
        limit = max(rows) - min(rows) + h + 3
        cells = None
        # Find the closest free cells, preferably with a clear line from the
        # origin and to the target (rows beyond the drawing are always free)
        for clear_approach in (True, False):
            base = r0 + sign
            for _ in range(limit):
                top = base + sign * (h - 1)
                candidate = (
                    [(X, base + sign * k) for k in range(h)]
                    + [(c, top) for c in range(X - 1, Y, -1)]
                    + [(Y, base + sign * k) for k in reversed(range(h))]
                )
                approach = [(X, r) for r in range(origin.row + sign, base, sign)]
                approach += [(Y, r) for r in range(target.row + sign, base, sign)]
                if (all([free(c, r) for c, r in candidate])
                    and (not clear_approach or all([free(c, r) for c, r in approach]))):
                    cells = candidate
                    break
                base += sign
            if cells: break
        cells = cells[:m] # Units are placed as close to the source as possible
        for n, (c, r) in zip(chain, cells):
            n.col = c
            n.row = r
            occupied[c, r] = n
        def facing(n, other):
            dx = other.col - n.col
            dy = other.row - n.row
            if dx == 0: return 'B' if dy > 0 else 'T'
            return 'R' if dx > 0 else 'L'
        neighbors = [origin, *chain, target]
        for i, n in enumerate(chain, 1):
            n.in_side = facing(n, neighbors[i - 1])
            n.out_side = facing(n, neighbors[i + 1])

    def assign_ports(self):
        overrides = getattr(self, 'sides', {}) # Sides chosen by the optimizer by (stream, attribute)
        for n in self.nodes:
            vertical = 'T' if n.row < 0 else 'B'
            remaining = []
            if n.loop: # Sides follow the loop's return path
                for edges, side, attr in ((n.inlets, n.in_side, 'dst_port'),
                                          (n.outlets, n.out_side, 'src_port')):
                    for e in edges:
                        internal = e.src is not None and e.dst is not None
                        if internal and side in ('L', 'R'):
                            setattr(e, attr, (side, 0))
                        else:
                            remaining.append((e, attr))
            else:
                vertical_inlet = self.vertical_inlet(n)
                def in_score(e):
                    if e.src is None: return 1
                    if e.back or e.src.loop or e is vertical_inlet: return None
                    if e is self.vertical_outlet(e.src) or self.leaves_vertically(e): return None
                    if e.src.row == n.row and e.src.col < n.col: return 0
                    return 2
                vertical_outlet = self.vertical_outlet(n)
                def out_score(e):
                    if e.dst is None: return 1
                    if e.back or e.dst.loop or e is vertical_outlet: return None
                    if e.dst.row == n.row and e.dst.col > n.col: return 0
                    return 2
                bus = self.bus_outlets(n)
                forward = [e for e in n.outlets if out_score(e) is not None and e in bus]
                direct = self.fits(n)
                if direct: # One stream on each side; others on the top and bottom
                    used = set()
                    for edges, score, side, attr in ((n.inlets, in_score, 'L', 'dst_port'),
                                                     (n.outlets, out_score, 'R', 'src_port')):
                        scored = [(score(e), i, e) for i, e in enumerate(edges)]
                        scored = [i for i in scored if i[0] is not None]
                        best = min(scored, key=lambda x: (x[0], x[1]))[2] if scored else None
                        if best is not None:
                            setattr(best, attr, (side, 0))
                            used.add(side)
                        remaining.extend([(e, attr) for e in edges if e is not best])
                    # A stream to a unit on the left may leave from a free left side
                    for e, attr in list(remaining):
                        if 'L' not in used and attr == 'src_port' and overrides.get((e, attr)) == 'L':
                            e.src_port = ('L', 0)
                            used.add('L')
                            remaining.remove((e, attr))
                elif len(forward) > 1: # All forward outlets leave through a manifold
                    for e in forward: e.src_port = ('R', 0)
                    # Recycles also leave through the manifold (from an end of the bus)
                    recycles = [e for e in n.outlets if e not in forward
                                and e.dst is not None and e.back and not e.dst.loop]
                    for e in recycles: e.src_port = ('R', 0)
                    remaining.extend([(e, 'src_port') for e in n.outlets
                                      if e not in forward and e not in recycles])
                    sides = ((n.inlets, in_score, 'L', 'dst_port'),)
                else:
                    sides = ((n.inlets, in_score, 'L', 'dst_port'),
                             (n.outlets, out_score, 'R', 'src_port'))
                if direct: sides = ()
                for edges, score, side, attr in sides:
                    scored = [(score(e), i, e) for i, e in enumerate(edges)]
                    scored = [i for i in scored if i[0] is not None]
                    if scored:
                        _, _, best = min(scored, key=lambda x: (x[0], x[1]))
                        if best.src is None or best.dst is None:
                            # All feeds (or products) share the side through a manifold
                            chosen = [e for e in edges if e.src is None or e.dst is None]
                        elif attr == 'dst_port':
                            # Inlets from upstream in the same row merge before the
                            # arrow; inlets from other rows enter the top or bottom
                            best_score = score(best)
                            chosen = [e for e in edges if score(e) == best_score]
                        else:
                            chosen = [best]
                        for e in chosen: setattr(e, attr, (side, 0))
                    else:
                        chosen = []
                    for e in edges:
                        if e not in chosen: remaining.append((e, attr))
            top = []
            bottom = []
            for e, attr in remaining:
                other = e.src if attr == 'dst_port' else e.dst
                chosen = overrides.get((e, attr))
                if chosen in ('T', 'B') and other is not None:
                    side = chosen
                elif n.loop and other is not None:
                    side = n.in_side if attr == 'dst_port' else n.out_side
                elif other is None:
                    side = vertical
                elif e.back and attr == 'src_port':
                    # Recycles leave away from the main line
                    side = 'T' if n.row <= 0 else 'B'
                elif other.row < n.row:
                    side = 'T'
                elif other.row > n.row:
                    side = 'B'
                elif e.back:
                    side = 'T'
                else:
                    side = vertical
                (top if side == 'T' else bottom).append((e, attr))
            w = n.width
            if self.fits(n): # Each stream has its own side (top and bottom at the first letter)
                positions = [1]
                straight = set([e for e in n.inlets + n.outlets if e.src is not None and e.dst is not None
                                and (e is self.vertical_outlet(e.src) or e is self.vertical_inlet(e.dst)
                                     or self.leaves_vertically(e))])
                for side, other in (('T', bottom), ('B', top)):
                    items = top if side == 'T' else bottom
                    while len(items) > len(positions):
                        # Streams going straight up or down keep their side
                        movable = [i for i in items if i[0] not in straight] or items
                        item = movable[-1]
                        items.remove(item)
                        other.append(item)
                for side, items in (('T', top), ('B', bottom)):
                    def key(item):
                        e, attr = item
                        o = e.src if attr == 'dst_port' else e.dst
                        kind = 0 if e.src is None else 2 if e.dst is None else 1
                        return (kind, o.col if o is not None else 0)
                    items.sort(key=key)
                    if len(items) == 2: offsets = [1, w - 1]
                    else: offsets = positions[:len(items)]
                    for (e, attr), offset in zip(items, offsets): setattr(e, attr, (side, offset))
                continue
            # Feeds (and products) on the same side share a single stub
            slots = {}
            for side, items in (('T', top), ('B', bottom)):
                feeds = [i for i in items if i[0].src is None]
                products = [i for i in items if i[0].dst is None]
                internal = [i for i in items if i[0].src is not None and i[0].dst is not None]
                def key(item):
                    e, attr = item
                    other = e.src if attr == 'dst_port' else e.dst
                    return (other.col, other.row)
                internal.sort(key=key)
                inlets = [i for i in internal if i[1] == 'dst_port']
                outlets = [i for i in internal if i[1] == 'src_port']
                # Lines to (or from) the same side share an anchor and are joined at junctions
                slots[side] = [i for i in (feeds, inlets, outlets, products) if i]
            for side, other in (('T', 'B'), ('B', 'T')):
                while len(slots[side]) > w and len(slots[other]) < w:
                    internal = [i for i in slots[side] if i[0][0].src is not None and i[0][0].dst is not None]
                    if not internal: break
                    slot = internal[-1]
                    slots[side].remove(slot)
                    slots[other].insert(-1 if slots[other] and slots[other][-1][0][0].dst is None else len(slots[other]), slot)
            w = max(w, len(slots['T']), len(slots['B'])) # Only widen in extreme cases
            for side, items in slots.items():
                k = len(items)
                if k == 0: continue
                stubs = any([e.src is None or e.dst is None for slot in items for e, _ in slot])
                if k == 1:
                    offsets = [1]
                elif k == 2:
                    offsets = [1, w - 1]
                else:
                    offsets = [round(j * (w - 1) / (k - 1)) for j in range(k)]
                for slot, offset in zip(items, offsets):
                    for e, attr in slot: setattr(e, attr, (side, offset))
            n.interior = w - 2
            n.width = w

    def stubs(self, node):
        """Return feeds/products by port."""
        stubs = {}
        for e in node.inlets + node.outlets:
            if e.src is not None and e.dst is not None: continue
            port = e.dst_port if e.src is None else e.src_port
            stubs.setdefault(port, []).append(e)
        return stubs

    def bus_outlets(self, node):
        """
        Return the outlets of a unit that leave through its right side:
        products and streams to units downstream. Streams to units in other
        rows leave through the top or bottom instead when another stream goes
        to a unit in the same row.
        """
        if node.loop: return []
        forward = [e for e in node.outlets
                   if e.dst is None or not (e.back or e.dst.loop)]
        if any([e.dst is not None and e.dst.row == node.row and e.dst.col > node.col for e in forward]):
            forward = [e for e in forward if e.dst is None or e.dst.row == node.row]
        return forward

    def fits(self, node):
        """
        Return whether every stream of a unit fits directly on the unit (one
        on each side, the top, and the bottom, at the first letter of the
        label), so that no junctions ('+') are needed.
        """
        if node.loop: return True
        return len(node.inlets) + len(node.outlets) <= 4

    def has_bus(self, node):
        """Return whether the outlets of a unit leave through a manifold."""
        return not self.fits(node) and len(self.bus_outlets(node)) > 1

    def leaves_vertically(self, e):
        """
        Return whether a stream to a unit in another row leaves the top or
        bottom of its source because the right side is used by a better stream
        (one to a unit in the same row, or a product when there is room).
        """
        src = e.src
        dst = e.dst
        if src is None or dst is None or e.back or src.loop or dst.loop or src.row == dst.row:
            return False
        better = [i for i in src.outlets if i is not e and (
            (i.dst is not None and not i.back and not i.dst.loop
             and i.dst.row == src.row and i.dst.col > src.col)
            or (i.dst is None and self.fits(src))
        )]
        return bool(better)

    def vertical_outlet(self, node):
        """
        Return the only outlet of a unit off the main line if it goes to a unit
        in another row (it leaves straight down or up into that unit).
        """
        if node.loop or node.free or node in self.main or self.has_bus(node): return None
        outlets = node.internal_outlets()
        if len(outlets) != 1: return None
        e = outlets[0]
        if e.back or e.dst.loop or e.dst.row == node.row: return None
        return e

    def vertical_inlet(self, node):
        """
        Return the inlet of a unit that comes straight from the manifold bus of
        a unit in another row (into the bottom of units above, or the top of
        units below whose left side is taken by feeds), if any.
        """
        if node.loop or node.free: return None
        inlets = node.internal_inlets()
        if len(inlets) != 1: return None
        e = inlets[0]
        src = e.src
        if e.back or src.loop or node.row == src.row or not self.has_bus(src): return None
        # Below its source, only when the left side of the unit is taken by feeds
        if node.row > src.row and not any([i.src is None for i in node.inlets]): return None
        lo, hi = sorted([src.row, node.row])
        if any([n is not node and n is not src and not n.free and n.col == src.col
                and lo <= n.row <= hi for n in self.nodes]): return None
        return e

    def manifold(self, node):
        """
        Return the branches of the right manifold of a node as a tuple of
        edges aligned with the row of their target, offsets (relative to
        the node row) of other branches (products and edges to the top or
        bottom of their target), and recycles (which leave from an end of the
        bus). Return None if the node has no manifold.
        """
        edges = [e for e in node.outlets if e.src_port == ('R', 0)]
        recycles = [e for e in edges if e.dst is not None and e.back]
        edges = [e for e in edges if e not in recycles]
        if len(edges) < 2: return None
        bus = node.x + node.width if node.x is not None else None
        vertical = [e for e in edges if e.dst is not None and e.dst_port[0] in ('T', 'B')
                    and e is self.vertical_inlet(e.dst)
                    and (e.dst.x is None or bus is None or e.dst.x + e.dst_port[1] == bus)]
        edges = [e for e in edges if e not in vertical]
        aligned = []
        rows = set()
        for e in sorted([e for e in edges if e.dst is not None and e.dst_port[0] == 'L'],
                        key=lambda e: e.dst.col):
            if e.dst.row in rows: continue # Only one branch per row can be aligned
            if e.dst.row != node.row:
                # The bus cannot pass other units in the same column
                lo, hi = sorted([node.row, e.dst.row])
                if any([n is not node and not n.free and n.col == node.col and lo <= n.row <= hi
                        for n in self.nodes]): continue
            rows.add(e.dst.row)
            aligned.append(e)
        others = [e for e in edges if e not in aligned]
        used = set([0]) if any([e.dst.row == node.row for e in aligned]) else set()
        away = -1 if node.row < 0 else 1 # Away from the main line
        offsets = {}
        # Branches to units go toward their unit; products go away from the main line
        others.sort(key=lambda e: e.dst is None)
        for e in others:
            if e.dst is None:
                sign = away
            elif e.dst.row == node.row: # Opposite to products
                sign = -away
            else:
                sign = 1 if e.dst.row > node.row else -1
            offset = 0
            while offset in used: offset += 2 * sign
            offsets[e] = offset
            used.add(offset)
        return aligned, offsets, recycles, vertical

    def row_extent(self, node):
        """Horizontal extent of a node in its row, including feeds and products
        on its sides and its top band."""
        left = right = 1
        for (side, _), edges in self.stubs(node).items():
            length = max([len(e.label) for e in edges]) + 3
            if side == 'L': left = max(left, length + 1)
            elif side == 'R': right = max(right, length + 1)
        x0 = node.x - left
        x1 = node.x + node.width + right
        extents = self.band_extents(node)
        if 'T' in extents:
            lo, hi = extents['T']
            x0 = min(x0, node.x + lo)
            x1 = max(x1, node.x + hi)
        return x0, x1

    def aligned(self, e):
        """Return whether a stream goes straight up (or down) between two units."""
        return (_facing(e) and e.src.x is not None and e.dst.x is not None
                and e.src.x + e.src_port[1] == e.dst.x + e.dst_port[1])

    def line_rows(self, node, side):
        """
        Rows next to the top (or bottom) of a unit where a line from the
        bottom (or top) of a unit on another row cannot turn when the two
        are not lined up: the arrow and the straight line before it for
        inlets, and the straight line after the port for outlets. Other lines
        turn on the row of the unit at their other end.
        """
        rows = 0
        for e in node.inlets:
            if e.src is not None and e.dst_port[0] == side and _facing(e) and not self.aligned(e):
                rows = max(rows, 2)
        for e in node.outlets:
            if e.dst is not None and e.src_port[0] == side and _facing(e) and not self.aligned(e):
                rows = max(rows, 1)
        return rows

    def line_gap(self, upper, lower):
        """Minimum distance between units on different rows so that lines to
        their facing sides can turn between them."""
        a = self.line_rows(upper, 'B')
        b = self.line_rows(lower, 'T')
        if not (a or b): return 0
        return max(a, 1) + max(b, 1) + 2

    def uses_side(self, node, side):
        """Return whether streams between units connect to the given side."""
        return (
            any([e.src is not None and e.dst_port[0] == side for e in node.inlets])
            or any([e.dst is not None and e.src_port[0] == side for e in node.outlets])
        )

    def stub_lengths(self, node):
        """Return the length of single feed/product stubs on the top or bottom
        by port (feeds or products on the same side are staggered so their
        labels do not collide)."""
        lengths = {}
        for side in ('T', 'B'):
            ports = [(p, edges[0].src is None) for p, edges in self.stubs(node).items()
                     if p[0] == side and len(edges) == 1]
            feeds = sorted([p for p, feed in ports if feed], key=lambda p: p[1])
            products = sorted([p for p, feed in ports if not feed], key=lambda p: -p[1])
            for group in (feeds, products):
                for k, p in enumerate(group): lengths[p] = 2 + 2 * k
        return lengths

    def band_rows(self, node, side):
        """Number of rows taken above (T) or below (B) the node by feeds and
        products."""
        rows = 0
        lengths = self.stub_lengths(node)
        for (s, i), edges in self.stubs(node).items():
            N = len(edges)
            if s == side:
                rows = max(rows, lengths[(s, i)] + 1 if N == 1 else 2 * N + 1)
            elif s == 'L' and N > 1: # Manifold (feeds every other row, starting at the node row)
                above = 2 * ((N - 1) // 2)
                rows = max(rows, above if side == 'T' else 2 * (N - 1) - above)
        manifold = self.manifold(node)
        if manifold:
            sign = -1 if side == 'T' else 1
            for offset in manifold[1].values():
                if offset * sign > 0: rows = max(rows, abs(offset))
        return rows

    def band_extents(self, node):
        """Horizontal extent of feeds and products drawn above (T) or below (B)
        the node, relative to the node."""
        extents = {}
        def add(side, lo, hi):
            if side in extents:
                lo0, hi0 = extents[side]
                lo = min(lo, lo0)
                hi = max(hi, hi0)
            extents[side] = (lo, hi)
        for (side, x), edges in self.stubs(node).items():
            N = len(edges)
            length = max([len(e.label) for e in edges])
            feed = edges[0].src is None
            if side in ('T', 'B'):
                if N == 1:
                    lo, hi = (x - length + 1, x) if feed else (x, x + length - 1)
                else:
                    lo, hi = (x - length - 1, x) if feed else (x, x + length + 2)
                add(side, lo, hi)
            elif side == 'L' and N > 1: # Manifold
                add('T', -length - 3, -2)
                add('B', -length - 3, -2)
        manifold = self.manifold(node)
        if manifold:
            w = node.width
            for e, offset in manifold[1].items():
                if offset == 0: continue
                side = 'T' if offset < 0 else 'B'
                add(side, w, w + 2 + len(e.label) if e.dst is None else w + 1)
            for e in manifold[0]: # The bus passes between rows to aligned branches
                if e.dst.row != node.row:
                    add('B' if e.dst.row > node.row else 'T', w, w)
        return extents

    def position(self, extra):
        extra_rows, extra_cols, extra_decoupled = extra
        nodes = self.nodes
        placed = [n for n in nodes if not n.free]
        cols = sorted(set([n.col for n in placed]))
        rows = sorted(set([n.row for n in nodes]))
        # Margin for recycles going around everything (two rows each and room for arrows)
        n_back = 2 * len([e for e in self.internal if e.back]) + 3
        # Horizontal positions: units are aligned by column, but are shifted
        # right when needed by labels in their row or by connected units
        row_end = {r: n_back for r in rows} # End of last unit or label in row
        row_last = {r: None for r in rows} # Edge leaving right side of last unit in row
        stub_end = {} # End of last top/bottom stub label by row and side
        def side_edge(n, side):
            for e in n.inlets + n.outlets:
                if (e.dst_port if e.dst is n else e.src_port) == (side, 0): return e
        def place(n, x):
            left = side_edge(n, 'L')
            last = row_last[n.row]
            if left is not None and (left.src is None or left.dst is None):
                feeds = [e for e in n.inlets if e.dst_port == ('L', 0)]
                gap = max([len(e.label) for e in feeds]) + (3 if len(feeds) == 1 else 4)
                if last is not None: gap = max(gap, 5)
            elif left is not None and left is last:
                # Room for junctions before the arrow
                gap = 3 if len([e for e in n.inlets if e.dst_port == ('L', 0)]) > 1 else 2
            elif left is not None or last is not None:
                gap = 5
            else:
                gap = 2
            x = max(x, row_end[n.row] + gap)
            extents = self.band_extents(n)
            for side, (lo, hi) in extents.items():
                x = max(x, stub_end.get((n.row, side), -2) + 3 - lo)
            # Lines to the top or bottom stay two spaces away from labels
            lines = {}
            for e in n.inlets + n.outlets:
                if e.src is None or e.dst is None: continue
                side, offset = e.dst_port if e.dst is n else e.src_port
                if side in ('T', 'B'): lines.setdefault(side, []).append(offset)
            for side, offsets in lines.items():
                x = max(x, stub_end.get((n.row, side), -2) + 3 - min(offsets))
            n.x = x
            right = side_edge(n, 'R')
            end = x + n.width
            manifold = self.manifold(n)
            if manifold:
                aligned, offsets, _, _ = manifold
                end += 1
                right = None
                for e in aligned:
                    if e.dst.row == n.row: right = e
                for e, offset in offsets.items():
                    if offset == 0: end += 2 + (len(e.label) if e.dst is None else 0)
            elif right is not None and (right.src is None or right.dst is None):
                products = [e for e in n.outlets if e.src_port == ('R', 0)]
                end += max([len(e.label) for e in products]) + (2 if len(products) == 1 else 3)
                right = None
            row_end[n.row] = end
            row_last[n.row] = right
            for side, (lo, hi) in extents.items():
                stub_end[n.row, side] = max(stub_end.get((n.row, side), -2), x + hi)
            for side, offsets in lines.items():
                stub_end[n.row, side] = max(stub_end.get((n.row, side), -2), x + max(offsets))
        for n in nodes: n.x = None
        base = n_back
        previous = None
        for c in cols:
            if previous is not None:
                base = min([n.x for n in placed if n.col == previous]) + 1 + extra_cols # Keep columns in order
            members = [n for n in placed if n.col == c]
            members.sort(key=lambda n: (n.loop, abs(n.row)))
            for n in members:
                x = base
                vertical = self.vertical_inlet(n)
                straight = None
                for e in n.internal_inlets():
                    p = e.src
                    if e is vertical: continue
                    if not e.back and p.x is not None and p.col < c:
                        if e.src_port[0] in ('T', 'B'):
                            if _facing(e): # Straight up or down
                                straight = p.x + e.src_port[1] - e.dst_port[1]
                            else: # Turns toward the left side of the unit
                                x = max(x, p.x + e.src_port[1] + 3)
                        else:
                            x = max(x, p.x + p.width + (3 if e.src_port == ('R', 0) and self.manifold(p) else 2))
                if straight is not None: x = straight
                if n.loop: # Align with units directly above or below in the loop
                    for side, edges, attr in ((n.in_side, n.internal_inlets(), 'src'),
                                              (n.out_side, n.internal_outlets(), 'dst')):
                        if side in ('T', 'B'):
                            for e in edges:
                                other = getattr(e, attr)
                                if other.x is not None and other.col == c: x = max(x, other.x)
                vertical = self.vertical_inlet(n)
                if vertical and vertical.src.x is not None:
                    x = max(x, vertical.src.x + vertical.src.width - vertical.dst_port[1])
                place(n, x)
            previous = c
        # Pull units off the main line toward the units they feed to keep lines short
        main = set(self.main)
        for n in sorted(placed, key=lambda n: -n.x):
            if n in main or n.loop or self.manifold(n) or self.vertical_inlet(n): continue
            # Units lined up with a unit feeding them from below (or above) stay
            if any([_facing(e) and e.src.x is not None and e.src.col < n.col
                    for e in n.internal_inlets()]): continue
            outlets = n.internal_outlets()
            if not outlets: continue
            if any([e.back or e.dst.x is None or e.dst.x <= n.x for e in outlets]): continue
            desired = []
            for e in outlets:
                side, offset = e.dst_port
                if _facing(e): # Straight down or up into the unit
                    desired.append(e.dst.x + offset - e.src_port[1])
                elif e.src_port[0] in ('T', 'B'):
                    continue
                elif side == 'L':
                    merged = len([i for i in e.dst.inlets if i.dst_port == ('L', 0)]) > 1
                    gap = 2 if e.dst.row == n.row and not merged else 3
                    desired.append(e.dst.x - n.width - gap)
                else:
                    desired.append(e.dst.x + offset - n.width - 2)
            if not desired: continue
            x = min(desired)
            successors = set([e.dst for e in outlets])
            for m in placed: # Do not pass other units in the same row
                if m is not n and m not in successors and m.row == n.row and m.x > n.x:
                    x = min(x, m.x - n.width - 5)
            if x > n.x:
                if self.band_extents(n): continue # Feeds or products above or below
                n.x = x
        # Units placed relative to another unit (the optimizer tries these
        # positions and keeps them only if they lower the loss)
        anchors = getattr(self, 'anchors', {})
        if anchors:
            for _ in range(2):
                for n in sorted(placed, key=lambda n: (n.col, n.order)):
                    if n not in anchors or n in main: continue
                    m, delta = anchors[n]
                    if m.x is None: continue
                    n.x = m.x + delta
                    row_end[n.row] = max(row_end[n.row], self.row_extent(n)[1])
        for n in self.free_nodes: place(n, n_back)
        width = max(list(row_end.values()) + list(stub_end.values())) + n_back
        # Vertical positions
        row_y = {}
        top = max([self.band_rows(n, 'T') for n in nodes if n.row == rows[0]])
        y = n_back + top
        previous = None
        for r in rows:
            if previous is not None:
                upper = [n for n in nodes if n.row == previous]
                lower = [n for n in nodes if n.row == r]
                # Lines to the top or bottom of units need room for the arrow
                vertical = (
                    any([self.uses_side(n, 'B') for n in upper])
                    or any([self.uses_side(n, 'T') for n in lower])
                )
                gap = 3 if vertical else 2
                # Feeds and products below a unit only push down units they overlap with
                for b in lower:
                    above = self.band_rows(b, 'T')
                    gap = max(gap, above + 1)
                    b0, b1 = self.row_extent(b)
                    for a in upper:
                        below = self.band_rows(a, 'B')
                        if not below: continue
                        lo, hi = self.band_extents(a)['B']
                        if a.x + lo <= b1 + 1 and b0 - 1 <= a.x + hi:
                            # Room for the port and a straight line next to it
                            room = 2 if vertical else 0
                            gap = max(gap, below + above + 1 + room)
                    for a in upper: # Room for lines to turn between units
                        a0, a1 = self.row_extent(a)
                        if a0 <= b1 + 1 and b0 <= a1 + 1: gap = max(gap, self.line_gap(a, b))
                gap += getattr(self, 'row_extra', {}).get(r, extra_rows)
                y += gap
            row_y[r] = y
            previous = r
        height = y + 1 + max([self.band_rows(n, 'B') for n in nodes if n.row == rows[-1]]) + n_back
        for n in nodes: n.y = row_y[n.row]
        self.decouple_rows(extra_decoupled)
        return width, height

    def decouple_rows(self, extra_rows):
        """
        Move units off the main line as close to it as the units between them
        allow (units in a row do not need to be at the same height). Units
        connected side by side move together.
        """
        nodes = [n for n in self.nodes if not n.free]
        extents = {n: self.row_extent(n) for n in nodes}
        def overlap(a, b):
            a0, a1 = extents[a]
            b0, b1 = extents[b]
            return a0 <= b1 + 1 and b0 <= a1 + 1
        tight = getattr(self, 'tight', set())
        self.decoupled = decoupled = []
        def band(node, side, other):
            # Rows of feeds/products of a node on a side that overlap the other node
            rows = self.band_rows(node, side)
            if not rows: return 0
            lo, hi = self.band_extents(node).get(side, (0, node.width - 1))
            b0, b1 = extents[other]
            return rows if node.x + lo <= b1 + 1 and b0 - 1 <= node.x + hi else 0
        def gap(upper, lower, extra):
            vertical = self.uses_side(upper, 'B') or self.uses_side(lower, 'T')
            bands = band(upper, 'B', lower) + band(lower, 'T', upper) + 1
            if vertical and bands > 1: bands += 2 # Room for the port and a straight line
            return max(3 if vertical else 2, bands, self.line_gap(upper, lower)) + extra
        for sign in (-1, 1):
            rows = sorted(set([n.row for n in nodes if n.row * sign > 0]), key=abs)
            for r in rows:
                members = [n for n in nodes if n.row == r]
                # Units connected side by side in the row move together
                groups = []
                seen = set()
                for n in members:
                    if n in seen: continue
                    group = []
                    stack = [n]
                    seen.add(n)
                    while stack:
                        m = stack.pop()
                        group.append(m)
                        for e in m.internal_inlets() + m.internal_outlets():
                            other = e.src if e.dst is m else e.dst
                            port = e.dst_port if e.dst is m else e.src_port
                            if (other in members and other not in seen
                                and port[0] in ('L', 'R') and other.row == r):
                                seen.add(other)
                                stack.append(other)
                    groups.append(group)
                for group in groups:
                    key = min([n.order for n in group])
                    decoupled.append(key)
                    roomy = [self.roomy[n.order] for n in group if n.order in self.roomy]
                    if roomy: extra = max(roomy)
                    else: extra = 0 if key in tight else extra_rows
                    ys = []
                    for n in group:
                        for m in nodes:
                            if m in group or not (0 <= m.row * sign < abs(r)): continue
                            if not overlap(n, m): continue
                            if sign < 0:
                                ys.append(m.y - gap(n, m, extra))
                            else:
                                ys.append(m.y + gap(m, n, extra))
                    if not ys: continue
                    y = min(ys) if sign < 0 else max(ys)
                    # Move toward the main line (or away from it to give a branch more room)
                    if (y - group[0].y) * sign < 0 or extra > 0:
                        for n in group: n.y = y

    def shorten(self, grid, e, info):
        """
        Route a drawn line again on the finished grid (everything else stays
        as is) and keep the new route if it is shorter or has fewer turns, with
        no overlaps and no lines right next to it. Return the new path and its
        counts, or None if the old route stays.
        """
        path, _, _, source, sink, counts, start, start_dir, goal, goal_dir = info
        chars = grid.chars
        state = grid.state
        sources = grid.source
        sinks = grid.sink
        orientation = grid.orientation
        cells = [(x, y) for x, y, _ in path]
        # Lines joined to this one cannot be moved
        if any([sources[y][x] is MIXED or sinks[y][x] is MIXED for x, y in cells[:-1]]): return None
        saved = [(x, y, chars[y][x], state[y][x], sources[y][x], sinks[y][x], orientation[y][x])
                 for x, y in cells]
        own = grid.cells.get(source, [])
        def erase():
            for i, (x, y, d) in enumerate(path):
                if i < len(path) - 1 and state[y][x] == CROSSING: # Keep the other line
                    if d in (LEFT, RIGHT):
                        chars[y][x] = '|'; state[y][x] = orientation[y][x] = VERTICAL
                    else:
                        chars[y][x] = '-'; state[y][x] = orientation[y][x] = HORIZONTAL
                else:
                    chars[y][x] = ' '; state[y][x] = FREE; orientation[y][x] = None
                    sources[y][x] = sinks[y][x] = None
            for cell in cells:
                if cell in own: own.remove(cell)
        def restore():
            for x, y, c, st, so, si, o in saved:
                chars[y][x] = c; state[y][x] = st; sources[y][x] = so; sinks[y][x] = si
                orientation[y][x] = o
            own.extend(cells)
        erase()
        options = [(*start, start_dir, 0, None, start_dir in (LEFT, RIGHT))]
        new, start_junction, end_junction = _route(grid, options, goal, goal_dir, True, source, sink)
        def turns(p): return sum([p[i][2] != p[i + 1][2] for i in range(len(p) - 1)])
        better = (new is not None and start_junction is None and end_junction is None
                  and (len(new), turns(new)) < (len(path), turns(path)))
        if not better:
            restore()
            return None
        result = _draw_path(grid, new, _arrow[e.dst_port[0]], None, None, source, sink)
        if result[1] or result[3] or result[4] > counts[4]: # Overlaps, jogs, or lines next to it
            # Undo
            new_cells = [(x, y) for x, y, _ in new]
            for x, y in new_cells:
                if state[y][x] == CROSSING:
                    pass
            erase_new = [(x, y, d) for x, y, d in new]
            for i, (x, y, d) in enumerate(erase_new):
                if i < len(erase_new) - 1 and state[y][x] == CROSSING:
                    if d in (LEFT, RIGHT):
                        chars[y][x] = '|'; state[y][x] = orientation[y][x] = VERTICAL
                    else:
                        chars[y][x] = '-'; state[y][x] = orientation[y][x] = HORIZONTAL
                else:
                    chars[y][x] = ' '; state[y][x] = FREE; orientation[y][x] = None
                    sources[y][x] = sinks[y][x] = None
            for cell in new_cells:
                if cell in own: own.remove(cell)
            restore()
            return None
        if e.src_port[0] in ('L', 'R'):
            x, y, _ = new[0]
            state[y][x] = BLOCKED
        if e.dst_port[0] in ('L', 'R') and len(new) > 1:
            x, y, _ = new[-2]
            state[y][x] = BLOCKED
        return new, result

    def restore_names(self, grid, drawn_text, labels_drawn):
        """
        Replace shortened feed and product labels with their full names where
        they fit in blank space (with two spaces to anything else and no other
        feed or product label directly above or below).
        """
        names = {e.label: e.name for e in self.edges
                 if (e.src is None) != (e.dst is None) and e.name and e.label}
        chars = grid.chars
        state = grid.state
        W = grid.width
        H = grid.height
        # Full names must fit within the drawing (they do not widen it)
        used = [x for row in chars for x, c in enumerate(row) if c != ' ']
        if not used: return
        left = min(used)
        right = max(used)
        for feed, y, x, text, index in drawn_text:
            if feed:
                label = text[:-2] if text.endswith(('->', '-+')) else text
                start = x
            else:
                prefix = '+->' if text.startswith('+->') else '->' if text.startswith('->') else ''
                label = text[len(prefix):]
                start = x + len(prefix)
            name = names.get(label)
            if not name or name == label: continue
            extra = len(name) - len(label)
            if feed:
                begin = start - extra
                cells = range(begin - 2, start)
            else:
                begin = start
                cells = range(start + len(label), start + len(name) + 2)
            if begin < left or begin + len(name) - 1 > right: continue
            if any([0 <= c < W and chars[y][c] != ' ' for c in cells]): continue
            _, a0, b0 = labels_drawn[feed][index]
            a1 = a0 - extra if feed else a0
            b1 = b0 if feed else b0 + extra
            if any([abs(yy - y) == 1 and aa <= b1 and a1 <= bb
                    for i, (yy, aa, bb) in enumerate(labels_drawn[feed]) if i != index]): continue
            for i, c in enumerate(name):
                chars[y][begin + i] = c
                state[y][begin + i] = BLOCKED
            labels_drawn[feed][index] = (y, a1, b1)

    def draw(self, extra):
        width, height = self.position(extra)
        grid = _Grid(width, height)
        nodes = self.nodes
        for n in nodes:
            grid.block_text(n.x, n.y, n.text())
            for i in range(n.x, n.x + n.width): # Only vertical lines right above or below units
                grid.vertical_only.add((i, n.y - 1))
                grid.vertical_only.add((i, n.y + 1))
        labels_drawn = {True: [], False: []} # Rows and extents of feeds (True) and products (False)
        drawn_text = [] # Feeds and products drawn (to restore full names later)
        def draw_label(feed, x, y, text):
            grid.block_text(x, y, text)
            labels_drawn[feed].append((y, x, x + len(text) - 1))
            drawn_text.append((feed, y, x, text, len(labels_drawn[feed]) - 1))
            # Keep a space between labels and anything else (lines must not touch them)
            spaces = [(x - 1, y), (x - 2, y)] if feed else [(x + len(text), y), (x + len(text) + 1, y)]
            spaces += [(i, j) for j in (y - 1, y + 1) for i in range(x - 1, x + len(text) + 1)]
            for i, j in spaces:
                if grid.inside(i, j) and grid.state[j][i] == FREE:
                    grid.state[j][i] = BLOCKED
        # Feeds and products
        for n in nodes:
            for (side, i), edges in self.stubs(n).items():
                feed = edges[0].src is None
                labels = [e.label for e in edges]
                N = len(labels)
                x, y = _port_cell(n, (side, i))
                if side == 'R' and self.manifold(n): continue
                if side in ('L', 'R'):
                    if N == 1:
                        if side == 'L':
                            text = labels[0] + '->'
                            draw_label(True, x - len(text) + 1, y, text)
                        else:
                            draw_label(False, x, y, '->' + labels[0])
                        continue
                    # Manifold
                    grid.block_text(x, y, '>')
                    x -= 1
                    rows = [y + 2 * k - 2 * ((N - 1) // 2) for k in range(N)]
                    for yy in range(rows[0], rows[-1] + 1):
                        if yy != y and yy not in rows: grid.block_text(x, yy, '|')
                    if y not in rows: grid.block_text(x, y, '+')
                    for label, yy in zip(labels, rows):
                        text = label + '-+'
                        draw_label(True, x - len(text) + 1, yy, text)
                    continue
                sign = -1 if side == 'T' else 1
                if N == 1:
                    length = self.stub_lengths(n)[(side, i)]
                    for j in range(length):
                        if feed:
                            c = _arrow[side] if j == 0 else '|'
                        else:
                            c = ('v' if side == 'B' else '^') if j == length - 1 else '|'
                        grid.block_text(x, y + sign * j, c)
                    label = labels[0]
                    draw_label(feed, x - len(label) + 1 if feed else x, y + sign * length, label)
                    continue
                if feed:
                    grid.block_text(x, y, _arrow[side])
                    grid.block_text(x, y + sign, '|')
                else:
                    grid.block_text(x, y, '|')
                    grid.block_text(x, y + sign, '|')
                # Comb
                for k, label in enumerate(labels):
                    yy = y + sign * (2 + 2 * k)
                    if k: grid.block_text(x, yy - sign, '|')
                    if feed:
                        text = label + '-+'
                        draw_label(True, x - len(text) + 1, yy, text)
                    else:
                        draw_label(False, x, yy, '+->' + label)
        # Right manifolds
        drawn = set() # Streams drawn as part of a manifold
        starts = {} # Start cell, direction, and source of lines from manifolds
        for n in nodes:
            manifold = self.manifold(n)
            if not manifold: continue
            aligned, offsets, recycles, vertical = manifold
            offsets = offsets.copy()
            for e in aligned: offsets[e] = _port_cell(e.dst, e.dst_port)[1] - n.y
            x = n.x + n.width
            ends = [_port_cell(e.dst, e.dst_port)[1] - n.y for e in vertical]
            lo = min([0] + list(offsets.values()) + ends)
            hi = max([0] + list(offsets.values()) + ends)
            junctions = set([n.y + i for i in offsets.values()] + [n.y + i for i in ends])
            for e, end in zip(vertical, ends): # The bus goes straight into the unit
                grid.block_text(x, n.y + end, _arrow[e.dst_port[0]])
                drawn.add(e)
            for yy in range(n.y + lo, n.y + hi + 1):
                if yy != n.y and yy not in junctions: grid.block_text(x, yy, '|')
            if n.y not in junctions: grid.block_text(x, n.y, '+')
            up = any([not (e.dst_port[0] == 'B' or e.dst.row > n.row) for e in recycles])
            down = any([e.dst_port[0] == 'B' or e.dst.row > n.row for e in recycles])
            for e, offset in offsets.items():
                if e.dst is None:
                    draw_label(False, x, n.y + offset, '+->' + e.label)
                else:
                    # A line to a unit leaving an end of the bus is a corner, not a junction
                    corner = (offset == lo < 0 and not up) or (offset == hi > 0 and not down)
                    grid.block_text(x, n.y + offset, '-' if corner else '+')
                    cell = (x + 1, n.y + offset)
                    starts[e] = (cell, RIGHT, (n, cell))
            for e in recycles: # Continue the bus up (or down) to the recycle
                if e.dst_port[0] == 'B' or e.dst.row > n.row:
                    starts[e] = ((x, n.y + hi + 1), DOWN, (n, DOWN))
                else:
                    starts[e] = ((x, n.y + lo - 1), UP, (n, UP))
        # Reserve ports
        ports = []
        for e in self.internal:
            if e in drawn: continue
            start = starts[e][0] if e in starts else _port_cell(e.src, e.src_port)
            goal = _port_cell(e.dst, e.dst_port)
            ports.append((e, start, goal))
            for x, y in (start, goal):
                if grid.inside(x, y) and grid.state[y][x] == FREE: grid.state[y][x] = BLOCKED
            grid.no_junction.add(start)
        # Shorter lines first; recycles to units further left go outside
        ports.sort(key=lambda x: (abs(x[1][0] - x[2][0]) + abs(x[1][1] - x[2][1]),
                                  x[0].back, -x[2][0] if x[0].back else 0))
        crossings = overlaps = bends = jogs = adjacent = failed = 0
        drawn_lines = {}
        paths = {}
        used = set()
        connected = set() # Sources and sinks already connected by a line
        for e, start, goal in ports:
            if not (grid.inside(*start) and grid.inside(*goal)):
                failed += 1
                continue
            if grid.chars[start[1]][start[0]] != ' ' or grid.chars[goal[1]][goal[0]] != ' ':
                failed += 1 # Port on top of text
                continue
            if e in starts:
                _, start_dir, source = starts[e]
            else:
                start_dir = _outward[e.src_port[0]]
                source = (e.src, e.src_port)
            sink = (e.dst, e.dst_port)
            if (source, sink) in connected: continue # Same line as another stream
            connected.add((source, sink))
            goal_dir = _inward[e.dst_port[0]]
            options = _branches(grid, source)
            if start not in used:
                options.append((*start, start_dir, 0, None, start_dir in (LEFT, RIGHT)))
                grid.state[start[1]][start[0]] = FREE
            goal_open = goal not in used
            if goal_open: grid.state[goal[1]][goal[0]] = FREE
            path, start_junction, end_junction = _route(
                grid, options, goal, goal_dir, goal_open, source, sink
            )
            if path is not None:
                if start_junction is None: used.add(start)
                if end_junction is None: used.add(goal)
            for x, y in (start, goal): # Keep reserving ports that are not used yet
                if (x, y) not in used and grid.state[y][x] == FREE: grid.state[y][x] = BLOCKED
            if path is None:
                failed += 1
                continue
            c, o, b, j, a = _draw_path(grid, path, _arrow[e.dst_port[0]],
                                       start_junction, end_junction, source, sink)
            drawn_lines[e] = (path, start_junction, end_junction, source, sink,
                              (c, o, b, j, a), start, start_dir, goal, goal_dir)
            crossings += c
            overlaps += o
            bends += b
            jogs += j
            adjacent += a
            paths[e] = [(x, y) for x, y, _ in path]
            # Keep other lines from crossing right next to ports and arrows
            if start_junction is None and e.src_port[0] in ('L', 'R'):
                x, y, _ = path[0]
                grid.state[y][x] = BLOCKED
            if end_junction is None and e.dst_port[0] in ('L', 'R') and len(path) > 1:
                x, y, _ = path[-2]
                grid.state[y][x] = BLOCKED
        # Shorten recycles (fewer cells and turns) without changing anything else
        for e, info in list(drawn_lines.items()):
            if not (e.back or e.src.loop or e.dst.loop): continue
            path, start_junction, end_junction, source, sink, counts, start, start_dir, goal, goal_dir = info
            if start_junction or end_junction: continue
            new = self.shorten(grid, e, info)
            if new is None: continue
            path, counts_new = new
            for i, (old, value) in enumerate(zip(counts, counts_new)):
                if i == 0: crossings += value - old
                elif i == 1: overlaps += value - old
                elif i == 2:
                    bends += value - old
                elif i == 3: jogs += value - old
                else: adjacent += value - old
            paths[e] = [(x, y) for x, y, _ in path]
        outside = 0
        active = set(self.nodes)
        for origin, chain, target in self.loops:
            if chain[0] not in active: continue
            # Lines of other streams stay inside the loop unless they enclose it
            above = chain[0].row < origin.row
            outer = min([n.y for n in chain]) if above else max([n.y for n in chain])
            lo = min([target.x] + [n.x for n in chain])
            hi = max([origin.x + origin.width] + [n.x + n.width for n in chain]) - 1
            members = set(chain)
            for e, cells in paths.items():
                if e.src in members or e.dst in members: continue
                xs = [x for x, _ in cells]
                if min(xs) <= lo and max(xs) >= hi: continue
                for x, y in cells:
                    if lo <= x <= hi and (y < outer if above else y > outer):
                        outside += 1
                        break
        for e, cells in paths.items(): # Cells of recycle lines
            if e.back: grid.tags.update(cells)
        self.restore_names(grid, drawn_text, labels_drawn)
        # Labels must only touch their own arrow or stub
        touching_labels = 0
        chars = grid.chars
        for feed, y, x, text, index in drawn_text:
            _, a, b = labels_drawn[feed][index]
            label = text[:-2] if feed and text.endswith(('->', '-+')) else text
            if not feed: label = text[3:] if text.startswith('+->') else text[2:] if text.startswith('->') else text
            stub = label == text # Feeds/products on stubs (the stub touches the label)
            for j in (y - 1, y + 1):
                if not 0 <= j < grid.height: continue
                for i in range(a - 1, b + 2):
                    if 0 <= i < grid.width and chars[j][i] not in (' ',):
                        if stub and chars[j][i] in '|^v' and (i == (b if feed else a)): continue
                        touching_labels += 1
            for i in ((a - 1,) if feed else (b + 1,)):
                if 0 <= i < grid.width and chars[y][i] != ' ': touching_labels += 1
        text = grid.render()
        self.tags = grid.tags
        lines = text.splitlines()
        # Feeds (or products) on rows right next to each other
        crowded = 0
        for drawn in labels_drawn.values():
            for i, (y1, a1, b1) in enumerate(drawn):
                for y2, a2, b2 in drawn[i + 1:]:
                    if abs(y1 - y2) == 1 and a1 <= b2 and a2 <= b1: crowded += 1 # Directly above or below
        # Junctions must have a line between them
        touching = 0
        chars = grid.chars
        for y in range(grid.height):
            row = chars[y]
            below = chars[y + 1] if y + 1 < grid.height else None
            for x in range(grid.width):
                if row[x] != '+': continue
                if x + 1 < width and row[x + 1] == '+': touching += 1
                if below is not None and below[x] == '+': touching += 1
        junctions = text.count('+')
        # Only spaces or '-' beside vertical lines ('|' beside '|' is counted above)
        beside = 0
        for y in range(grid.height):
            row = chars[y]
            for x in range(grid.width):
                if row[x] != '|': continue
                for xx in (x - 1, x + 1):
                    if 0 <= xx < grid.width and row[xx] not in ' -|': beside += 1
        # Lines between units side by side that are longer than needed
        stretch = 0
        for e, cells in paths.items():
            if e.src_port[0] == 'R' and e.dst_port[0] == 'L' and len(set([y for _, y in cells])) == 1:
                stretch += max(len(cells) - 2, 0)
        # Junctions, crossings, turns, and stretched lines count as fractions
        # of an error
        length = sum([len(i) for i in paths.values()]) # City block length of lines
        errors = (overlaps + jogs + adjacent + outside + crowded + touching + grid.collisions + beside
                  + 10 * failed + 0.2 * junctions + 0.3 * crossings + 0.5 * bends
                  + 0.1 * stretch + touching_labels)
        height = len(lines)
        width = max([len(i) for i in lines], default=0)
        return text, (errors, height, length, crossings, width, bends)

    def render(self, signs, extra, active=None):
        """
        Draw the flowsheet with the given sides of branches and spacing. If
        `active` is given, only those units (and the streams between them) are
        drawn.
        """
        if active is None:
            self.place_rows(signs)
            self.assign_ports()
            return self.draw(extra)
        saved = (self.nodes, self.edges, self.internal, self.free_nodes,
                 [(n, n.inlets, n.outlets) for n in self.nodes])
        keep = active
        self.nodes = [n for n in self.nodes if n in keep]
        self.edges = [e for e in self.edges
                      if (e.src is None or e.src in keep) and (e.dst is None or e.dst in keep)]
        self.internal = [e for e in self.internal if e.src in keep and e.dst in keep]
        self.free_nodes = [n for n in self.free_nodes if n in keep]
        for n in self.nodes:
            n.inlets = [e for e in n.inlets if e.src is None or e.src in keep]
            n.outlets = [e for e in n.outlets if e.dst is None or e.dst in keep]
        try:
            self.place_rows(signs)
            self.assign_ports()
            return self.draw(extra)
        finally:
            self.nodes, self.edges, self.internal, self.free_nodes, lists = saved
            for n, inlets, outlets in lists:
                n.inlets = inlets
                n.outlets = outlets

    def optimize(self):
        """
        Build the layout one branch at a time: the main line first, then each
        recycle loop or short branch (from left to right), choosing only the
        side of the main line and the spacing of the branch being added (the
        branches already placed keep their choices). Finally, choose the
        spacing of the whole flowsheet. The best layout is the one with the
        fewest errors (overlapping lines, jogs, lines right next to each other,
        lines outside recycle loops they do not enclose, failed connections,
        and label collisions; each junction counts as 0.2 errors, each crossing
        as 0.3 errors, and each turn in a recycle loop as 0.5 errors), then the
        smallest height, then the fewest crossings, the smallest width, and the
        fewest bends.
        """
        n_loops = self.n_loops
        default = [-1] * n_loops + [1] * (len(self.groups) - n_loops)
        signs = list(default)
        self.tight = set()
        self.row_extra = {}
        self.roomy = {}
        self.anchors = anchors = {}
        self.sides = chosen_sides = {}
        spacing = SPACINGS[0]
        active = set(self.main)
        # Recycle loops are decided together with the branches they hang off
        owner = {}
        for i, group in enumerate(self.groups):
            for n in group: owner[n] = i
        parent = list(range(len(self.groups)))
        def find(i):
            while parent[i] != i: i = parent[i]
            return i
        for i, (origin, chain, target) in enumerate(self.loops):
            for n in (origin, target):
                if n in owner and owner[n] != i: parent[find(i)] = find(owner[n])
        sets = {}
        for i, group in enumerate(self.groups):
            if group: sets.setdefault(find(i), []).append(i)
        order = sorted(sets.values(), key=lambda s: min([n.order for i in s for n in self.groups[i]]))
        for members in order:
            nodes = [n for i in members for n in self.groups[i]]
            active.update(nodes)
            first = default[members[0]]
            options = []
            for sign in (first, -first):
                for extra in (0, 1):
                    for i in members: signs[i] = sign
                    for n in nodes: self.roomy[n.order] = extra
                    text, score = self.render(tuple(signs), spacing, active)
                    options.append(((*score, sign != first, extra), sign, extra))
            score, sign, extra = min(options, key=lambda x: x[0])
            for i in members: signs[i] = sign
            for n in nodes: self.roomy[n.order] = extra
            best = score[:-2]
            # Try other sides for the streams of the new units (top instead
            # of bottom, or the left side for streams to units on the left);
            # keep those that lower the loss
            self.render(tuple(signs), spacing, active)
            tries = []
            new = set(nodes)
            for e in self.internal:
                if not (e.src in new or e.dst in new): continue
                if e.src not in active or e.dst not in active: continue
                if self.aligned(e): continue
                for attr, n, m in (('src_port', e.src, e.dst), ('dst_port', e.dst, e.src)):
                    side = getattr(e, attr)[0]
                    if side not in ('T', 'B'): continue
                    tries.append((e, attr, 'B' if side == 'T' else 'T'))
                    if attr == 'src_port' and m.x < n.x: tries.append((e, attr, 'L'))
            for e, attr, side in tries:
                key = (e, attr)
                previous = chosen_sides.get(key)
                chosen_sides[key] = side
                text, score = self.render(tuple(signs), spacing, active)
                if score < best:
                    best = score
                elif previous is None:
                    del chosen_sides[key]
                else:
                    chosen_sides[key] = previous
            # Try positions of the new units where a line to the top (or
            # bottom) of a unit goes straight; keep those that lower the loss
            self.render(tuple(signs), spacing, active)
            tries = []
            for n in nodes:
                candidates = []
                for e in n.inlets + n.outlets:
                    m = e.src if e.dst is n else e.dst
                    if m is None or m is n or m not in active or m.x is None: continue
                    mine, theirs = (e.dst_port, e.src_port) if e.dst is n else (e.src_port, e.dst_port)
                    if mine[0] not in ('T', 'B') or theirs[0] not in ('T', 'B'): continue
                    delta = theirs[1] - mine[1]
                    if n.x != m.x + delta and (m, delta) not in candidates:
                        candidates.append((m, delta))
                tries.extend([(n, i) for i in candidates])
            for n, candidate in tries:
                previous = anchors.get(n)
                anchors[n] = candidate
                text, score = self.render(tuple(signs), spacing, active)
                if score < best:
                    best = score
                elif previous is None:
                    del anchors[n]
                else:
                    anchors[n] = previous
        # Spacing of the whole flowsheet
        best = None
        for spacing in FINAL_SPACINGS:
            text, score = self.render(tuple(signs), spacing)
            if best is None or score < best[1]: best = (text, score, self.tags)
        self.roomy = {}
        self.anchors = {}
        self.sides = {}
        self.recycle_cells = best[2]
        return best[0]


def _stream_labels(IDs, length=8):
    """
    Return a dictionary of labels for feeds and products by stream ID: the
    first letters (8 by default) followed by any digits. Repeated labels are
    distinguished with numbers.
    """
    short = {}
    for ID in IDs:
        if not ID or ID in short: continue
        letters = ''.join([i for i in ID if i.isalpha()])[:length]
        digits = ''.join([i for i in ID if i.isdigit()])
        short[ID] = (letters, digits)
    groups = {}
    for ID, (letters, digits) in short.items():
        groups.setdefault(letters + digits, []).append(ID)
    labels = {}
    used = set([i for i, j in groups.items() if len(j) == 1])
    for label, group in groups.items():
        if len(group) == 1:
            labels[group[0]] = label
            continue
        number = 1
        for ID in group:
            letters = short[ID][0]
            while letters + str(number) in used: number += 1
            labels[ID] = letters + str(number)
            used.add(labels[ID])
            number += 1
    return labels


def ascii_flowsheet(nodes, edges, title=None, stream_label_length=8, unit_label_length=10,
                    return_recycles=False):
    """
    Return an ASCII diagram of a flowsheet.

    Parameters
    ----------
    nodes : Iterable[tuple[Hashable, str]]
        Key and name of each node. Node order should follow the
        processing order (edges going backwards are drawn as recycles).
    edges : Iterable[tuple[Hashable|None, int, str, int, Hashable|None]]
        Source key, source port, name, sink port, and sink key of each edge.
        A source of None represents a feed and a sink of None represents
        a product. Labels are only shown for feeds and products.
    title : str, optional
        Title placed above the diagram.
    stream_label_length : int, optional
        Maximum number of letters in feed and product labels. Defaults to 8.
    unit_label_length : int, optional
        Maximum number of letters in unit labels. Defaults to 10.
    return_recycles : bool, optional
        Whether to also return the cells (column, row) of lines of recycle
        streams (streams going back to upstream units), e.g. to plot them in
        another color with `ascii_plot`. Defaults to False.

    Notes
    -----
    Labels are made before the layout: the first letters of the name
    (keeping their case) followed by any digits in the name. Repeated labels
    are distinguished with numbers. Unit labels shorter than 2 characters are
    padded with spaces on the right.

    """
    nodes = list(nodes)
    unit_labels = _stream_labels([name for _, name in nodes], unit_label_length)
    node_dct = {}
    for i, (key, name) in enumerate(nodes):
        # Unit labels have at least 2 characters (padded with spaces on the right)
        node_dct[key] = _Node(key, (unit_labels.get(name, name) or '').ljust(2), i)
    node_list = list(node_dct.values())
    if not node_list: return (title or '', set()) if return_recycles else (title or '')
    edge_list = []
    pairs = set()
    edges = list(edges)
    labels = _stream_labels([e[2] for e in edges if (e[0] is None) != (e[4] is None)],
                            stream_label_length)
    names = [label for _, _, label, _, _ in edges]
    edges = [(src, si, labels.get(label, label) if (src is None) != (dst is None) else label, di, dst)
             for src, si, label, di, dst in edges]
    for (src, src_index, label, dst_index, dst), name in zip(edges, names):
        src = node_dct.get(src)
        dst = node_dct.get(dst)
        if src is None and dst is None: continue
        label = label or ''
        if src is not None and dst is not None:
            if (src, dst) in pairs: continue # Parallel streams are drawn as one line
            pairs.add((src, dst))
        e = _Edge(src, src_index, label, dst_index, dst)
        e.name = name or '' # Full name (restored after the layout where it fits)
        if src is not None: src.outlets.append(e)
        if dst is not None: dst.inlets.append(e)
        edge_list.append(e)
    for n in node_list:
        n.inlets.sort(key=lambda e: e.dst_index)
        n.outlets.sort(key=lambda e: e.src_index)
        n.finalize()
    # Unconnected sections are drawn separately (units without connections
    # to other units are drawn together)
    sections = []
    singles = []
    seen = set()
    for n in node_list:
        if n in seen: continue
        section = []
        stack = [n]
        seen.add(n)
        while stack:
            m = stack.pop()
            section.append(m)
            for e in m.internal_inlets() + m.internal_outlets():
                other = e.src if e.dst is m else e.dst
                if other not in seen:
                    seen.add(other)
                    stack.append(other)
        if len(section) == 1:
            singles.extend(section)
        else:
            section.sort(key=lambda n: n.order)
            sections.append(section)
    if singles: sections.append(singles)
    diagrams = []
    tags = []
    for section in sections:
        members = set(section)
        section_edges = [e for e in edge_list if e.src in members or e.dst in members]
        layout = _Layout(section, section_edges)
        diagrams.append(layout.optimize())
        tags.append(layout.recycle_cells)
    diagram, recycles = _pack(diagrams, tags)
    # Restore full names that fit now that all sections are placed
    full = {e.label: (e.name, e.src is None) for e in edge_list
            if (e.src is None) != (e.dst is None) and e.name and e.label and e.name != e.label}
    diagram, shift = _restore_full_names(diagram, full)
    recycles = set([(x + shift, y) for x, y in recycles])
    if title:
        diagram = title + '\n\n' + diagram
        rows = title.count('\n') + 2
        recycles = set([(x, y + rows) for x, y in recycles])
    return (diagram, recycles) if return_recycles else diagram


def _restore_full_names(diagram, full):
    """
    Replace shortened feed and product labels with their full names where
    they fit in blank space: two spaces to anything on the same row and
    nothing right above or below the added letters. Labels at the edge of
    the diagram grow past it (feeds on the left edge shift the diagram).
    Return the diagram and the number of columns added on the left.
    """
    import re
    lines = [list(i) for i in diagram.split('\n')]
    if not lines: return diagram, 0
    shift = 0 # Columns added on the left
    W = max([len(i) for i in lines])
    for row in lines: row.extend([' '] * (W - len(row)))
    H = len(lines)
    def blank(y, x0, x1):
        if not (0 <= y < H): return True
        return all([lines[y][x] == ' ' for x in range(max(x0, 0), min(x1, W - 1) + 1)])
    for short, (name, feed) in full.items():
        extra = len(name) - len(short)
        pattern = re.compile('(?<![A-Za-z0-9_.])' + re.escape(short) + '(?![A-Za-z0-9_.])')
        done = False
        for y in range(H):
            line = ''.join(lines[y])
            for m in pattern.finditer(line):
                x0, x1 = m.start(), m.end() - 1
                if feed: # Grows to the left
                    a, b = x0 - extra, x0 - 1
                    if not blank(y, a - 2, b): continue
                    begin = a
                else: # Grows to the right
                    a, b = x1 + 1, x1 + extra
                    if not blank(y, a, b + 2): continue
                    begin = x0
                if not (blank(y - 1, a - 1, b + 1) and blank(y + 1, a - 1, b + 1)): continue
                if a < 0: # Shift the diagram to make room on the left
                    for row in lines: row[:0] = [' '] * -a
                    W -= a
                    shift -= a
                    begin = 0
                elif b > W - 1: # Make room on the right
                    for row in lines: row.extend([' '] * (b + 1 - W))
                    W = b + 1
                for i, c in enumerate(name): lines[y][begin + i] = c
                done = True
                break
            if done: break
    return '\n'.join([''.join(i).rstrip() for i in lines]), shift


def _distance_to_text(canvas, H, W):
    """
    Return the squared Euclidean distance from each cell to the nearest
    non-empty cell (rows count twice as much as columns because characters
    are about twice as tall as they are wide).
    """
    INF = float('inf')
    # Distances along columns
    g = [[INF] * W for _ in range(H)]
    for x in range(W):
        last = None
        for y in range(H):
            if canvas[y][x] != ' ': last = y
            if last is not None: g[y][x] = (2 * (y - last)) ** 2
        last = None
        for y in range(H - 1, -1, -1):
            if canvas[y][x] != ' ': last = y
            if last is not None: g[y][x] = min(g[y][x], (2 * (last - y)) ** 2)
    # Distances along rows (lower envelope of parabolas)
    D = [[INF] * W for _ in range(H)]
    for y in range(H):
        f = g[y]
        sites = [x for x in range(W) if f[x] < INF]
        if not sites: continue
        v = []
        z = []
        for q in sites:
            while v:
                p = v[-1]
                s = ((f[q] + q * q) - (f[p] + p * p)) / (2 * (q - p))
                if s <= z[-1]:
                    v.pop(); z.pop()
                else:
                    break
            if v:
                z.append(s)
            else:
                z.append(-INF)
            v.append(q)
        z.append(INF)
        k = 0
        row = D[y]
        for x in range(W):
            while z[k + 1] < x: k += 1
            p = v[k]
            row[x] = (x - p) ** 2 + f[p]
    return D


def _window_minimum(values, h, w):
    """Return the minimum of each h by w window (indexed by its top left cell)."""
    from collections import deque
    H = len(values)
    W = len(values[0]) if H else 0
    rows = []
    for row in values:
        out = []
        q = deque()
        for x in range(W):
            while q and row[q[-1]] >= row[x]: q.pop()
            q.append(x)
            if q[0] <= x - w: q.popleft()
            if x >= w - 1: out.append(row[q[0]])
        rows.append(out)
    result = [[0] * len(rows[0]) for _ in range(max(H - h + 1, 0))] if rows and rows[0] else []
    for x in range(len(rows[0]) if rows else 0):
        q = deque()
        for y in range(H):
            while q and rows[q[-1]][x] >= rows[y][x]: q.pop()
            q.append(y)
            if q[0] <= y - h: q.popleft()
            if y >= h - 1: result[y - h + 1][x] = rows[q[0]][x]
    return result


def _pack(diagrams, tags):
    """
    Place the largest diagram first and fit the others in its empty space
    (with a blank row above and below and two spaces on each side); diagrams
    that do not fit go below. Return the packed diagram and the tagged cells
    (e.g., of recycle lines) of all diagrams in place.
    """
    items = [(i.split('\n'), t) for i, t in zip(diagrams, tags) if i]
    if not items: return '', set()
    items.sort(key=lambda item: -len(item[0]) * max([len(i) for i in item[0]]))
    canvas = [list(i) for i in items[0][0]]
    placed = set(items[0][1])
    for block, block_tags in items[1:]:
        H = len(canvas)
        W = max([len(i) for i in canvas])
        for row in canvas: row.extend([' '] * (W - len(row)))
        h = len(block)
        w = max([len(i) for i in block])
        # Prefix sums of occupied cells
        S = [[0] * (W + 1) for _ in range(H + 1)]
        for y in range(H):
            row = canvas[y]
            Sy = S[y + 1]
            Sp = S[y]
            total = 0
            for x in range(W):
                total += row[x] != ' '
                Sy[x + 1] = Sp[x + 1] + total
        def empty(y0, x0, y1, x1): # Inclusive bounds clipped to the canvas
            y0 = max(y0, 0); x0 = max(x0, 0); y1 = min(y1, H - 1); x1 = min(x1, W - 1)
            if y0 > y1 or x0 > x1: return True
            return S[y1 + 1][x1 + 1] - S[y0][x1 + 1] - S[y1 + 1][x0] + S[y0][x0] == 0
        # Among the places that fit, use the one farthest from anything else
        distance = _distance_to_text(canvas, H, W)
        clearance = _window_minimum(distance, h, w)
        position = None
        best = -1
        for y in range(H - h + 1):
            for x in range(W - w + 1):
                if clearance[y][x] > best and empty(y - 1, x - 2, y + h, x + w + 1):
                    best = clearance[y][x]
                    position = (y, x)
        if position:
            y, x = position
            for i, line in enumerate(block):
                for j, c in enumerate(line):
                    if c != ' ': canvas[y + i][x + j] = c
        else:
            canvas.append([])
            y, x = len(canvas), 0
            canvas.extend([list(i) for i in block])
        placed.update([(x + j, y + i) for j, i in block_tags])
    return '\n'.join([''.join(i).rstrip() for i in canvas]), placed


# %% Plots of ASCII flowsheets (matplotlib is only imported when needed)

_DIRECTIONS = {'E': (1, 0), 'W': (-1, 0), 'N': (0, -1), 'S': (0, 1)}
_OPPOSITE = {'E': 'W', 'W': 'E', 'N': 'S', 'S': 'N'}
_TIPS = {'>': 'E', '<': 'W', '^': 'N', 'v': 'S'} # Direction each arrowhead points to
TEXT_GAP = 0.2 # Space between lines and the row of units (or labels) above or below them
UNIT_SIDE = 0.15 # How far lines go into the brackets of units on their side
LABEL_GAP = 0.15 # Space between lines and labels on their side


def _ascii_kinds(text):
    """
    Return the rows of an ASCII flowsheet (padded to the same width), the
    kind of each character ('unit', 'line', 'arrow', 'label', or 'empty'),
    and the units (label inside the brackets, first and last column, and row).
    """
    import re
    rows = text.split('\n')
    W = max([len(i) for i in rows], default=0)
    rows = [i.ljust(W) for i in rows]
    H = len(rows)
    kind = [[None] * W for i in range(H)]
    units = []
    for y, row in enumerate(rows):
        for m in re.finditer(r'\[[^\[\]]*\]', row):
            x0, x1 = m.start(), m.end() - 1
            units.append((m.group()[1:-1], x0, x1, y))
            for x in range(x0, x1 + 1): kind[y][x] = 'unit'
    def char(x, y):
        return rows[y][x] if 0 <= y < H and 0 <= x < W else ' '
    def word(c):
        return c.isalnum() or c in '_.'
    for y in range(H):
        for x in range(W):
            if kind[y][x]: continue
            c = rows[y][x]
            if c == ' ': kind[y][x] = 'empty'
            elif c in '-|+': kind[y][x] = 'line'
            elif c in '<>^': kind[y][x] = 'arrow'
            elif c == 'v' and not (word(char(x - 1, y)) or word(char(x + 1, y))): kind[y][x] = 'arrow'
            else: kind[y][x] = 'label'
    return rows, kind, units


def ascii_color(text, recycles=None, color='black', stream_color=None,
                unit_label_color=None, recycle_color='#f1777f', bracket_color=None,
                unit_color=None, background=None, title=None):
    """
    Return an ASCII flowsheet with colors for terminals (ANSI escape codes
    with 24-bit colors), as in `ascii_plot`. Underscores in labels are shown
    as spaces.

    Parameters
    ----------
    text : str
        ASCII flowsheet (e.g., from `ascii_flowsheet`).
    recycles : Collection[tuple[int, int]], optional
        Cells (column, row) of lines of recycle streams (e.g., from
        `ascii_flowsheet` with `return_recycles=True`), shown in
        `recycle_color`.
    color : str, optional
        Color of feed and product labels (and of lines and units if
        `stream_color` or `unit_label_color` are not given). Defaults to
        'black'.
    stream_color : str, optional
        Color of lines (streams). Defaults to `color`.
    unit_label_color : str, optional
        Color of units (labels in brackets). Defaults to `color`.
    recycle_color : str, optional
        Color of recycle streams. Defaults to '#f1777f' (as in graphviz
        diagrams).
    bracket_color : str, optional
        Color of the brackets of units (brackets with a transparent color, like
        'none', are shown as spaces). Defaults to `unit_label_color`.
    unit_color : str, optional
        Background color of units. Defaults to `background`.
    background : str, optional
        Background color of everything else (rows are padded to the same
        width). Defaults to no background.
    title : str, optional
        Title placed above the flowsheet (in `color`).

    """
    background = None
    from matplotlib.colors import to_rgb, to_rgba
    if stream_color is None: stream_color = color
    if unit_label_color is None: unit_label_color = color
    if bracket_color is None: bracket_color = unit_label_color
    if unit_color is None: unit_color = background
    hidden = to_rgba(bracket_color)[3] == 0 # Brackets are shown as spaces
    recycles = recycles or ()
    def code(color, background=None):
        code = ''
        if color is not None:
            r, g, b = [round(255 * i) for i in to_rgb(color)]
            code += f'\x1b[38;2;{r};{g};{b}m'
        if background is not None:
            r, g, b = [round(255 * i) for i in to_rgb(background)]
            code += f'\x1b[48;2;{r};{g};{b}m'
        return code
    codes = {'label': code(color, background), 'unit': code(unit_label_color, unit_color),
             'bracket': code(unit_label_color if hidden else bracket_color, unit_color),
             'line': code(stream_color, background), 'recycle': code(recycle_color, background),
             'empty': code(None, background)}
    reset = '\x1b[0m'
    if title: # Title (and a blank row) above the flowsheet
        text = title + '\n\n' + text
        offset = title.count('\n') + 2
        recycles = set([(x, y + offset) for x, y in recycles])
    rows, kind, units = _ascii_kinds(text)
    if title:
        for y in range(offset): kind[y] = ['empty' if c == ' ' else 'label' for c in rows[y]]
    H = len(rows)
    lines = []
    for y, row in enumerate(rows):
        if background is None: row = row.rstrip() # Otherwise, rows have the same width
        pieces = []
        current = None
        for x, c in enumerate(row):
            k = kind[y][x]
            if k == 'empty':
                key = None if background is None else 'empty'
            elif k in ('line', 'arrow'):
                if (x, y) in recycles:
                    # A vertical line crossing a recycle is not a recycle
                    crossing = c == '|' and 0 < x < len(row) - 1 and row[x - 1] in '-+' and row[x + 1] in '-+>'
                    above = y > 0 and (x, y - 1) in recycles
                    below = y + 1 < H and (x, y + 1) in recycles
                    key = 'line' if crossing and not (above or below) else 'recycle'
                else:
                    key = 'line'
            else:
                key = 'bracket' if k == 'unit' and c in '[]' else k
                if key == 'bracket' and hidden: c = ' '
                if k == 'label' and c == '_': c = ' '
            if key != current:
                if current is not None: pieces.append(reset)
                if key is not None: pieces.append(codes[key])
                current = key
            pieces.append(c)
        if current is not None: pieces.append(reset)
        lines.append(''.join(pieces))
    return '\n'.join(lines)


def ascii_shapes(text, recycles=None):
    """
    Return the shapes of an ASCII flowsheet: units, labels, lines, and
    junctions. Coordinates are in characters (x to the right and y down;
    the character at column i and row j spans [i, i + 1] and [j, j + 1]).

    Parameters
    ----------
    text : str
        ASCII flowsheet.
    recycles : Collection[tuple[int, int]], optional
        Cells (column, row) of lines of recycle streams (e.g., from
        `ascii_flowsheet` with `return_recycles=True`).

    Returns
    -------
    units : list[tuple[str, float, float, float, float]]
        Label (inside the brackets) and extent (left, right, top, bottom) of
        each unit, where lines end.
    labels : list[tuple[str, float, float]]
        Text and center (x, y) of each feed and product label.
    lines : list[tuple[list[tuple[float, float]], bool, bool]]
        Points of each line (corners and ends), whether it ends with an
        arrowhead (at its last point), and whether it is a recycle (most of
        its cells are cells of recycle lines).
    junctions : list[tuple[float, float]]
        Points where lines split or merge.

    """
    rows, kind, units = _ascii_kinds(text)
    H = len(rows)
    W = len(rows[0]) if rows else 0
    units = [(label, x0 + UNIT_SIDE, x1 + 1 - UNIT_SIDE, y - TEXT_GAP, y + 1 + TEXT_GAP)
             for label, x0, x1, y in units]
    def char(x, y):
        return rows[y][x] if 0 <= y < H and 0 <= x < W else ' '
    def kind_at(x, y):
        return kind[y][x] if 0 <= y < H and 0 <= x < W else 'empty'
    # Labels are runs of text on a row
    labels = []
    for y in range(H):
        x = 0
        while x < W:
            if kind[y][x] != 'label':
                x += 1
                continue
            a = x
            while x < W and kind[y][x] == 'label': x += 1
            labels.append((rows[y][a:x], (a + x) / 2, y + 0.5))
    # Directions each line or arrow connects to
    def line(x, y, chars):
        return kind_at(x, y) == 'line' and char(x, y) in chars
    def arrow(x, y, c):
        return kind_at(x, y) == 'arrow' and char(x, y) == c
    def crossing(x, y): # A vertical line crossing a horizontal one
        return (line(x, y, '|') and (line(x - 1, y, '-+') or arrow(x - 1, y, '<'))
                and (line(x + 1, y, '-+') or arrow(x + 1, y, '>')))
    def sides(x, y):
        c = char(x, y)
        k = kind[y][x]
        found = set()
        if k == 'arrow':
            found.add(_OPPOSITE[_TIPS[c]])
            return found
        if c in '-+':
            if line(x + 1, y, '-+') or arrow(x + 1, y, '>') or crossing(x + 1, y): found.add('E')
            if (line(x - 1, y, '-+') or arrow(x - 1, y, '<') or crossing(x - 1, y)
                or kind_at(x - 1, y) in ('unit', 'label')): found.add('W')
            if line(x, y - 1, '|+' if c == '-' else '|+-'): found.add('N')
            if line(x, y + 1, '|+' if c == '-' else '|+-'): found.add('S')
        elif c == '|':
            if (kind_at(x, y - 1) in ('unit', 'label') or line(x, y - 1, '|+-')
                or arrow(x, y - 1, '^')): found.add('N')
            if (kind_at(x, y + 1) in ('unit', 'label') or line(x, y + 1, '|+-')
                or arrow(x, y + 1, 'v')): found.add('S')
            if crossing(x, y): found.update(['E', 'W'])
        return found
    connections = {}
    for y in range(H):
        for x in range(W):
            if kind[y][x] in ('line', 'arrow'): connections[x, y] = sides(x, y)
    # Lines are made of segments from the center of each character to its sides
    points = {}
    graph = {}
    tips = set()
    junctions = []
    def add(a, b):
        graph.setdefault(a, []).append(b)
        graph.setdefault(b, []).append(a)
    def side_point(x, y, d):
        dx, dy = _DIRECTIONS[d]
        nx, ny = x + dx, y + dy
        k = kind_at(nx, ny)
        if k in ('line', 'arrow'): # Shared with the next character
            if _OPPOSITE[d] not in connections.get((nx, ny), ()): return None
            key = ('side', min(x, nx), min(y, ny), dx == 0)
            point = (x + 0.5 + dx / 2, y + 0.5 + dy / 2)
        elif k == 'unit': # Up to the brackets (or the label)
            key = ('unit', x, y, d)
            if dx: point = (x + 0.5 + dx * (0.5 + UNIT_SIDE), y + 0.5)
            else: point = (x + 0.5, y + 0.5 + dy * (0.5 - TEXT_GAP))
        elif k == 'label': # Close to the text
            key = ('label', x, y, d)
            if dx: point = (x + 0.5 + dx * (0.5 - LABEL_GAP), y + 0.5)
            else: point = (x + 0.5, y + 0.5 + dy * (0.5 - TEXT_GAP))
        else:
            return None
        points[key] = point
        return key
    for (x, y), found in connections.items():
        c = char(x, y)
        if crossing(x, y): # Lines go straight through crossings
            centers = {'E': ('h', x, y), 'W': ('h', x, y), 'N': ('v', x, y), 'S': ('v', x, y)}
        else:
            centers = {d: ('c', x, y) for d in 'EWNS'}
        for key in dict.fromkeys(centers.values()): points[key] = (x + 0.5, y + 0.5)
        for d in 'ESWN':
            if d not in found: continue
            key = side_point(x, y, d)
            if key is not None: add(centers[d], key)
        if kind[y][x] == 'arrow':
            key = side_point(x, y, _TIPS[c])
            if key is None: # Nothing in front of the arrow
                dx, dy = _DIRECTIONS[_TIPS[c]]
                key = ('tip', x, y)
                points[key] = (x + 0.5 + dx / 2, y + 0.5 + dy / 2)
            add(centers['E'], key)
            tips.add(key)
        elif c == '+' and len(found) > 2:
            junctions.append((x + 0.5, y + 0.5))
    # Join segments into lines (lines end at junctions, arrowheads, units, and labels)
    used = set()
    lines = []
    def walk(start, nxt):
        path = [start, nxt]
        used.add(frozenset((start, nxt)))
        while len(graph[path[-1]]) == 2:
            a, b = graph[path[-1]]
            following = b if a == path[-2] else a
            edge = frozenset((path[-1], following))
            if edge in used: break
            used.add(edge)
            path.append(following)
        return path
    starts = [i for i in graph if len(graph[i]) != 2] + list(graph)
    for start in starts:
        for nxt in graph[start]:
            if frozenset((start, nxt)) in used: continue
            path = walk(start, nxt)
            if path[0] in tips: path.reverse()
            arrowhead = path[-1] in tips
            cells = [(i[1], i[2]) for i in path if i[0] in ('c', 'h', 'v')]
            recycle = bool(recycles and cells and 2 * len([i for i in cells if i in recycles]) > len(cells))
            coordinates = [points[i] for i in path]
            # Keep only corners and ends
            simple = [coordinates[0]]
            for i in range(1, len(coordinates) - 1):
                (x0, y0), (x1, y1), (x2, y2) = simple[-1], coordinates[i], coordinates[i + 1]
                if (x1 - x0) * (y2 - y1) != (y1 - y0) * (x2 - x1): simple.append(coordinates[i])
            simple.append(coordinates[-1])
            lines.append((simple, arrowhead, recycle))
    return units, labels, lines, junctions


def ascii_plot(text, title=None, ax=None, width=0.09, color='black', background='white',
               dpi=300, stream_color=None, unit_label_color=None, recycles=None,
               recycle_color='#f1777f', unit_periphery_color=None, unit_color=None):
    """
    Plot an ASCII flowsheet with matplotlib (without axes): units are drawn
    as boxes (in place of brackets) and feeds and products as text,
    and lines ('-', '|', '+', and arrowheads) as actual lines from unit to
    unit. Junctions are drawn as dots and where lines cross, the horizontal
    line hops over the vertical one with a semicircle. Underscores in labels
    are drawn as spaces. Recycle streams can be drawn in another color.

    Parameters
    ----------
    text : str
        ASCII flowsheet (e.g., from `ascii_flowsheet`).
    title : str, optional
        Title of the plot.
    ax : matplotlib.axes.Axes, optional
        Axes to plot on. Defaults to the axes of a new figure sized so that
        each character is `width` inches wide.
    width : float, optional
        Width of each character in inches for new figures. Defaults to 0.09.
    color : str, optional
        Color of feed and product labels and the title (and of lines and
        units if `stream_color` or `unit_label_color` are not given).
        Defaults to 'black'.
    background : str, optional
        Background color. Defaults to 'white'.
    dpi : float, optional
        Resolution of new figures in dots per inch. Defaults to 300.
    stream_color : str, optional
        Color of lines (streams), arrowheads, and junctions. Defaults to
        `color`.
    unit_label_color : str, optional
        Color of unit labels. Defaults to `color`.
    recycles : Collection[tuple[int, int]], optional
        Cells (column, row) of lines of recycle streams (e.g., from
        `ascii_flowsheet` with `return_recycles=True`), drawn in
        `recycle_color`.
    recycle_color : str, optional
        Color of recycle streams. Defaults to '#f1777f' (as in graphviz
        diagrams).
    unit_periphery_color : str, optional
        Color of the edges of unit boxes ('none' for no edges). Defaults to
        `unit_label_color`.
    unit_color : str, optional
        Color inside unit boxes (where lines end). Defaults to no color.

    Returns
    -------
    matplotlib.figure.Figure

    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.patches import Polygon, Circle, Rectangle
    if stream_color is None: stream_color = color
    if unit_label_color is None: unit_label_color = color
    if unit_periphery_color is None: unit_periphery_color = unit_label_color
    if unit_color is None: unit_color = 'none'
    units, labels, lines, junctions = ascii_shapes(text, recycles)
    rows = text.split('\n')
    W = max([len(i) for i in rows], default=0)
    H = len(rows)
    rh = 2 # Height of characters relative to their width
    if ax is None:
        height = max(H, 1) * width * rh
        room = 0.4 if title else 0 # Inches for the title
        fig, ax = plt.subplots(figsize=(max(W, 1) * width, height + room), dpi=dpi)
        fig.subplots_adjust(left=0, right=1, bottom=0, top=height / (height + room))
    else:
        fig = ax.figure
    ax.set_xlim(-0.5, W + 0.5)
    ax.set_ylim(-(H + 0.5) * rh, 0.5 * rh)
    ax.set_aspect('equal')
    ax.axis('off')
    fig.patch.set_facecolor(background)
    ax.set_facecolor(background)
    if title: ax.set_title(title, color=color)
    ax.apply_aspect()
    (x0, _), (x1, _) = ax.transData.transform([(0, 0), (1, 0)])
    fontsize = (x1 - x0) * 72 / fig.dpi / 0.6 # Monospace characters are about 0.6 em wide
    def xy(point): return (point[0], -point[1] * rh)
    def write(text, left, y, color):
        # Each character is centered on its column (so that text lines up
        # with lines regardless of how fonts are rendered); underscores are
        # drawn as spaces
        for i, c in enumerate(text):
            if c in ' _': continue
            ax.text(left + i + 0.5, -y * rh, c, ha='center', va='center_baseline',
                    fontsize=fontsize, family='monospace', color=color)
    from math import sin, cos, pi
    head = 0.7 # Length of arrowheads
    hop = 0.45 # Radius of semicircles where lines cross
    arc = [pi * i / 8 for i in range(9)]
    lines = [([xy(i) for i in points], arrowhead, recycle) for points, arrowhead, recycle in lines]
    vertical = []
    for k, (points, *_) in enumerate(lines):
        for (xa, ya), (xb, yb) in zip(points, points[1:]):
            if xa == xb and ya != yb: vertical.append((xa, min(ya, yb), max(ya, yb), k))
    segments = []
    colors = []
    for k, (points, arrowhead, recycle) in enumerate(lines):
        line_color = recycle_color if recycle else stream_color
        # Horizontal lines hop over the lines they cross (with a semicircle)
        hopped = [points[0]]
        for (xa, ya), (xb, yb) in zip(points, points[1:]):
            if ya == yb:
                s = 1 if xb > xa else -1
                lo, hi = min(xa, xb), max(xa, xb)
                crossings = sorted([x for x, y0, y1, j in vertical
                                    if j != k and lo + hop < x < hi - hop and y0 < ya < y1],
                                   key=lambda x: s * x)
                for xc in crossings:
                    hopped.extend([(xc - s * hop * cos(t), ya + hop * sin(t)) for t in arc])
            hopped.append((xb, yb))
        points = hopped
        if arrowhead:
            (xa, ya), (xb, yb) = points[-2], points[-1]
            length = abs(xb - xa) + abs(yb - ya)
            ux, uy = (xb - xa) / length, (yb - ya) / length
            base = (xb - ux * head, yb - uy * head)
            half = head * 0.4
            ax.add_patch(Polygon([(xb, yb), (base[0] - uy * half, base[1] + ux * half),
                                  (base[0] + uy * half, base[1] - ux * half)],
                                 closed=True, facecolor=line_color, edgecolor=line_color,
                                 linewidth=0.5))
            points[-1] = base
        segments.append(points)
        colors.append(line_color)
    ax.add_collection(LineCollection(segments, colors=colors, linewidths=1.2,
                                     capstyle='projecting', joinstyle='miter'))
    for x, y in junctions:
        ax.add_patch(Circle(xy((x, y)), 0.3, facecolor=stream_color, edgecolor=stream_color))
    for label, left, right, top, bottom in units:
        # Boxes in place of brackets (where lines end)
        (l, t), (r, b) = xy((left, top)), xy((right, bottom))
        ax.add_patch(Rectangle((l, b), r - l, t - b, facecolor=unit_color,
                               edgecolor=unit_periphery_color, linewidth=1.2,
                               zorder=0.5)) # Behind lines and text
        write(label, left - UNIT_SIDE + 1, (top + bottom) / 2, unit_label_color)
    for label, x, y in labels:
        write(label, x - len(label) / 2, y, color)
    return fig


# %% Interface with biosteam objects (biosteam is only imported when needed,
#    so that the layout engine above can be used without biosteam)

def _stream_label(stream):
    if not stream: return ''
    return stream.ID or ''


def _edges_from_connections(connections, units):
    import biosteam as bst
    show_all = bst.preferences.show_all_streams
    edges = []
    for source, source_index, stream, sink_index, sink in connections:
        has_source = source in units
        has_sink = sink in units
        if not (has_source or has_sink): continue
        if (has_source != has_sink and not show_all
            and stream and stream.isempty()): continue
        edges.append((
            source if has_source else None, source_index,
            _stream_label(stream),
            sink_index, sink if has_sink else None,
        ))
    return edges

def ascii_from_units(units, streams=None, title=None, unit_label_length=10, stream_label_length=8,
                     return_recycles=False):
    """Return an ASCII diagram of the given units."""
    from biosteam.digraph.digraph import get_all_connections
    from biosteam.utils.piping import ignore_docking_warnings
    units = list(dict.fromkeys(units))
    if streams is None:
        streams = []
        stream_set = set()
        for u in units:
            for s in u._ins + u._outs:
                if s in stream_set: continue
                streams.append(s)
                stream_set.add(s)
    unit_set = set(units)
    connections = ignore_docking_warnings(get_all_connections)(streams)
    nodes = [(u, u.ID) for u in units]
    edges = _edges_from_connections(connections, unit_set)
    return ascii_flowsheet(nodes, edges, title, stream_label_length, unit_label_length,
                           return_recycles)

def ascii_surface(path, title=None, unit_label_length=10, stream_label_length=8,
                  return_recycles=False):
    """Return an ASCII diagram where subsystems are drawn as single units."""
    import biosteam as bst
    from biosteam.digraph.digraph import extend_surface_units, has_path
    from biosteam.utils.piping import ignore_docking_warnings
    surface_units = []
    old_unit_connections = set()
    isa = isinstance
    Unit = bst.Unit
    done = set()
    @ignore_docking_warnings
    def extend(i):
        extend_surface_units(i.ID, i.streams, i.units,
                             surface_units, old_unit_connections)
    for i in path:
        if i in done: continue
        done.add(i)
        if isa(i, Unit):
            surface_units.append(i)
        elif has_path(i):
            extend(i)
    try:
        return ascii_from_units(surface_units, title=title,
                                unit_label_length=unit_label_length,
                                stream_label_length=stream_label_length,
                                return_recycles=return_recycles)
    finally:
        for u, ins, outs in old_unit_connections:
            u._ins[:] = ins
            u._outs[:] = outs

def ascii_minimal(ID, units, streams, title=None, stream_label_length=8, unit_label_length=10,
                  return_recycles=False):
    """Return an ASCII diagram of the system as a single unit."""
    import biosteam as bst
    from biosteam.digraph.digraph import get_section_inlets_and_outlets
    ins, outs = get_section_inlets_and_outlets(set(units), streams)
    show_all = bst.preferences.show_all_streams
    if not show_all:
        ins = [i for i in ins if not i.isempty()]
        outs = [i for i in outs if not i.isempty()]
    key = object()
    nodes = [(key, ID or 'system')]
    edges = [(None, 0, _stream_label(s), i, key) for i, s in enumerate(ins)]
    edges += [(key, i, _stream_label(s), 0, None) for i, s in enumerate(outs)]
    return ascii_flowsheet(nodes, edges, title, stream_label_length, unit_label_length,
                           return_recycles)
