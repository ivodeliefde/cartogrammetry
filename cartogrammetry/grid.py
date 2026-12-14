#!/usr/bin/env python3

"""Module for tile grid maps: every region gets one equal cell of a square or hexagon grid.

**Methodology**

1. The cell size is chosen so that about as many cell centres fall inside the outline of the map as
   there are regions. The grid then keeps the outline of the map. When the map has separate parts
   (islands, or Alaska next to the lower 48 states), only the part that holds the most regions is
   used, so a large but nearly empty part doesn't make the cells too small. Narrow water, up to
   about half a cell wide, is closed first, so islands just off the coast count as part of the
   mainland. Regions in the other parts get the free cells nearest to them.
2. Each region is assigned to one cell, so that the sum of the squared distances between each
   region's centroid and its cell is as small as possible. No two regions share a cell. Cells
   outside the outline cost extra, so the grid fills the outline before it spills over: crowded
   areas push their regions a little toward emptier ones instead of leaving holes. Because the
   distances are squared, many small moves are cheaper than a few long ones, so regions keep
   their relative positions. This only applies to the regions in the main part: regions elsewhere
   (Alaska, Hawaii, islands) just take the free cells nearest to them. Neighbours on the map are not
   guaranteed to touch on the grid.

The assignment is a linear program. Its constraint matrix is totally unimodular, so the LP solution
is already whole: every region gets exactly one cell without an integer solve. Each region only
considers its nearest cells, which keeps the problem small for large maps.
"""
import logging
import math

import numpy as np
import pulp as p
import shapely

TILES = ("square", "hexagon")


def grid_centres(bounds, cell: float, tile: str) -> np.ndarray:
    """Centres of a grid of cells covering bounds, with one extra ring of cells around it.

    Square cells have sides of length cell. Hexagons are pointy-top with a width of cell; every
    other row is shifted by half a cell.

    :param bounds: (minx, miny, maxx, maxy)
    :return: Array of shape (n, 2) with the x and y of each cell centre.
    """
    if tile not in TILES:
        raise ValueError(f"Unknown tile {tile!r}, use 'square' or 'hexagon'.")
    minx, miny, maxx, maxy = bounds
    row_step = cell if tile == "square" else cell * math.sqrt(3) / 2
    xs = np.arange(minx - cell, maxx + 2 * cell, cell)
    ys = np.arange(miny - row_step, maxy + 2 * row_step, row_step)
    centres = []
    for r, y in enumerate(ys):
        shift = cell / 2 if tile == "hexagon" and r % 2 else 0.0
        centres.extend((x + shift, y) for x in xs)
    return np.array(centres, dtype=float)


def cell_polygon(x: float, y: float, cell: float, tile: str) -> shapely.Polygon:
    """The polygon of one cell: a square with side cell, or a pointy-top hexagon with width cell."""
    if tile == "square":
        h = cell / 2
        return shapely.box(x - h, y - h, x + h, y + h)
    return hexagon(x, y, cell / 2)


def hexagon(x: float, y: float, apothem: float) -> shapely.Polygon:
    """A pointy-top regular hexagon centred on (x, y).

    :param apothem: Distance from the centre to the middle of each edge (half the width).
    """
    radius = apothem * 2 / math.sqrt(3)
    angles = [math.radians(30 + 60 * k) for k in range(6)]
    return shapely.Polygon([(x + radius * math.cos(a), y + radius * math.sin(a)) for a in angles])


def close_gaps(outline, n: int):
    """The outline with narrow gaps (up to about half a cell for n regions) filled in."""
    d = math.sqrt(outline.area / n) / 4
    closed = shapely.make_valid(outline.buffer(d, quad_segs=4).buffer(-d, quad_segs=4))
    return closed if not closed.is_empty else outline


def main_part(outline, points: np.ndarray):
    """The part of the outline that holds the most points, and how many it holds.

    :param outline: (Multi)polygon of the whole map.
    :param points: Array of shape (n, 2): one point inside each region.
    """
    parts = list(getattr(outline, "geoms", [outline]))
    counts = [int(shapely.contains_xy(part, points[:, 0], points[:, 1]).sum()) for part in parts]
    best = int(np.argmax(counts))
    if counts[best] == 0:
        return outline, len(points)
    return parts[best], counts[best]


def cell_size(outline, n: int, tile: str) -> float:
    """The largest cell size for which at least n cell centres fall inside the outline.

    :param outline: (Multi)polygon to fill, for example from main_part.
    :param n: Number of regions it should hold.
    """
    bounds = outline.bounds

    def inside(cell):
        centres = grid_centres(bounds, cell, tile)
        return int(shapely.contains_xy(outline, centres[:, 0], centres[:, 1]).sum())

    # one cell per region if the outline were filled exactly
    hi = 2 * math.sqrt(outline.area / n)
    lo = hi / 2
    while inside(lo) < n and lo > hi * 1e-3:
        lo /= 2
    if inside(lo) < n:
        # very thin outlines: fall back to an even split of the area
        return math.sqrt(outline.area / n)
    for _ in range(40):
        mid = (lo + hi) / 2
        if inside(mid) >= n:
            lo = mid
        else:
            hi = mid
    return lo


def assign(
    points: np.ndarray,
    centres: np.ndarray,
    outside=None,
    time_limit: int = 60,
    candidates: int = 100,
    msg: bool = False,
):
    """Assign each point to its own cell, with the smallest sum of squared distances.

    :param points: Array of shape (n, 2): one point per region.
    :param centres: Array of shape (m, 2): cell centres, m >= n.
    :param outside: Optional boolean array of shape (n, m), or (m,) for all points: the cells that
        point should avoid. Using one costs as much as moving a region across the whole grid, so they
        are only used when needed.
    :param candidates: Number of nearest cells each point may use. Doubled until a solution exists.
    :return: Array with the index of the cell for each point.
    """
    n, m = len(points), len(centres)
    if m < n:
        raise ValueError(f"{n} regions don't fit in {m} cells.")
    d2 = ((points[:, None, :] - centres[None, :, :]) ** 2).sum(axis=2)
    if outside is not None:
        span = centres.max(axis=0) - centres.min(axis=0)
        avoid = np.broadcast_to(np.asarray(outside, dtype=bool), d2.shape)
        d2 = d2 + np.where(avoid, float((span ** 2).sum()), 0.0)
    # scale the costs so the solver works with numbers around 1
    scale = float(np.median(d2.min(axis=1))) or 1.0
    k = min(m, candidates)
    while True:
        nearest = np.argsort(d2, axis=1)[:, :k]
        problem = p.LpProblem("tile_grid", p.LpMinimize)
        x = {}
        for i in range(n):
            for c in nearest[i]:
                x[i, int(c)] = problem.add_variable(f"a_{i}_{int(c)}", lowBound=0, upBound=1)
        problem += p.lpSum(float(d2[i, c]) / scale * v for (i, c), v in x.items())
        by_cell = {}
        for (i, c), v in x.items():
            by_cell.setdefault(c, []).append(v)
        for i in range(n):
            problem += p.lpSum(x[i, int(c)] for c in nearest[i]) == 1
        for vs in by_cell.values():
            if len(vs) > 1:
                problem += p.lpSum(vs) <= 1
        result = problem.solve(p.HiGHS(msg=msg, timeLimit=time_limit))
        if result.status == p.LpSolveStatus.Optimal:
            break
        if k == m:
            raise RuntimeError(f"No tile assignment found within time_limit={time_limit} seconds.")
        logging.debug(f"tile grid: no assignment with {k} candidate cells, trying {min(m, 2 * k)}")
        k = min(m, 2 * k)

    cells = np.full(n, -1)
    for (i, c), v in x.items():
        if v.varValue is not None and v.varValue > 0.5:
            cells[i] = c
    if (cells < 0).any() or len(set(cells)) != n:
        raise RuntimeError("The tile assignment is not one cell per region.")
    return cells
