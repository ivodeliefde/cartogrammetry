#!/usr/bin/env python3

"""Module for solving the location of a blocks or circles in cartogram using linear programming.

"""
import itertools
import logging
import math
import warnings
import geopandas as gpd
import pulp as p
import shapely

# Directions (in degrees) along which two shapes can be kept apart. Two shapes with the same
# orientation don't overlap when they are far enough apart along one of their edge normals:
# x or y for squares, and 0, 60 or 120 degrees for pointy-top hexagons.
DIRECTIONS = {"square": (0.0, 90.0), "hexagon": (0.0, 60.0, 120.0)}
# Half the width and half the height of each shape, as a multiple of geom_size.
EXTENTS = {"square": (1.0, 1.0), "hexagon": (1.0, 2 / math.sqrt(3))}


class Solver:
    """Linear Programming Solver for creating cartograms.

    This class solves the location of geometries in a GeoDataFrame, in order to create a cartogram. The methodology is derived from the article 'Computing stable Demers cartograms' by Nickel et al. (2019).


**Methodology**

For each combination of neighboring geometries we create 2 additional variables:

    - h(i,j) = The non-negative horizontal distance between two squares
    - v(i,j) = The non-negative vertical distance between two squares

The distance between two squares is calculated as the sum of the width of both squares divided by 2.

The objective is to minimize the sum of the variables h(i,j) en v(i,j). These are all the horizontal and vertical distances between geometries.

The following constraints are added:

    1. The horizontal distance is greater than or equal to the smallest possible width between the two centerpoints (p_i and p_j) plus a gap if they are not adjacent.

        x_j - x_i >= (w_j + w_i) / 2 + gap

        where gap = 0 if p_i and p_j are adjacent along the x axis
    2. The vertical distance is greater than or equal to the smallest possible height between the two centerpoints (p_i and p_j) plus a gap if they are not adjacent.

        y_j - y_i >= (w_j + w_i) / 2 + gap

        where gap = 0 if i and j are adjacent along the y axis
    3. The horizontal distance between p_i and p_j is greater than or equal to the distance between x_i and x_j minus the width of both geometries.

        h(i,j) >= max(x_j - x_i - w(i,j), x_i - x_j - w(i,j))

    4. The vertical distance between p_i and p_j is greater than or equal to the distance between y_i and y_j minus the width of both geometries.

        v(i,j) >= max(y_j - y_i - w(i,j), y_i - y_j - w(i,j))

There are 5 modes implemented. Mode 5 is the default; modes 1 to 4 are deprecated:

    - Mode 1: For any combination of p_i and p_j either constraint 1 or 2 must apply. Which one is used depends on which axis has the greatest range. E.g. if x_j - x_i > y_j - y_i, then constraints 1 applies and p_i and p_j are considered horizontally adjacent.
    - Mode 2: A variable S is created with a value between 0 and 1 to determine the most optimal horizontal or vertical position for adjacent geometries. The result is allowed to have overlapping geometries.
    - Mode 3: Similar to mode 2, but user an integer variable (MIP) instead of a float. This reduces overlap but takes more time to solve.
    - Mode 4: Similar to mode 2, but after the initial solved result the variable S is rounded and added to the problem as a constant.
    - Mode 5: Like mode 1, but only for neighbours (pairs that touch on the map or share a Delaunay edge). Other pairs are only kept apart when the solution makes them overlap; the problem is then solved again. Tightest packing and fast. With search_rounds > 0, a local search tries the other separation axes for each neighbouring pair and keeps the changes that lower the objective.

Mode 5 also packs hexagons (shape="hexagon"). Squares are kept apart along x or y; pointy-top hexagons along one of their three edge normals, at 0, 60 or 120 degrees. For each direction u the distance between p_i and p_j is u . (p_j - p_i), and constraints 1 to 4 apply to it in the same way.


    :param gdf: Geodataframe to optimize.
    :param gap_size: The minimum length in meters between non-adjacent geometries.
    :param time_limit: The maximum time allowed to find a solution. If exceeded the best solution at that time is returned.
    :param mode: Mode 5 (default): neighbours only, quick and the tightest packing. Modes 1 to 4 are deprecated: 1: quick but suboptimal, 2: quick, but shapes may overlap, 3: no overlap, but slow, 4: mode 2 with rounded directions.
    :param solve_msg: Boolean value for displaying solver logging.
    :param shape: "square" (default, also used for circles) or "hexagon". Mode 5 only.
    """

    def __init__(
        self,
        gdf: gpd.GeoDataFrame,
        gap_size: float = 0.0,
        time_limit: int = 300,
        mode: int = 5,
        solve_msg: bool = True,
        compactness: float = 0.0,
        anchor: float = 0.0,
        search_rounds: int = 0,
        shape: str = "square",
    ) -> None:
        """

        :param gdf:
        :param gap_size:
        :param time_limit:
        :param mode:
        :param solve_msg:
        :param compactness: Weight of the layout width and height in the objective. 0 disables it.
        :param anchor: Weight of the pull toward each shape's position on the map. 0 disables it.
        :param search_rounds: Mode 5 only. Rounds of local search that try the other separation axes for
            each neighbouring pair. Tighter packing, but each round solves the problem once per pair.
        :param shape: "square" (default, also used for circles) or "hexagon". Mode 5 only.
        """
        if shape not in DIRECTIONS:
            raise ValueError(f"Unknown shape {shape!r}, use 'square' or 'hexagon'.")
        if shape != "square" and mode != 5:
            raise ValueError(f"shape={shape!r} needs mode 5.")

        self.gdf = gdf.copy()
        self.problem = p.LpProblem("Problem", p.LpMinimize)
        self.gap_size = gap_size
        self.compactness = compactness
        self.anchor = anchor
        self.search_rounds = search_rounds
        self.time_limit = time_limit
        self.mode = mode
        self.solve_msg = solve_msg
        self.shape = shape
        # unit vectors; rounded so 90 degrees is exactly (0, 1)
        self.directions = [
            (round(math.cos(math.radians(a)), 12), round(math.sin(math.radians(a)), 12))
            for a in DIRECTIONS[shape]
        ]
        self.extent = EXTENTS[shape]

        self._coord_dict = {}
        self._distances = []
        logging.debug("Initialized Solver")
        logging.debug("Parameters")
        logging.debug(f"gdf: {type(self.gdf)} with shape {self.gdf.shape}")

    def run(self) -> None:
        """Methode to run all required steps to find the optimal centerpoint locations for each geometry in a cartogram.

        """
        logging.debug("method run called")
        if self.mode in (1, 2, 3, 4):
            warnings.warn(
                f"Mode {self.mode} is deprecated and will be removed; mode 5 (the default) packs tighter and is faster.",
                DeprecationWarning,
                stacklevel=2,
            )
        if self.mode == 5:
            self.search_m5()
            return
        self.add_coord_variables()
        if self.mode == 1:
            self.add_adjacent_variables_constraints_m1()
        elif self.mode == 2:
            self.add_adjacent_variables_constraints_m23()
        elif self.mode == 3:
            self.add_adjacent_variables_constraints_m23(mip=True)
        elif self.mode == 4:
            self.add_adjacent_variables_constraints_m23()
            s_dict = self.solve()

            # Second iteration with rounded S values as constants
            self._coord_dict = {}
            self._distances = []
            self.problem = p.LpProblem("Problem", p.LpMinimize)
            self.add_coord_variables()
            self.add_adjacent_variables_constraints_m4(s_dict)
        else:
            raise ValueError(f"Unknown mode {self.mode}, use 1, 2, 3, 4 or 5.")

        self.solve()

    def add_coord_variables(self) -> None:
        """Method to create LP variables for each coordinate.

For each geometry in the GeoDataFrame we create 2 variables:

    - X coordinate of centerpoint
    - Y coordinate of centerpoint

        """
        logging.debug("method add_coord_variables called")
        self.gdf["_x"] = 0.0
        self.gdf["_y"] = 0.0
        for i in range(self.gdf.shape[0]):
            self._coord_dict[i] = {}
            self._coord_dict[i]["x"] = self.problem.add_variable(f"x_{i}")
            self._coord_dict[i]["y"] = self.problem.add_variable(f"y_{i}")

            self.problem += self._coord_dict[i]["x"] >= 0
            self.problem += self._coord_dict[i]["y"] >= 0

    def _objective(self):
        """Distances between pairs, plus a penalty on the layout's width and height."""
        terms = list(self._distances)
        if self.anchor > 0:
            # Pull each shape toward its position on the map: |x_i - x0_i| + |y_i - y0_i|.
            for i in range(self.gdf.shape[0]):
                pt = self.gdf.at[i, "geometry"]
                for c, c0 in (("x", float(pt.x)), ("y", float(pt.y))):
                    d = self.problem.add_variable(f"a{c}_{i}_0", lowBound=0)
                    self.problem += d >= self._coord_dict[i][c] - c0
                    self.problem += d >= c0 - self._coord_dict[i][c]
                    terms.append(self.anchor * d)
        if self.compactness > 0:
            width = self.problem.add_variable("W", lowBound=0)
            height = self.problem.add_variable("H", lowBound=0)
            for i in range(self.gdf.shape[0]):
                r = float(self.gdf.at[i, "geom_size"])
                self.problem += self._coord_dict[i]["x"] + r * self.extent[0] <= width
                self.problem += self._coord_dict[i]["y"] + r * self.extent[1] <= height
            terms.append(self.compactness * (width + height))
        return p.lpSum(terms)

    def _pairs(self):
        """All unique pairs of geometry positions (i, j) with i < j."""
        return itertools.combinations(range(self.gdf.shape[0]), 2)

    def _is_neighbor(self, i: int, j: int) -> bool:
        """Whether geometry j is listed as a neighbor of geometry i."""
        return str(j) in self.gdf.at[i, "_neighbors"].split(",")

    def add_adjacent_variables_constraints_m1(self) -> None:
        """Method to create LP variables for each pair of adjacent geometries (using mode 1).

        """
        logging.debug("method add_adjacent_variables_constraints_m1 called")
        for i, j in self._pairs():
            # Create the variables for the optimal horizontal en vertical length between p_i en p_j
            h = self.problem.add_variable(f"h_{i}_{j}")
            v = self.problem.add_variable(f"v_{i}_{j}")
            self.problem += h >= 0
            self.problem += v >= 0
            self._distances.append(h)
            self._distances.append(v)

            # Calculate the minimum length between i en j based on their width
            w = float(self.gdf.at[i, "geom_size"] + self.gdf.at[j, "geom_size"])

            # Check whether the neighbors should be connected horizontally or vertically.
            geom_dist_x = self.gdf.at[j, "geometry"].x - self.gdf.at[i, "geometry"].x
            geom_dist_y = self.gdf.at[j, "geometry"].y - self.gdf.at[i, "geometry"].y

            # Depending on whether x_i - x_j yields a positive or negative result we decide the order
            # in which they are presented in the constraints.
            if geom_dist_x > 0:
                if abs(geom_dist_x) > abs(geom_dist_y):
                    # Add constraint 1
                    self.problem += (
                        self._coord_dict[j]["x"] - self._coord_dict[i]["x"] >= w
                    )
                # Add constraint 3
                self.problem += (
                    h >= self._coord_dict[j]["x"] - self._coord_dict[i]["x"] - w
                )
            else:
                if abs(geom_dist_x) > abs(geom_dist_y):
                    # Add constraint 1
                    self.problem += (
                        self._coord_dict[i]["x"] - self._coord_dict[j]["x"] >= w
                    )
                # Add constraint 3
                self.problem += (
                    h >= self._coord_dict[i]["x"] - self._coord_dict[j]["x"] - w
                )

            # Depending on whether y_i - y_j yields a positive or negative result we decide the order
            # in which they are presented in the constraints.
            if geom_dist_y > 0:
                if not abs(geom_dist_x) > abs(geom_dist_y):
                    # Add constraint 2
                    self.problem += (
                        self._coord_dict[j]["y"] - self._coord_dict[i]["y"] >= w
                    )
                # Add constraint 4
                self.problem += (
                    v >= self._coord_dict[j]["y"] - self._coord_dict[i]["y"] - w
                )
            else:
                if not abs(geom_dist_x) > abs(geom_dist_y):
                    # Add constraint 2
                    self.problem += (
                        self._coord_dict[i]["y"] - self._coord_dict[j]["y"] >= w
                    )
                # Add constraint 4
                self.problem += (
                    v >= self._coord_dict[i]["y"] - self._coord_dict[j]["y"] - w
                )

        # Define the objective
        self.problem += self._objective()

    def add_adjacent_variables_constraints_m23(self, mip: bool = False) -> None:
        """Method to create LP variables for each pair of adjacent geometries (using mode 2 or mode 3).

        """
        logging.debug("method add_adjacent_variables_constraints_m23 called")
        for i, j in self._pairs():
            # Create the variables for the optimal horizontal en vertical length between p_i en p_j
            h = self.problem.add_variable(f"h_{i}_{j}")
            v = self.problem.add_variable(f"v_{i}_{j}")
            self.problem += h >= 0
            self.problem += v >= 0

            # Calculate the minimum length between i en j based on their width
            w = float(self.gdf.at[i, "geom_size"] + self.gdf.at[j, "geom_size"])

            # Add a gap if they are non-adjacent
            if self._is_neighbor(i, j):
                gap = 0
                self._distances.append(h)
                self._distances.append(v)
            else:
                gap = self.gap_size

            # Create the variable s_ to determine horizontal or vertical adjacency in the cartogram.
            cat = "Integer" if mip else "Continuous"
            s_ = self.problem.add_variable(f"s_{i}_{j}", cat=cat)
            size = float(w + gap)
            s = size * s_
            one_minus_s = size - size * s_
            self.problem += s_ >= 0
            self.problem += s_ <= 1
            self.problem += s + one_minus_s <= w + gap
            self.problem += s + one_minus_s >= w + gap

            # Check the distance between j en i to determine in which order to place the coordinates
            geom_dist_x = self.gdf.at[j, "geometry"].x - self.gdf.at[i, "geometry"].x
            geom_dist_y = self.gdf.at[j, "geometry"].y - self.gdf.at[i, "geometry"].y

            # Depending on whether x_i - x_j yields a positive or negative result we decide the order
            # in which they are presented in the constraints.
            if geom_dist_x > 0:
                # Add constraint 1
                self.problem += self._coord_dict[j]["x"] - self._coord_dict[i]["x"] >= s

                # Add constraint 3
                self.problem += (
                    h >= self._coord_dict[j]["x"] - self._coord_dict[i]["x"] - w
                )
            else:
                # Add constraint 1
                self.problem += self._coord_dict[i]["x"] - self._coord_dict[j]["x"] >= s

                # Add constraint 3
                self.problem += (
                    h >= self._coord_dict[i]["x"] - self._coord_dict[j]["x"] - w
                )

            # Depending on whether y_i - y_j yields a positive or negative result we decide the order
            # in which they are presented in the constraints.
            if geom_dist_y > 0:
                # Add constraint 2
                self.problem += (
                    self._coord_dict[j]["y"] - self._coord_dict[i]["y"] >= one_minus_s
                )
                # Add constraint 4
                self.problem += (
                    v >= self._coord_dict[j]["y"] - self._coord_dict[i]["y"] - w
                )
            else:
                # Add constraint 2
                self.problem += (
                    self._coord_dict[i]["y"] - self._coord_dict[j]["y"] >= one_minus_s
                )
                # Add constraint 4
                self.problem += (
                    v >= self._coord_dict[i]["y"] - self._coord_dict[j]["y"] - w
                )

        # Define the objective
        self.problem += self._objective()

    def add_adjacent_variables_constraints_m4(self, s_dict) -> None:
        """Method to create LP variables for each pair of adjacent geometries (using mode 4).

        """
        logging.debug("method add_adjacent_variables_constraints_m4 called")
        for i, j in self._pairs():
            # Create the variables for the optimal horizontal en vertical length between p_i en p_j
            h = self.problem.add_variable(f"h_{i}_{j}")
            v = self.problem.add_variable(f"v_{i}_{j}")
            self.problem += h >= 0
            self.problem += v >= 0

            # Calculate the minimum length between i en j based on their width
            w = float(self.gdf.at[i, "geom_size"] + self.gdf.at[j, "geom_size"])

            # Only adjacent pairs contribute to the objective
            is_neighbor = self._is_neighbor(i, j)
            if is_neighbor:
                self._distances.append(h)
                self._distances.append(v)

            # Create the S constant based on the results in the first iteration to determine horizontal or vertical adjacency in the cartogram.
            if s_dict[i][j] and is_neighbor:
                s = w
                one_minus_s = 0
            elif not s_dict[i][j] and is_neighbor:
                s = 0
                one_minus_s = w
            else:
                s = 0
                one_minus_s = 0

            # Check the distance between j en i to determine in which order to place the coordinates
            geom_dist_x = self.gdf.at[j, "geometry"].x - self.gdf.at[i, "geometry"].x
            geom_dist_y = self.gdf.at[j, "geometry"].y - self.gdf.at[i, "geometry"].y

            # Depending on whether x_i - x_j yields a positive or negative result we decide the order
            # in which they are presented in the constraints.
            if geom_dist_x > 0:
                if s > 0:
                    # Add constraint 1
                    self.problem += (
                        self._coord_dict[j]["x"] - self._coord_dict[i]["x"] >= s
                    )

                # Add constraint 3
                self.problem += (
                    h >= self._coord_dict[j]["x"] - self._coord_dict[i]["x"] - w
                )
            else:
                if s > 0:
                    # Add constraint 1
                    self.problem += (
                        self._coord_dict[i]["x"] - self._coord_dict[j]["x"] >= s
                    )

                # Add constraint 3
                self.problem += (
                    h >= self._coord_dict[i]["x"] - self._coord_dict[j]["x"] - w
                )

            # Depending on whether y_i - y_j yields a positive or negative result we decide the order
            # in which they are presented in the constraints.
            if geom_dist_y > 0:
                if one_minus_s > 0:
                    # Add constraint 2
                    self.problem += (
                        self._coord_dict[j]["y"] - self._coord_dict[i]["y"]
                        >= one_minus_s
                    )
                # Add constraint 4
                self.problem += (
                    v >= self._coord_dict[j]["y"] - self._coord_dict[i]["y"] - w
                )
            else:
                if one_minus_s > 0:
                    # Add constraint 2
                    self.problem += (
                        self._coord_dict[i]["y"] - self._coord_dict[j]["y"]
                        >= one_minus_s
                    )
                # Add constraint 4
                self.problem += (
                    v >= self._coord_dict[i]["y"] - self._coord_dict[j]["y"] - w
                )

        # Define the objective
        self.problem += self._objective()

    def _neighbor_pairs(self) -> set:
        """Pairs (i, j), i < j, that touch on the map or are joined by a Delaunay edge.

        The Delaunay edges keep shapes without touching neighbours (islands) connected to the rest.
        """
        pairs = set()
        for i in range(self.gdf.shape[0]):
            for n in self.gdf.at[i, "_neighbors"].split(","):
                if n != "" and int(n) != i:
                    pairs.add((min(i, int(n)), max(i, int(n))))

        points = list(self.gdf.geometry)
        lookup = {(pt.x, pt.y): i for i, pt in enumerate(points)}
        if len(lookup) >= 3:
            edges = shapely.delaunay_triangles(shapely.MultiPoint(points), only_edges=True)
            for edge in edges.geoms:
                a, b = (lookup.get(c) for c in edge.coords)
                if a is not None and b is not None and a != b:
                    pairs.add((min(a, b), max(a, b)))
        elif len(points) == 2:
            pairs.add((0, 1))
        return pairs

    def _project(self, k: int, x, y):
        """Position along direction k: works for numbers and for LP variables."""
        ux, uy = self.directions[k]
        return ux * x + uy * y

    def _centroid_offset(self, i: int, j: int, k: int) -> float:
        """Distance from i to j along direction k, measured between their map centroids."""
        gi, gj = self.gdf.at[i, "geometry"], self.gdf.at[j, "geometry"]
        return self._project(k, gj.x - gi.x, gj.y - gi.y)

    def _position(self, i: int, k: int):
        """LP expression for the position of shape i along direction k."""
        return self._project(k, self._coord_dict[i]["x"], self._coord_dict[i]["y"])

    def _separate(self, i: int, j: int, k: int, w: float) -> None:
        """Keep i and j apart by at least w along direction k, in the order of their input centroids."""
        if self._centroid_offset(i, j, k) > 0:
            self.problem += self._position(j, k) - self._position(i, k) >= w
        else:
            self.problem += self._position(i, k) - self._position(j, k) >= w

    def _m5_axes(self) -> dict:
        """Separation direction for each neighbouring pair: the one along which their map centroids are furthest apart.

        Directions are indexes into self.directions (for squares 0 is x and 1 is y). Ties go to the last direction.
        """
        axes = {}
        n = len(self.directions)
        for i, j in sorted(self._neighbor_pairs()):
            axes[(i, j)] = max(range(n), key=lambda k: (abs(self._centroid_offset(i, j, k)), k))
        return axes

    def add_adjacent_variables_constraints_m5(self, axes: dict = None) -> None:
        """Method to create LP variables for neighbouring pairs only (mode 5).

        Only pairs that touch on the map (or share a Delaunay edge) get a separation constraint and
        count in the objective. All other pairs are free, and are only kept apart if the solution
        makes them overlap (see solve_m5).

        :param axes: Separation direction (index into self.directions) per pair. Defaults to the
            direction from the map centroids.
        """
        logging.debug("method add_adjacent_variables_constraints_m5 called")
        if axes is None:
            axes = self._m5_axes()
        self._modelled = set()
        for (i, j), k in sorted(axes.items()):
            self._modelled.add((i, j))
            w = float(self.gdf.at[i, "geom_size"] + self.gdf.at[j, "geom_size"])
            self._separate(i, j, k, w)

            # distance beyond touching along every direction, so neighbours also line up
            for d in range(len(self.directions)):
                gap = self.problem.add_variable(f"d{d}_{i}_{j}", lowBound=0)
                self._distances.append(gap)
                self.problem += gap >= self._position(j, d) - self._position(i, d) - w
                self.problem += gap >= self._position(i, d) - self._position(j, d) - w

        self.problem += self._objective()

    def _solve_m5_layout(self, axes: dict) -> float:
        """Build and solve mode 5 from scratch with the given separation axes. Returns the objective value."""
        self.problem = p.LpProblem("Problem", p.LpMinimize)
        self._coord_dict = {}
        self._distances = []
        self.add_coord_variables()
        self.add_adjacent_variables_constraints_m5(axes)
        self.solve_m5()
        return p.value(self.problem.objective)

    def search_m5(self) -> None:
        """Mode 5 with local search: try the other separation directions for each neighbouring pair.

        A change is kept when it lowers the objective. One round tries every pair once; this stops
        after search_rounds rounds or when a round finds no improvement.
        """
        axes = self._m5_axes()
        best = self._solve_m5_layout(axes)
        best_xy = self.gdf[["_x", "_y"]].copy()
        for _ in range(self.search_rounds):
            improved = False
            for pair in list(axes):
                current = axes[pair]
                for other in range(len(self.directions)):
                    if other == current:
                        continue
                    axes[pair] = other
                    value = self._solve_m5_layout(axes)
                    if value < best - 1e-6:
                        best, best_xy, improved = value, self.gdf[["_x", "_y"]].copy(), True
                        current = other
                axes[pair] = current
            logging.debug(f"mode 5 search: objective {best}")
            if not improved:
                break
        self.gdf[["_x", "_y"]] = best_xy
        self.objective = best

    def solve_m5(self, max_rounds: int = 50) -> None:
        """Solve, then add a separation constraint for every pair that overlaps, and solve again.

        Repeats until no shapes overlap. A new constraint uses the direction along which the pair is
        already furthest apart, so it changes the layout as little as possible.
        """
        size = self.gdf["geom_size"].to_numpy(dtype=float)
        n_dir = len(self.directions)
        for _ in range(max_rounds):
            self.solve()
            xs = self.gdf["_x"].to_numpy(dtype=float)
            ys = self.gdf["_y"].to_numpy(dtype=float)
            added = 0
            for i, j in self._pairs():
                if (i, j) in self._modelled:
                    continue
                w = float(size[i] + size[j] + self.gap_size)
                offsets = [self._project(k, xs[j] - xs[i], ys[j] - ys[i]) for k in range(n_dir)]
                if all(abs(o) < w - 1e-6 for o in offsets):
                    self._modelled.add((i, j))
                    # on ties take the first direction (x for squares)
                    k = max(range(n_dir), key=lambda d: (abs(offsets[d]), -d))
                    if offsets[k] >= 0:
                        self.problem += self._position(j, k) - self._position(i, k) >= w
                    else:
                        self.problem += self._position(i, k) - self._position(j, k) >= w
                    added += 1
            logging.debug(f"mode 5: {added} overlapping pairs added")
            if added == 0:
                return
        raise RuntimeError(f"Mode 5 still has overlapping shapes after {max_rounds} rounds.")

    def solve(self) -> dict:
        """Method to solve for the optimal location of geometries given an input Geodataframe with a size column.

        :return: Dictionary that contains all the values for all S variables.
        """
        logging.debug("method solve called")
        # HiGHS is installed with pip (highspy), so no separate solver install is needed.
        self.problem.solve(p.HiGHS(msg=self.solve_msg, timeLimit=self.time_limit))

        if any(v.varValue is None for v in self.problem.variables()):
            raise RuntimeError(
                f"No solution found within time_limit={self.time_limit} seconds, increase time_limit."
            )

        s_dict = {}
        for v in self.problem.variables():
            var_name = v.name.split("_")
            if var_name[0] == "s":
                s, i, j = v.name.split("_")
                if int(i) in s_dict:
                    s_dict[int(i)][int(j)] = v.varValue >= 0.5
                else:
                    s_dict[int(i)] = {int(j): v.varValue >= 0.5}
            if len(var_name) == 2:
                # All variables with two parts in their name are coordinates. The first part says if it's a x or y
                # coordinate, the second part the geometry it corresponds to (row number in Geodataframe).
                c, i = v.name.split("_")
                self.gdf.at[int(i), f"_{c}"] = v.varValue

        return s_dict
