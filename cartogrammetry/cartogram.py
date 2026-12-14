#!/usr/bin/env python3

"""Module for creating block or circle style cartograms.
"""
import logging
import numpy as np
import geopandas as gpd
from shapely.affinity import translate
from tqdm.auto import tqdm

from .solve import DIRECTIONS, Solver


class Cartogram:
    """Class to create a cartogram from a geopandas geodataframe.

    :param gdf: GeoDataFrame with polygon features to create a cartogram from. Use a projected CRS (in metres):
        input in degrees is solved in Web Mercator and converted back to degrees, which stretches the shapes.
    :param size_column: Numeric dataframe column to use for scaling the cartogram.
    :param time_limit: The maximum time allowed to find a solution. If exceeded the best solution at that time is returned.
    :param mode: Mode 5 (default): neighbours only, quick and the tightest packing. Modes 1 to 4 are deprecated: 1: quick but suboptimal, 2: quick, but shapes may overlap, 3: no overlap, but slow, 4: mode 2 with rounded directions.
    """

    shape = "square"

    def __init__(
        self,
        gdf: gpd.GeoDataFrame,
        size_column: str = None,
        mode: int = 5,
        time_limit: int = 300,
        compactness: float = 0.0,
        anchor: float = 0.0,
        search_rounds: int = 0,
    ) -> None:
        """

        :param gdf:
        :param map_type:
        :param size_column:
        :param mode:
        :param time_limit:
        :param compactness: Weight of the layout width and height in the solver objective. 0 disables it.
        :param anchor: Weight of the pull toward each shape's position on the map. 0 disables it.
        :param search_rounds: Mode 5 only. Rounds of local search for a tighter packing. 0 disables it.
        """
        self.crs = gdf.crs
        self.compactness = compactness
        self.anchor = anchor
        self.search_rounds = search_rounds
        self.gdf_original = gdf.reset_index(drop=True)
        self._index = gdf.index
        self.gdf = self.work_gdf()
        self.size_column = size_column
        self.mode = mode
        self.time_limit = time_limit
        logging.debug("Initialized Cartogram")

    def work_gdf(self) -> gpd.GeoDataFrame:
        """The geometries in a CRS the solver can measure in.

        A projected CRS is kept as it is, so the shapes stay aligned with the map. Only a
        geographic CRS (in degrees) is converted to Web Mercator.
        """
        # a copy, so calculating doesn't overwrite the input geometries
        if self.crs is None or not self.crs.is_geographic:
            return self.gdf_original.copy()
        return self.gdf_original.to_crs(3857)

    def to_output_crs(self) -> None:
        """Convert the cartogram geometries back to the CRS of the input."""
        if self.crs is not None:
            self.gdf.to_crs(self.crs, inplace=True)

    def offset(self) -> gpd.GeoSeries:
        """Offset geometries (required for ILP)

        """
        logging.debug("Method offset called")
        _x_offset = -1.0 * self.gdf.bounds.minx.min()
        _y_offset = -1.0 * self.gdf.bounds.miny.min()

        return self.gdf.geometry.apply(
            lambda x: translate(x, xoff=_x_offset, yoff=_y_offset)
        )

    def solve_cartogram(self) -> None:
        """Method for running all the steps required to make a cartogram.

        """
        logging.debug("Method solve_cartogram called")
        self.gdf = self.work_gdf()
        self.calculate_size()
        self.calculate_neighbors()

        gdf = self.gdf.copy()
        gdf.geometry = self.offset().centroid

        solver = Solver(
            gdf=gdf,
            mode=self.mode,
            time_limit=self.time_limit,
            compactness=self.compactness,
            anchor=self.anchor,
            search_rounds=self.search_rounds,
            # circles are packed as their bounding squares
            shape="hexagon" if self.shape == "hexagon" else "square",
        )
        solver.run()

        # The solver places the layout near the origin, so move it to the centre of the original map.
        xs, ys = self.compact(
            solver.gdf["_x"].to_numpy(dtype=float), solver.gdf["_y"].to_numpy(dtype=float)
        )
        minx, miny, maxx, maxy = self.gdf.total_bounds
        dx = (minx + maxx) / 2 - (xs.min() + xs.max()) / 2
        dy = (miny + maxy) / 2 - (ys.min() + ys.max()) / 2
        self.gdf.geometry = gpd.points_from_xy(xs + dx, ys + dy)
        self.gdf.index = self._index

    def compact(self, xs: np.ndarray, ys: np.ndarray, sweeps: int = 10):
        """Slide shapes toward the layout centre until they touch a neighbour, to remove gaps.

        """
        r = self.gdf["geom_size"].to_numpy(dtype=float)
        xs, ys = xs.copy(), ys.copy()
        cx, cy = xs.mean(), ys.mean()
        for _ in range(sweeps):
            moved = False
            for i in range(len(xs)):
                # Move one axis at a time, so a shape can slide along its neighbours.
                for axis in ("x", "y"):
                    t = self._max_step(i, xs, ys, r, cx, cy, axis)
                    if t > 0:
                        if axis == "x":
                            xs[i] += t * (cx - xs[i])
                        else:
                            ys[i] += t * (cy - ys[i])
                        moved = True
            if not moved:
                break
        return xs, ys

    def _max_step(self, i, xs, ys, r, cx, cy, axis: str, steps: int = 20) -> float:
        """Largest fraction of the way to the centre along one axis that shape i can move without overlapping."""

        def free(t):
            x = xs[i] + t * (cx - xs[i]) if axis == "x" else xs[i]
            y = ys[i] + t * (cy - ys[i]) if axis == "y" else ys[i]
            hit = self._overlap(x, y, xs, ys, r[i] + r)
            hit[i] = False
            return not hit.any()

        if free(1.0):
            return 1.0
        lo, hi = 0.0, 1.0
        for _ in range(steps):
            mid = (lo + hi) / 2
            if free(mid):
                lo = mid
            else:
                hi = mid
        return lo

    def _overlap(self, x, y, xs, ys, w) -> np.ndarray:
        """Which shapes overlap a shape at (x, y) with half-size w."""
        if self.shape == "circle":
            return np.hypot(x - xs, y - ys) < w
        # same-orientation polygons overlap when they overlap along every edge normal
        hit = np.ones(len(xs), dtype=bool)
        for a in DIRECTIONS[self.shape]:
            ux, uy = round(float(np.cos(np.radians(a))), 12), round(float(np.sin(np.radians(a))), 12)
            hit &= np.abs(ux * (x - xs) + uy * (y - ys)) < w
        return hit

    def calculate_size(self) -> None:
        """Calculate the size for each geometry based on a numeric column.

        """
        logging.debug("Method calculate_size called")
        # Take a lower and upper bound based on the areas and apply the multiplier
        lower_bound = np.sqrt(self.gdf.geometry.area.median()) / 2

        if self.size_column is None:
            # If the size_column is None, calculate size from area
            self.gdf["geom_size"] = np.sqrt(self.gdf.geometry.area) / 2
        else:
            # A missing size_column raises KeyError here.
            values = self.gdf.loc[:, self.size_column]
            self.gdf["geom_size"] = np.sqrt(values / values.median()) * lower_bound

    def calculate_neighbors(self) -> None:
        """Calculate which geometries are adjacent to each other.

        """
        logging.debug("Method calculate_neighbors called")
        self.gdf["_neighbors"] = ""
        for index, row in tqdm(self.gdf.iterrows(), desc="Calculating neighbors"):
            # Positions and index labels match because the index was reset.
            neighbors = [
                n
                for n in self.gdf.sindex.query(row["geometry"], predicate="intersects")
                if n != index
            ]
            self.gdf.at[index, "_neighbors"] = ",".join(str(n) for n in neighbors)
