#!/usr/bin/env python3

"""Module for creating block or circle style cartograms.
"""
import logging
import numpy as np
import geopandas as gpd
from shapely.affinity import translate
from tqdm.auto import tqdm

from .solve import Solver


class Cartogram:
    """Class to create a cartogram from a geopandas geodataframe.

    :param gdf: GeoDataFrame with polygon features to create a cartogram from.
    :param size_column: Numeric dataframe column to use for scaling the cartogram.
    :param time_limit: The maximum time allowed to find a solution. If exceeded the best solution at that time is returned.
    :param mode: Mode 1, 2 or 3. Corresponds to 1: quick method but suboptimal, 2: quick, optimal, but with overlapping geometries, 3: optimal, no overlapping geometries, but slow.
    """

    def __init__(
        self,
        gdf: gpd.GeoDataFrame,
        size_column: str = None,
        mode: int = 1,
        time_limit: int = 300,
    ) -> None:
        """

        :param gdf:
        :param map_type:
        :param size_column:
        :param mode:
        :param time_limit:
        """
        self.crs = gdf.crs
        self.gdf_original = gdf.reset_index(drop=True)
        self.gdf = self.gdf_original.to_crs(3857)
        self.size_column = size_column
        self.mode = mode
        self.time_limit = time_limit
        logging.debug("Initialized Cartogram")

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
        self.gdf = self.gdf_original.to_crs(3857)
        self.calculate_size()
        self.calculate_neighbors()

        gdf = self.gdf.copy()
        gdf.geometry = self.offset().centroid

        solver = Solver(gdf=gdf, mode=self.mode, time_limit=self.time_limit)
        solver.run()

        # The solver places the layout near the origin, so move it to the centre of the original map.
        xs, ys = solver.gdf["_x"], solver.gdf["_y"]
        minx, miny, maxx, maxy = self.gdf.total_bounds
        dx = (minx + maxx) / 2 - (xs.min() + xs.max()) / 2
        dy = (miny + maxy) / 2 - (ys.min() + ys.max()) / 2
        self.gdf.geometry = gpd.points_from_xy(xs + dx, ys + dy)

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
            self.gdf["geom_size"] = (
                np.sqrt(self.gdf.loc[:, self.size_column])
                / 2
                / self.gdf.loc[:, self.size_column].median()
                * lower_bound
            )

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
