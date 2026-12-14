#!/usr/bin/env python3

"""Module for creating square or circle style cartograms.
"""
import logging
import numpy as np
import pandas as pd
import shapely
import geopandas as gpd
from shapely.geometry import Polygon

from .cartogram import Cartogram
from .grid import TILES, assign, cell_polygon, cell_size, close_gaps, grid_centres, hexagon, main_part


def create_square(row: pd.Series) -> Polygon:
    """Function to create a square polygon feature from a centerpoint and width.

    :return: shapely.geometry.Polygon
    """
    logging.debug("Function create_square calculate")
    c = row["geometry"]
    ll = (c.x - row["geom_size"], c.y - row["geom_size"])
    ul = (c.x - row["geom_size"], c.y + row["geom_size"])
    ur = (c.x + row["geom_size"], c.y + row["geom_size"])
    lr = (c.x + row["geom_size"], c.y - row["geom_size"])
    return Polygon([ll, ul, ur, lr])


def create_hexagon(row: pd.Series) -> Polygon:
    """Function to create a pointy-top hexagon from a centerpoint and half-width.

    :return: shapely.geometry.Polygon
    """
    c = row["geometry"]
    return hexagon(c.x, c.y, row["geom_size"])


class CircleCartogram(Cartogram):
    """Extends the Cartogram class to create a cartogram where every geometry is represented as a circle.

    """

    shape = "circle"

    def calculate(self) -> None:
        """

        """
        logging.debug("Method calculate from CircleCartogram called")
        self.solve_cartogram()
        self.gdf.geometry = self.gdf.geometry.buffer(self.gdf["geom_size"])
        self.to_output_crs()
        logging.debug("Finished method calculate")


class SquareCartogram(Cartogram):
    """Extends the Cartogram class to create a cartogram where every geometry is represented as a square.

    """

    def calculate(self) -> None:
        """

        """
        logging.debug("Method calculate from SquareCartogram called")
        self.solve_cartogram()
        self.gdf.geometry = self.gdf[["geometry", "geom_size"]].apply(
            create_square, axis=1
        )
        self.to_output_crs()
        logging.debug("Finished method calculate")


class HexagonCartogram(Cartogram):
    """Extends the Cartogram class to create a cartogram where every geometry is represented as a hexagon.

    The hexagons are pointy-top, and neighbours are kept apart along one of the three edge directions,
    so they pack without the gaps that squares leave in the corners. Needs mode 5 (the default).
    """

    shape = "hexagon"

    def calculate(self) -> None:
        """

        """
        logging.debug("Method calculate from HexagonCartogram called")
        self.solve_cartogram()
        self.gdf.geometry = self.gdf[["geometry", "geom_size"]].apply(create_hexagon, axis=1)
        self.to_output_crs()
        logging.debug("Finished method calculate")


class GridCartogram(Cartogram):
    """A tile grid map: every geometry becomes one cell of the same size, on a square or hexagon grid.

    Unlike the other cartograms, the size of a cell doesn't show a value: use colour for that. The
    grid keeps the outline of the map, and each geometry gets the free cell nearest to its centroid
    (the sum of the squared distances is minimised). See :mod:`cartogrammetry.grid`.

    :param gdf: GeoDataFrame with polygon features. Use a projected CRS (in metres).
    :param tile: "hexagon" (default) or "square".
    :param time_limit: The maximum time in seconds for the assignment.
    """

    def __init__(self, gdf: gpd.GeoDataFrame, tile: str = "hexagon", time_limit: int = 60) -> None:
        if tile not in TILES:
            raise ValueError(f"Unknown tile {tile!r}, use 'square' or 'hexagon'.")
        super().__init__(gdf, time_limit=time_limit)
        self.tile = tile
        self.cell_size = None

    def calculate(self) -> None:
        """Choose the cell size, assign every geometry to a cell and draw the cells."""
        logging.debug("Method calculate from GridCartogram called")
        self.gdf = self.work_gdf()
        outline = close_gaps(shapely.union_all(shapely.make_valid(self.gdf.geometry.values)), len(self.gdf))
        inner = self.gdf.geometry.representative_point()
        part, n_part = main_part(outline, np.column_stack([inner.x, inner.y]))
        self.cell_size = cell_size(part, n_part, self.tile)
        centres = grid_centres(outline.bounds, self.cell_size, self.tile)
        centroids = self.gdf.geometry.centroid
        points = np.column_stack([centroids.x, centroids.y])
        # regions in the main part fill it before using cells around it; the rest sit where they are
        in_part = shapely.contains_xy(part, inner.x.to_numpy(), inner.y.to_numpy())
        off_part = ~shapely.contains_xy(part, centres[:, 0], centres[:, 1])
        outside = in_part[:, None] & off_part[None, :]
        cells = assign(points, centres, outside=outside, time_limit=self.time_limit)
        self.gdf.geometry = [cell_polygon(*centres[c], self.cell_size, self.tile) for c in cells]
        self.gdf["geom_size"] = self.cell_size / 2
        self.gdf.index = self._index
        self.to_output_crs()
        logging.debug("Finished method calculate")
