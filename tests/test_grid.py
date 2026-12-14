import math
import unittest

import geopandas as gpd
import numpy as np
import shapely
from shapely.geometry import box

from cartogrammetry.create import GridCartogram
from cartogrammetry.grid import assign, cell_polygon, cell_size, grid_centres, main_part


def make_map():
    """A 4x3 block of touching squares in metres, plus a small island far to the east."""
    geoms = [box(x * 10, y * 10, x * 10 + 10, y * 10 + 10) for y in range(3) for x in range(4)]
    geoms.append(box(200, 10, 202, 12))
    return gpd.GeoDataFrame({"name": [f"r{k}" for k in range(13)]}, geometry=geoms, crs="EPSG:28992")


class GridCentresTestCase(unittest.TestCase):
    def test_square_grid_spacing(self):
        c = grid_centres((0, 0, 10, 10), 5, "square")
        xs, ys = np.unique(c[:, 0]), np.unique(c[:, 1])
        np.testing.assert_allclose(np.diff(xs), 5)
        np.testing.assert_allclose(np.diff(ys), 5)

    def test_hexagon_rows_are_offset(self):
        c = grid_centres((0, 0, 10, 10), 2, "hexagon")
        rows = np.unique(np.round(c[:, 1], 9))
        np.testing.assert_allclose(np.diff(rows), math.sqrt(3))
        first = c[np.isclose(c[:, 1], rows[0]), 0].min()
        second = c[np.isclose(c[:, 1], rows[1]), 0].min()
        self.assertAlmostEqual(second - first, 1.0)

    def test_hexagon_cells_tile_without_overlap(self):
        a = cell_polygon(0, 0, 2, "hexagon")
        right = cell_polygon(2, 0, 2, "hexagon")
        up_right = cell_polygon(1, math.sqrt(3), 2, "hexagon")
        self.assertAlmostEqual(a.intersection(right).area, 0)
        self.assertAlmostEqual(a.intersection(up_right).area, 0)
        self.assertGreater(a.intersection(right).length, 0)  # they share an edge

    def test_unknown_tile_raises(self):
        with self.assertRaises(ValueError):
            grid_centres((0, 0, 1, 1), 1, "triangle")


class CellSizeTestCase(unittest.TestCase):
    def test_enough_cells_fall_inside(self):
        outline = box(0, 0, 40, 30)
        for tile in ("square", "hexagon"):
            with self.subTest(tile=tile):
                cell = cell_size(outline, 12, tile)
                c = grid_centres(outline.bounds, cell, tile)
                inside = shapely.contains_xy(outline, c[:, 0], c[:, 1]).sum()
                self.assertGreaterEqual(inside, 12)
                # not much smaller than one cell per region
                self.assertGreater(cell, 0.5 * math.sqrt(outline.area / 12))

    def test_main_part_holds_most_regions(self):
        gdf = make_map()
        outline = gdf.geometry.union_all()
        inner = gdf.geometry.representative_point()
        part, n = main_part(outline, np.column_stack([inner.x, inner.y]))
        self.assertEqual(n, 12)
        self.assertAlmostEqual(part.area, 1200)


class AssignTestCase(unittest.TestCase):
    def test_every_point_gets_its_own_nearest_free_cell(self):
        points = np.array([[0.0, 0.0], [0.1, 0.0], [5.0, 5.0]])
        centres = np.array([[0.0, 0.0], [1.0, 0.0], [5.0, 5.0], [9.0, 9.0]])
        cells = assign(points, centres)
        self.assertEqual(sorted(cells[:2]), [0, 1])
        self.assertEqual(cells[2], 2)

    def test_avoided_cells_are_used_last(self):
        points = np.array([[0.0, 0.0], [0.0, 0.0]])
        centres = np.array([[0.0, 0.0], [1.0, 0.0], [3.0, 0.0]])
        cells = assign(points, centres, outside=np.array([False, True, False]))
        self.assertEqual(sorted(cells), [0, 2])

    def test_too_few_cells_raises(self):
        with self.assertRaises(ValueError):
            assign(np.zeros((3, 2)), np.zeros((2, 2)))


class GridCartogramTestCase(unittest.TestCase):
    def _check(self, tile):
        gdf = make_map()
        cg = GridCartogram(gdf, tile=tile)
        cg.calculate()
        geoms = list(cg.gdf.geometry)
        self.assertEqual(len(geoms), len(gdf))
        areas = np.array([g.area for g in geoms])
        np.testing.assert_allclose(areas, areas[0])
        for i in range(len(geoms)):
            for j in range(i + 1, len(geoms)):
                self.assertLess(geoms[i].intersection(geoms[j]).area, 1e-6 * areas[0])
        return gdf, cg

    def test_square_grid_one_equal_cell_per_region(self):
        self._check("square")

    def test_hexagon_grid_one_equal_cell_per_region(self):
        _, cg = self._check("hexagon")
        self.assertTrue(all(len(g.exterior.coords) == 7 for g in cg.gdf.geometry))

    def test_island_stays_near_its_own_place(self):
        gdf, cg = self._check("square")
        island = cg.gdf.geometry.iloc[-1].centroid
        self.assertGreater(island.x, 150)

    def test_keeps_crs_index_and_columns(self):
        gdf = make_map()
        gdf.index = range(100, 113)
        cg = GridCartogram(gdf, tile="square")
        cg.calculate()
        self.assertEqual(cg.gdf.crs, gdf.crs)
        self.assertEqual(list(cg.gdf.index), list(gdf.index))
        self.assertEqual(list(cg.gdf["name"]), list(gdf["name"]))

    def test_unknown_tile_raises(self):
        with self.assertRaises(ValueError):
            GridCartogram(make_map(), tile="triangle")


if __name__ == "__main__":
    unittest.main()
