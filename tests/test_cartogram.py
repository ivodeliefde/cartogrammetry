import unittest

import geopandas as gpd
import numpy as np
from shapely.geometry import box

from cartogrammetry.cartogram import Cartogram
from cartogrammetry.create import CircleCartogram, HexagonCartogram, SquareCartogram


def make_gdf(index=None):
    """Three boxes: the first two touch each other, the third is far away."""
    geoms = [box(0, 0, 1, 1), box(1, 0, 2, 1), box(5, 5, 6, 6)]
    gdf = gpd.GeoDataFrame(
        {"pop": [10.0, 20.0, 30.0]}, geometry=geoms, crs="EPSG:4326"
    )
    if index is not None:
        gdf.index = index
    return gdf


class NeighborTestCase(unittest.TestCase):
    def setUp(self):
        self.cg = Cartogram(make_gdf(), size_column="pop")
        self.cg.calculate_size()
        self.cg.calculate_neighbors()

    def test_touching_boxes_are_neighbors(self):
        self.assertEqual(self.cg.gdf.at[0, "_neighbors"], "1")
        self.assertEqual(self.cg.gdf.at[1, "_neighbors"], "0")

    def test_far_box_has_no_neighbors(self):
        self.assertEqual(self.cg.gdf.at[2, "_neighbors"], "")

    def test_geometry_is_not_its_own_neighbor(self):
        for i in range(3):
            self.assertNotIn(str(i), self.cg.gdf.at[i, "_neighbors"].split(","))


class SizeTestCase(unittest.TestCase):
    def test_size_from_area_when_no_column(self):
        cg = Cartogram(make_gdf())
        cg.calculate_size()
        expected = np.sqrt(cg.gdf.geometry.area) / 2
        np.testing.assert_allclose(cg.gdf["geom_size"], expected)

    def test_missing_size_column_raises(self):
        cg = Cartogram(make_gdf(), size_column="pop2019")
        with self.assertRaises(KeyError):
            cg.calculate_size()

    def test_larger_value_gives_larger_size(self):
        cg = Cartogram(make_gdf(), size_column="pop")
        cg.calculate_size()
        sizes = cg.gdf["geom_size"].to_numpy()
        self.assertTrue(sizes[0] < sizes[1] < sizes[2])

    def test_median_value_gets_median_area_radius(self):
        cg = Cartogram(make_gdf(), size_column="pop")
        cg.calculate_size()
        lower_bound = np.sqrt(cg.gdf.geometry.area.median()) / 2
        self.assertAlmostEqual(cg.gdf.at[1, "geom_size"], lower_bound)

    def test_four_times_value_gives_twice_radius(self):
        gdf = make_gdf()
        gdf["pop"] = [10.0, 40.0, 20.0]
        cg = Cartogram(gdf, size_column="pop")
        cg.calculate_size()
        self.assertAlmostEqual(cg.gdf.at[1, "geom_size"] / cg.gdf.at[0, "geom_size"], 2.0)


class IndexTestCase(unittest.TestCase):
    def test_filtered_index_does_not_crash(self):
        cg = Cartogram(make_gdf(index=[7, 3, 9]), size_column="pop", time_limit=60)
        cg.solve_cartogram()
        self.assertEqual(len(cg.gdf), 3)
        self.assertEqual(list(cg.gdf.index), [7, 3, 9])

    def test_original_gdf_is_not_changed(self):
        original = make_gdf(index=[7, 3, 9])
        Cartogram(original, size_column="pop").solve_cartogram()
        self.assertEqual(list(original.index), [7, 3, 9])


class PlacementTestCase(unittest.TestCase):
    def test_layout_is_centred_on_original_map(self):
        gdf = make_gdf()
        cg = Cartogram(gdf, size_column="pop", time_limit=60)
        cg.solve_cartogram()
        minx, miny, maxx, maxy = gdf.to_crs(3857).total_bounds
        out_minx, out_miny, out_maxx, out_maxy = cg.gdf.total_bounds
        self.assertAlmostEqual((out_minx + out_maxx) / 2, (minx + maxx) / 2, places=3)
        self.assertAlmostEqual((out_miny + out_maxy) / 2, (miny + maxy) / 2, places=3)


class CalculateTestCase(unittest.TestCase):
    def test_circle_output_has_one_polygon_per_row(self):
        cg = CircleCartogram(make_gdf(), size_column="pop", time_limit=60)
        cg.calculate()
        self.assertEqual(len(cg.gdf), 3)
        self.assertTrue(all(g.geom_type == "Polygon" for g in cg.gdf.geometry))

    def test_square_output_keeps_original_crs(self):
        cg = SquareCartogram(make_gdf(), size_column="pop", time_limit=60)
        cg.calculate()
        self.assertEqual(cg.gdf.crs.to_epsg(), 4326)

    def test_hexagon_output_has_no_overlap(self):
        cg = HexagonCartogram(make_gdf().to_crs(28992), size_column="pop", time_limit=60)
        cg.calculate()
        geoms = list(cg.gdf.geometry)
        self.assertTrue(all(len(g.exterior.coords) == 7 for g in geoms))
        for i in range(3):
            for j in range(i + 1, 3):
                self.assertLess(geoms[i].intersection(geoms[j]).area, 1e-6 * geoms[i].area)

    def test_calculate_twice_keeps_projected_input(self):
        # a projected input is used as it is, so calculating must not overwrite it
        gdf = make_gdf().to_crs(28992)
        cg = SquareCartogram(gdf, size_column="pop", time_limit=60)
        cg.calculate()
        first = cg.gdf.geometry.area.to_numpy()
        cg.calculate()
        np.testing.assert_allclose(cg.gdf.geometry.area.to_numpy(), first)
        self.assertTrue(all(g.geom_type == "Polygon" for g in cg.gdf_original.geometry))

    def test_calculate_twice_gives_same_result(self):
        cg = CircleCartogram(make_gdf(), size_column="pop", time_limit=60)
        cg.calculate()
        first = cg.gdf.geometry.area.to_numpy()
        cg.calculate()
        np.testing.assert_allclose(cg.gdf.geometry.area.to_numpy(), first)


class CompactTestCase(unittest.TestCase):
    def _layout(self, shape):
        cg = Cartogram(make_gdf(), size_column="pop")
        cg.shape = shape
        cg.calculate_size()
        return cg

    def _spread_start(self, cg):
        d = 10 * cg.gdf["geom_size"].max()
        return np.array([0.0, d, 0.0]), np.array([0.0, 0.0, d])

    def test_compact_keeps_shapes_apart(self):
        for shape in ("square", "circle", "hexagon"):
            with self.subTest(shape=shape):
                cg = self._layout(shape)
                xs, ys = cg.compact(*self._spread_start(cg))
                r = cg.gdf["geom_size"].to_numpy()
                for i in range(3):
                    for j in range(i + 1, 3):
                        w = r[i] + r[j]
                        if shape == "circle":
                            dist = np.hypot(xs[i] - xs[j], ys[i] - ys[j])
                            self.assertGreaterEqual(dist, w - 1e-6)
                        elif shape == "hexagon":
                            apart = max(
                                abs(np.cos(np.radians(a)) * (xs[i] - xs[j]) + np.sin(np.radians(a)) * (ys[i] - ys[j]))
                                for a in (0, 60, 120)
                            )
                            self.assertGreaterEqual(apart, w - 1e-6)
                        else:
                            far = abs(xs[i] - xs[j]) >= w - 1e-6 or abs(ys[i] - ys[j]) >= w - 1e-6
                            self.assertTrue(far)

    def test_compact_reduces_spread(self):
        cg = self._layout("square")
        xs, ys = self._spread_start(cg)
        before = np.ptp(xs) + np.ptp(ys)
        cx, cy = cg.compact(xs, ys)
        self.assertLess(np.ptp(cx) + np.ptp(cy), before)


class OutputCrsTestCase(unittest.TestCase):
    def test_projected_crs_keeps_squares_aligned(self):
        # Solving in the map's own projection keeps the squares upright.
        gdf = make_gdf().to_crs(28992)
        cg = SquareCartogram(gdf=gdf, size_column="pop", time_limit=60)
        cg.calculate()
        self.assertEqual(cg.gdf.crs, gdf.crs)
        for geom in cg.gdf.geometry:
            self.assertTrue(geom.equals(box(*geom.bounds)))

    def test_geographic_crs_is_converted_back(self):
        cg = SquareCartogram(make_gdf(), size_column="pop", time_limit=60)
        cg.calculate()
        self.assertTrue(cg.gdf.crs.is_geographic)


if __name__ == "__main__":
    unittest.main()
