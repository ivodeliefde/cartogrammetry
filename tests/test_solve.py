import math
import unittest
from unittest import mock

import pandas as pd
import geopandas as gpd
from shapely import wkt
from shapely.geometry import Point

from cartogrammetry.solve import Solver

# Create some test data.
FEATURES = {
    "geom_size": [1, 5, 2],
    "_neighbors": ["1", "0,2", "1"],
    "geometry": [
        "POLYGON ((10 10, 10 20, 20 10, 10 10))",
        "POLYGON ((10 20, 20 20, 20 10, 10 20))",
        "POLYGON ((20 10, 20 20, 30 10, 20 10))",
    ],
}


def solved_xy(s, i):
    """Solver output coordinates for geometry i (not the input centroids)."""
    return s.gdf.at[i, "_x"], s.gdf.at[i, "_y"]


class SolverTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        df = pd.DataFrame(FEATURES)
        df["geometry"] = df.geometry.apply(wkt.loads).apply(lambda x: x.centroid)
        cls.gdf = gpd.GeoDataFrame(df, geometry="geometry")

    def _run(self, mode, gap_size=0.5):
        s = Solver(gdf=self.gdf, gap_size=gap_size, time_limit=300, mode=mode, solve_msg=False)
        s.run()
        return s

    def test_solver_generates_output(self):
        s = self._run(mode=1)
        self.assertTrue("_x" in s.gdf.columns)
        self.assertTrue("_y" in s.gdf.columns)

    def test_mode_one_returns_correct_distances(self):
        s = self._run(mode=1)
        for i in range(s.gdf.shape[0]):
            for n in s.gdf.at[i, "_neighbors"].split(","):
                xi, yi = solved_xy(s, i)
                xn, yn = solved_xy(s, int(n))
                dx, dy = abs(xi - xn), abs(yi - yn)
                size = s.gdf.loc[[i, int(n)], "geom_size"].sum()
                self.assertTrue(
                    math.isclose(size, dx, abs_tol=1e-6)
                    or math.isclose(size, dy, abs_tol=1e-6),
                    f"Solver returns incorrect distance between features {i} and {n}.",
                )

    def test_mode_two_returns_correct_distances(self):
        # Mode 2 allows overlap, so only the Euclidean distance lower bound is checked.
        s = self._run(mode=2)
        for i in range(s.gdf.shape[0]):
            for n in s.gdf.at[i, "_neighbors"].split(","):
                xi, yi = solved_xy(s, i)
                xn, yn = solved_xy(s, int(n))
                dist = math.hypot(xi - xn, yi - yn)
                size = s.gdf.loc[[i, int(n)], "geom_size"].sum()
                self.assertGreaterEqual(
                    dist,
                    size - 1e-6,
                    f"Solver returns incorrect distance between features {i} and {n}.",
                )

    def test_mode_three_returns_correct_distances(self):
        s = self._run(mode=3)
        for i in range(s.gdf.shape[0]):
            for n in s.gdf.at[i, "_neighbors"].split(","):
                xi, yi = solved_xy(s, i)
                xn, yn = solved_xy(s, int(n))
                dx, dy = abs(xi - xn), abs(yi - yn)
                size = s.gdf.loc[[i, int(n)], "geom_size"].sum()
                self.assertTrue(
                    math.isclose(size, dx, abs_tol=1e-6)
                    or math.isclose(size, dy, abs_tol=1e-6),
                    f"Solver returns incorrect distance between features {i} and {n}.",
                )

    def test_mode_four_generates_output(self):
        s = self._run(mode=4)
        self.assertTrue("_x" in s.gdf.columns)
        self.assertTrue("_y" in s.gdf.columns)

    def test_compactness_runs_and_sets_coordinates(self):
        s = Solver(gdf=self.gdf, mode=1, time_limit=300, solve_msg=False, compactness=1e5)
        s.run()
        self.assertTrue("_x" in s.gdf.columns)
        self.assertTrue("_y" in s.gdf.columns)

    def test_mode_five_neighbors_touch(self):
        s = self._run(mode=5, gap_size=0)
        for i in range(s.gdf.shape[0]):
            for n in s.gdf.at[i, "_neighbors"].split(","):
                xi, yi = solved_xy(s, i)
                xn, yn = solved_xy(s, int(n))
                size = s.gdf.loc[[i, int(n)], "geom_size"].sum()
                self.assertAlmostEqual(max(abs(xi - xn), abs(yi - yn)), size, places=6)

    def _grid(self):
        # A 4x4 grid where no shape touches another on the map, so every pair relies on
        # Delaunay edges or on the overlap check.
        pts = [Point(x * 3.0, y * 3.0) for x in range(4) for y in range(4)]
        return gpd.GeoDataFrame(
            {"geom_size": [1.0 + (k % 3) for k in range(16)], "_neighbors": [""] * 16},
            geometry=pts,
        )

    def _assert_no_overlap(self, s, gdf):
        for i in range(len(gdf)):
            for j in range(i + 1, len(gdf)):
                xi, yi = solved_xy(s, i)
                xj, yj = solved_xy(s, j)
                size = gdf.at[i, "geom_size"] + gdf.at[j, "geom_size"]
                self.assertGreaterEqual(max(abs(xi - xj), abs(yi - yj)), size - 1e-6)

    def test_mode_five_has_no_overlap(self):
        gdf = self._grid()
        s = Solver(gdf=gdf, mode=5, time_limit=60, solve_msg=False)
        s.run()
        self._assert_no_overlap(s, gdf)

    def test_search_packs_at_least_as_tight_without_overlap(self):
        gdf = self._grid()
        plain = Solver(gdf=gdf, time_limit=60, solve_msg=False)
        plain.run()
        searched = Solver(gdf=gdf, time_limit=60, solve_msg=False, search_rounds=2)
        searched.run()
        self.assertLessEqual(searched.objective, plain.objective + 1e-6)
        self._assert_no_overlap(searched, gdf)

    def _assert_no_hexagon_overlap(self, s, gdf):
        # pointy-top hexagons are apart when they are apart along one of the edge normals
        for i in range(len(gdf)):
            for j in range(i + 1, len(gdf)):
                xi, yi = solved_xy(s, i)
                xj, yj = solved_xy(s, j)
                w = gdf.at[i, "geom_size"] + gdf.at[j, "geom_size"]
                apart = max(
                    abs(math.cos(math.radians(a)) * (xj - xi) + math.sin(math.radians(a)) * (yj - yi))
                    for a in (0, 60, 120)
                )
                self.assertGreaterEqual(apart, w - 1e-6)

    def test_hexagons_have_no_overlap(self):
        gdf = self._grid()
        s = Solver(gdf=gdf, time_limit=60, solve_msg=False, shape="hexagon")
        s.run()
        self._assert_no_hexagon_overlap(s, gdf)

    def test_hexagon_search_packs_at_least_as_tight(self):
        gdf = self._grid()
        plain = Solver(gdf=gdf, time_limit=60, solve_msg=False, shape="hexagon")
        plain.run()
        searched = Solver(gdf=gdf, time_limit=60, solve_msg=False, shape="hexagon", search_rounds=1)
        searched.run()
        self.assertLessEqual(searched.objective, plain.objective + 1e-6)
        self._assert_no_hexagon_overlap(searched, gdf)

    def test_hexagon_neighbours_touch_along_a_hexagon_edge(self):
        # two touching shapes side by side end up exactly one hexagon width apart along x
        gdf = gpd.GeoDataFrame(
            {"geom_size": [1.0, 1.0], "_neighbors": ["1", "0"]}, geometry=[Point(0, 0), Point(5, 0)]
        )
        s = Solver(gdf=gdf, time_limit=60, solve_msg=False, shape="hexagon")
        s.run()
        (x0, y0), (x1, y1) = solved_xy(s, 0), solved_xy(s, 1)
        self.assertAlmostEqual(math.hypot(x1 - x0, y1 - y0), 2.0, places=6)

    def test_unknown_shape_raises(self):
        with self.assertRaises(ValueError):
            Solver(gdf=self.gdf, shape="star")

    def test_hexagons_need_mode_five(self):
        with self.assertRaises(ValueError):
            Solver(gdf=self.gdf, mode=1, shape="hexagon")

    def test_default_mode_is_five(self):
        self.assertEqual(Solver(gdf=self.gdf).mode, 5)

    def test_old_modes_warn(self):
        s = Solver(gdf=self.gdf, mode=1, solve_msg=False)
        with self.assertWarns(DeprecationWarning):
            s.run()

    def test_anchor_keeps_shapes_on_the_map(self):
        # Shapes are already far enough apart, so a strong anchor leaves them in place.
        pts = [Point(x * 3.0, y * 3.0) for x in range(3) for y in range(3)]
        gdf = gpd.GeoDataFrame({"geom_size": [1.0] * 9, "_neighbors": [""] * 9}, geometry=pts)
        s = Solver(gdf=gdf, mode=5, time_limit=60, solve_msg=False, anchor=10)
        s.run()
        for i, pt in enumerate(pts):
            self.assertAlmostEqual(s.gdf.at[i, "_x"], pt.x, places=6)
            self.assertAlmostEqual(s.gdf.at[i, "_y"], pt.y, places=6)

    def test_unknown_mode_raises(self):
        s = Solver(gdf=self.gdf, mode=99, solve_msg=False)
        with self.assertRaises(ValueError):
            s.run()

    def test_no_solution_raises_runtime_error(self):
        s = Solver(gdf=self.gdf, mode=1, solve_msg=False)
        s.add_coord_variables()
        with mock.patch.object(s.problem, "solve"):
            with self.assertRaises(RuntimeError):
                s.solve()


if __name__ == "__main__":
    unittest.main()
