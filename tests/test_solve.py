import math
import unittest
from unittest import mock

import pandas as pd
import geopandas as gpd
from shapely import wkt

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

    def test_unknown_mode_raises(self):
        s = Solver(gdf=self.gdf, mode=5, solve_msg=False)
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
