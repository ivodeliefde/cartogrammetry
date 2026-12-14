import math
import unittest

import pandas as pd
from shapely.geometry import Point

from cartogrammetry.create import create_hexagon, create_square


class CreateSquareTestCase(unittest.TestCase):
    def test_square_has_expected_area(self):
        row = pd.Series({"geometry": Point(0, 0), "geom_size": 2})
        self.assertAlmostEqual(create_square(row).area, 16.0)

    def test_square_is_centred_on_point(self):
        row = pd.Series({"geometry": Point(10, 20), "geom_size": 1})
        centroid = create_square(row).centroid
        self.assertAlmostEqual(centroid.x, 10.0)
        self.assertAlmostEqual(centroid.y, 20.0)

    def test_square_has_four_corners(self):
        row = pd.Series({"geometry": Point(0, 0), "geom_size": 1})
        self.assertEqual(len(create_square(row).exterior.coords), 5)


class CreateHexagonTestCase(unittest.TestCase):
    def test_hexagon_has_expected_area(self):
        # a regular hexagon with apothem a has area 2 * sqrt(3) * a^2
        row = pd.Series({"geometry": Point(0, 0), "geom_size": 2})
        self.assertAlmostEqual(create_hexagon(row).area, 2 * math.sqrt(3) * 4)

    def test_hexagon_is_centred_and_pointy_top(self):
        row = pd.Series({"geometry": Point(10, 20), "geom_size": 1})
        hexagon = create_hexagon(row)
        self.assertEqual(len(hexagon.exterior.coords), 7)
        self.assertAlmostEqual(hexagon.centroid.x, 10.0)
        self.assertAlmostEqual(hexagon.centroid.y, 20.0)
        minx, miny, maxx, maxy = hexagon.bounds
        # flat sides left and right (width 2 * apothem), points at the top and bottom
        self.assertAlmostEqual(maxx - minx, 2.0)
        self.assertAlmostEqual(maxy - miny, 4 / math.sqrt(3))


if __name__ == "__main__":
    unittest.main()
