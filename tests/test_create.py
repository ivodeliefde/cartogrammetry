import unittest

import pandas as pd
from shapely.geometry import Point

from cartogrammetry.create import create_square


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


if __name__ == "__main__":
    unittest.main()
