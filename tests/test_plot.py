import os
import tempfile
import unittest
from unittest import mock

import matplotlib

matplotlib.use("Agg")

import geopandas as gpd
import matplotlib.pyplot as plt
import requests
from shapely.geometry import box

from cartogrammetry.plot import Map


def make_gdf():
    gdf = gpd.GeoDataFrame(
        {"name": ["a", "b", "c"]},
        geometry=[box(0, 0, 1, 1), box(1, 0, 2, 1), box(0, 1, 1, 2)],
    )
    return gdf


class MapPlotTestCase(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def _plot(self, n_maps, labels=None):
        # Font download is skipped: the fallback font path is used instead.
        with mock.patch("cartogrammetry.plot.requests.get", side_effect=OSError("offline")):
            m = Map(gdfs=[make_gdf()] * n_maps, title="t", labels=labels)
            m.plot()
        return m

    def test_one_map_plots(self):
        self._plot(1)

    def test_three_maps_plot_with_empty_grid_cell(self):
        self._plot(3)

    def test_four_maps_plot(self):
        self._plot(4)

    def test_labels_plot(self):
        self._plot(2, labels="name")

    def test_figure_fits_map_shape(self):
        # One map that is twice as tall as wide: the figure should be taller than wide.
        m = self._plot(1)
        m.ax[0][0].set_xlim(0, 1)
        m.ax[0][0].set_ylim(0, 2)
        m.fit_figure()
        width, height = m.f.get_size_inches()
        self.assertGreater(height, width)


class GetFontTestCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.m = Map(gdfs=[make_gdf()])
        self.m.title_font_path = os.path.join(self.tmp.name, "title.ttf")
        self.m.label_font_path = os.path.join(self.tmp.name, "label.ttf")

    def tearDown(self):
        plt.close("all")
        self.tmp.cleanup()

    def test_writes_downloaded_content(self):
        response = mock.Mock(content=b"font-bytes")
        with mock.patch("cartogrammetry.plot.requests.get", return_value=response):
            self.m.get_font()
        with open(self.m.title_font_path, "rb") as f:
            self.assertEqual(f.read(), b"font-bytes")

    def test_http_error_writes_no_file(self):
        response = mock.Mock(content=b"<html>")
        response.raise_for_status.side_effect = requests.HTTPError("404")
        with mock.patch("cartogrammetry.plot.requests.get", return_value=response):
            with self.assertRaises(requests.HTTPError):
                self.m.get_font()
        self.assertFalse(os.path.exists(self.m.title_font_path))

    def test_download_has_timeout(self):
        response = mock.Mock(content=b"x")
        with mock.patch("cartogrammetry.plot.requests.get", return_value=response) as get:
            self.m.get_font()
        self.assertEqual(get.call_args.kwargs.get("timeout"), 10)

    def test_label_font_uses_label_url(self):
        response = mock.Mock(content=b"x")
        with mock.patch("cartogrammetry.plot.requests.get", return_value=response) as get:
            self.m.get_font(title=False)
        self.assertEqual(get.call_args.args[0], self.m.label_font_url)
        self.assertTrue(os.path.exists(self.m.label_font_path))
        self.assertFalse(os.path.exists(self.m.title_font_path))


if __name__ == "__main__":
    unittest.main()
