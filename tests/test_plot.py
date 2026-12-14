import os
import unittest

import matplotlib

matplotlib.use("Agg")

import geopandas as gpd
import matplotlib.pyplot as plt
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

    def test_rows_fit_their_own_maps(self):
        # A wide map in the top row and a tall one below: the top row should be the shorter one.
        m = self._plot(4)
        for a in m.ax[0]:
            a.set_xlim(0, 2)
            a.set_ylim(0, 1)
        for a in m.ax[1]:
            a.set_xlim(0, 1)
            a.set_ylim(0, 2)
        m.fit_figure()
        top, bottom = m.ax[0][0].get_gridspec().get_height_ratios()
        self.assertAlmostEqual(bottom / top, 4.0)

    def test_subtitles_name_each_map(self):
        m = Map(gdfs=[make_gdf()] * 3, title="t", subtitles=["map", "circles"])
        m.plot()
        titles = [a.get_title() for a in m.ax.flat]
        self.assertEqual(titles, ["map", "circles", "", ""])
        self.assertEqual(m.ax[0][0].title.get_fontsize(), m.subtitle_font_size)
        # the subtitle row leaves room above the maps
        self.assertGreater(m.f.subplotpars.hspace, 0.02)


class FontTestCase(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_fonts_are_bundled_with_the_package(self):
        import cartogrammetry

        package = os.path.dirname(cartogrammetry.__file__)
        m = Map(gdfs=[make_gdf()])
        for path in (m.title_font_path, m.label_font_path):
            self.assertTrue(os.path.exists(path), path)
            self.assertTrue(path.startswith(package), path)

    def test_bundled_fonts_load(self):
        m = Map(gdfs=[make_gdf()])
        self.assertTrue(m.title_font_properties.get_file().endswith("Slabo27px-Regular.ttf"))
        self.assertTrue(m.label_font_properties.get_file().endswith("Quicksand-Regular.ttf"))


if __name__ == "__main__":
    unittest.main()
