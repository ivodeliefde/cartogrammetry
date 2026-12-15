import os
import unittest

import matplotlib

matplotlib.use("Agg")

import geopandas as gpd
import matplotlib.pyplot as plt
from shapely.geometry import Point, box

from cartogrammetry.plot import Map, label_point, nice_ticks, short_number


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


def facecolours(ax):
    return [tuple(c) for coll in ax.collections for c in coll.get_facecolor()]


class ColourTestCase(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_maps_share_one_colour_scale(self):
        # The second map only has the low values: they must keep the colour they have on the first.
        full = make_gdf().assign(value=[1, 2, 3])
        low = full.iloc[:2]
        m = Map(gdfs=[full, low], column="value")
        m.plot()
        self.assertEqual(facecolours(m.ax[0][0])[:2], facecolours(m.ax[0][1]))
        self.assertEqual((m.norm.vmin, m.norm.vmax), (1, 3))

    def test_cmap_and_log_scale(self):
        gdf = make_gdf().assign(value=[1, 10, 100])
        m = Map(gdfs=[gdf], column="value", cmap="YlOrRd", scale="log")
        m.plot()
        self.assertEqual(m.colormap.name, "YlOrRd")
        # on a log scale 10 sits halfway between 1 and 100
        self.assertAlmostEqual(m.norm(10), 0.5)

    def test_log_scale_needs_positive_values(self):
        gdf = make_gdf().assign(value=[0, -1, 0])
        with self.assertRaises(ValueError):
            Map(gdfs=[gdf], column="value", scale="log").plot()

    def test_unknown_scale(self):
        with self.assertRaises(ValueError):
            Map(gdfs=[make_gdf()], column="name", scale="sqrt")

    def test_text_column_is_coloured_by_category(self):
        gdf = make_gdf().assign(kind=["x", "y", "x"])
        m = Map(gdfs=[gdf, gdf.iloc[1:2]], column="kind", cmap="Set2")
        m.plot()
        self.assertEqual(m.categories, ["x", "y"])
        colours = facecolours(m.ax[0][0])
        self.assertEqual(colours[0], colours[2])
        self.assertNotEqual(colours[0], colours[1])
        # "y" keeps its colour on a map without "x"
        self.assertEqual(facecolours(m.ax[0][1]), [colours[1]])

    def test_colour_bar_legend(self):
        gdf = make_gdf().assign(value=[1, 2, 3])
        m = Map(gdfs=[gdf, gdf], column="value", legend=True, legend_title="Value")
        m.plot()
        colourbars = [a for a in m.f.axes if a not in m.ax.flat]
        self.assertEqual(len(colourbars), 1)
        self.assertEqual(colourbars[0].get_xlabel(), "Value")
        # the maps leave room for it at the bottom
        self.assertGreater(m.f.subplotpars.bottom, 0)

    def test_category_legend(self):
        gdf = make_gdf().assign(kind=["x", "y", "x"])
        m = Map(gdfs=[gdf], column="kind", legend=True)
        m.plot()
        legend = m.f.legends[0]
        self.assertEqual([t.get_text() for t in legend.get_texts()], ["x", "y"])
        self.assertEqual(legend.get_title().get_text(), "kind")

    def test_labels_are_dark_on_light_fills_and_light_on_dark(self):
        gdf = make_gdf().assign(value=[0, 1, 2])
        m = Map(gdfs=[gdf], column="value", cmap="Greys", labels="name")
        m.plot()
        colours = [t.get_color() for t in m.ax[0][0].texts]
        self.assertEqual(colours[0], m.label_dark_colour)  # lightest grey
        self.assertEqual(colours[2], m.label_colour)  # black

    def test_label_of_a_ring_sits_on_the_ring(self):
        ring = box(0, 0, 10, 10).difference(box(2, 2, 8, 8))
        self.assertTrue(ring.contains(Point(label_point(ring))))
        self.assertEqual(label_point(box(0, 0, 2, 2)), (1.0, 1.0))

    def test_labels_do_not_change_the_data(self):
        gdf = make_gdf()
        Map(gdfs=[gdf], labels="name").plot()
        self.assertNotIn("geom_size", gdf.columns)


class LegendTicksTestCase(unittest.TestCase):
    def test_short_number(self):
        self.assertEqual(short_number(1500), "1.5k")
        self.assertEqual(short_number(20_000_000), "20M")
        self.assertEqual(short_number(3), "3")

    def test_linear_ticks_are_round_steps(self):
        self.assertEqual(nice_ticks(586_000, 39_400_000), [5e6, 10e6, 15e6, 20e6, 25e6, 30e6, 35e6])

    def test_log_ticks_are_one_two_five(self):
        self.assertEqual(nice_ticks(9_000, 670_000, "log"), [10_000, 20_000, 50_000, 100_000, 200_000, 500_000])

    def test_one_value(self):
        self.assertEqual(nice_ticks(4, 4), [4])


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
