#!/usr/bin/env python3

"""Module for creating block or circle style cartograms.
"""
import os
import logging
import math
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import matplotlib.patheffects as pe

FONT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")


class Map:
    """Class to plot a map with predefined styling from a geopandas geodataframe.

    :param gdfs: List containing one or more GeoDataFrames with polygon features to plot.
    :param title: Title to add to the plot.
    :param column: Name of dataframe column to use for determining fill colours per feature.
    :param labels: Name of dataframe column to use for adding annotations per feature.
    """

    def __init__(
        self,
        gdfs: list,
        title: str = "Cartogram",
        column: str = None,
        labels: str = None,
    ) -> None:
        """

        :param gdfs:
        :param title:
        :param column:
        :param labels:
        """

        self.gdfs = gdfs
        self.title = title
        self.column = column
        self.labels = labels

        # Plot configuration
        self.ncols = 2
        self.nrows = math.ceil(len(gdfs) / self.ncols)
        self.figsize = (20, 25)
        self.alpha = 0.8

        # Title configuration (fonts are bundled with the package, see cartogrammetry/fonts)
        self.title_font_path = os.path.join(FONT_DIR, "Slabo27px-Regular.ttf")
        self.title_font_size = 35
        self.title_font_properties = fm.FontProperties(fname=self.title_font_path)

        # Label configuration
        self.label_colour = "#EBEBEB"
        self.label_font_path = os.path.join(FONT_DIR, "Quicksand-Regular.ttf")
        self.label_font_size = 6.5
        self.label_font_properties = fm.FontProperties(fname=self.label_font_path)

        # Initialize plot
        self.f, self.ax = plt.subplots(self.nrows, self.ncols, figsize=self.figsize, squeeze=False)

    def create_plot(self, **kwargs):
        """Fill the plot with data from the GeoDataframe(s).
        """
        self.f.suptitle(self.title, fontsize=self.title_font_size, fontproperties=self.title_font_properties)

        c = 0
        for i in range(self.nrows):
            for j in range(self.ncols):
                # Plot Geodataframe with column for fill if present
                if c < len(self.gdfs):
                    if self.column:
                        self.gdfs[c].plot(
                            column=self.column, ax=self.ax[i][j], alpha=self.alpha, **kwargs
                        )
                    else:
                        self.gdfs[c].plot(ax=self.ax[i][j], alpha=self.alpha, **kwargs)

                # Remove the axes
                self.ax[i][j].axis("off")

                c += 1

        self.fit_figure()

    def fit_figure(self):
        """Set the figure height to the shape of the maps, so wide maps don't leave empty bands."""
        ratios = []
        for a in self.ax.flat:
            if a.has_data():
                x0, x1 = a.get_xlim()
                y0, y1 = a.get_ylim()
                aspect = a.get_aspect()
                ratios.append(abs(y1 - y0) / abs(x1 - x0) * (aspect if aspect != "auto" else 1))
        if not ratios:
            return
        width = self.figsize[0]
        title_height = 1.5
        height = width / self.ncols * max(ratios) * self.nrows + title_height
        self.f.set_size_inches(width, height)
        self.f.subplots_adjust(left=0, right=1, bottom=0, top=1 - title_height / height, wspace=0.02, hspace=0.02)

    def add_labels(self):
        """Add labels to the plot.
        """
        c = 0
        for i in range(self.nrows):
            for j in range(self.ncols):
                if c < len(self.gdfs):
                    if not "geom_size" in self.gdfs[c].columns:
                        try:
                            self.gdfs[c]["geom_size"] = self.gdfs[c].geometry.area
                        except:
                            pass
                    self.gdfs[c].apply(
                        lambda x: self.ax[i][j].annotate(
                            text=x[self.labels],
                            xy=x.geometry.centroid.coords[0],
                            ha="center",
                            va="center",
                            color=self.label_colour,
                            fontproperties=self.label_font_properties,
                            fontsize=self.label_font_size + 5 * x["geom_size"] / self.gdfs[c]["geom_size"].median(),
                            path_effects=[pe.withStroke(linewidth=.5, foreground="#939393")]
                        ),
                        axis=1,
                    )
                c += 1

    def plot(self, **kwargs):
        """Return the figure to display it.
        """
        self.create_plot(**kwargs)
        if self.labels:
            self.add_labels()
        return self.f
