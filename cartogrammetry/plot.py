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
    :param subtitles: One title per map, in the same order as gdfs, to say what each map shows.
    """

    def __init__(
        self,
        gdfs: list,
        title: str = "Cartogram",
        column: str = None,
        labels: str = None,
        subtitles: list = None,
    ) -> None:
        """

        :param gdfs:
        :param title:
        :param column:
        :param labels:
        :param subtitles:
        """

        self.gdfs = gdfs
        self.title = title
        self.column = column
        self.labels = labels
        self.subtitles = subtitles or []

        # Plot configuration
        self.ncols = 2
        self.nrows = math.ceil(len(gdfs) / self.ncols)
        self.figsize = (20, 25)
        self.alpha = 0.8

        # Title configuration (fonts are bundled with the package, see cartogrammetry/fonts)
        self.title_font_path = os.path.join(FONT_DIR, "Slabo27px-Regular.ttf")
        self.title_font_size = 35
        self.title_font_properties = fm.FontProperties(fname=self.title_font_path)
        self.subtitle_font_size = 20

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

                if c < len(self.subtitles) and self.subtitles[c]:
                    # fontproperties carries its own size, so set the size on a copy
                    font = self.title_font_properties.copy()
                    font.set_size(self.subtitle_font_size)
                    self.ax[i][j].set_title(self.subtitles[c], fontproperties=font)

                # Remove the axes
                self.ax[i][j].axis("off")

                c += 1

        self.fit_figure()

    def fit_figure(self):
        """Set the figure height to the shape of the maps, so wide maps don't leave empty bands.

        Each row is as tall as its tallest map, so one tall map doesn't stretch every row.
        """
        row_ratios = []
        for row in self.ax:
            ratios = []
            for a in row:
                if a.has_data():
                    x0, x1 = a.get_xlim()
                    y0, y1 = a.get_ylim()
                    aspect = a.get_aspect()
                    ratios.append(abs(y1 - y0) / abs(x1 - x0) * (aspect if aspect != "auto" else 1))
            row_ratios.append(max(ratios) if ratios else 0)
        if not any(row_ratios):
            return
        # a row without maps keeps the height of an average row
        fill = sum(row_ratios) / sum(1 for r in row_ratios if r)
        row_ratios = [r or fill for r in row_ratios]
        width = self.figsize[0]
        title_height = 1.5
        # room above every row for the subtitles
        subtitle_height = 0.6 if any(self.subtitles) else 0.0
        row_heights = [width / self.ncols * r for r in row_ratios]
        height = sum(row_heights) + title_height + subtitle_height * self.nrows
        self.ax[0][0].get_gridspec().set_height_ratios(row_ratios)
        self.f.set_size_inches(width, height)
        # hspace is a fraction of the average row height
        hspace = 0.02 + subtitle_height / (sum(row_heights) / len(row_heights))
        top = 1 - (title_height + subtitle_height) / height
        self.f.subplots_adjust(left=0, right=1, bottom=0, top=top, wspace=0.02, hspace=hspace)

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
