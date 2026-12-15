#!/usr/bin/env python3

"""Module for creating block or circle style cartograms.
"""
import os
import logging
import math
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib import colormaps
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Colormap, LogNorm, Normalize, to_rgba
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, NullLocator
import pandas as pd

FONT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")


def short_number(x: float) -> str:
    """Write a number short, for a legend: 1,500 as 1.5k and 20,000,000 as 20M."""
    for limit, suffix in ((1e9, "B"), (1e6, "M"), (1e3, "k")):
        if abs(x) >= limit:
            return f"{x / limit:.3g}{suffix}"
    return f"{x:.3g}"


def nice_ticks(vmin: float, vmax: float, scale: str = "linear", n: int = 8) -> list:
    """Round tick values between vmin and vmax: about n steps of 1, 2 or 5 times a power of ten,
    or on a log scale 1, 2 and 5 times every power of ten."""
    if vmax <= vmin:
        return [vmin]
    if scale == "log":
        ticks = []
        for power in range(math.floor(math.log10(vmin)), math.ceil(math.log10(vmax)) + 1):
            ticks += [m * 10**power for m in (1, 2, 5)]
        ticks = [t for t in ticks if vmin <= t <= vmax]
        # keep only the powers of ten if there are too many ticks
        return ticks if len(ticks) <= 2 * n else [t for t in ticks if math.log10(t).is_integer()]
    raw = (vmax - vmin) / n
    power = 10 ** math.floor(math.log10(raw))
    step = next(m * power for m in (1, 2, 5, 10) if m * power >= raw)
    first = math.ceil(vmin / step) * step
    return [first + k * step for k in range(int((vmax - first) / step + 1e-9) + 1)]


def label_point(geometry) -> tuple:
    """Where to put a label: the centroid, or a point inside the shape when the centroid falls
    outside it (a ring such as Brandenburg around Berlin, or a curved coast)."""
    centroid = geometry.centroid
    if geometry.contains(centroid):
        return centroid.coords[0]
    return geometry.representative_point().coords[0]


class Map:
    """Class to plot a map with predefined styling from a geopandas geodataframe.

    :param gdfs: List containing one or more GeoDataFrames with polygon features to plot.
    :param title: Title to add to the plot.
    :param column: Name of dataframe column to use for determining fill colours per feature.
    :param labels: Name of dataframe column to use for adding annotations per feature.
    :param subtitles: One title per map, in the same order as gdfs, to say what each map shows.
    :param cmap: Colour map for the column: a matplotlib name such as "viridis" or "YlOrRd",
        or a Colormap. Defaults to "viridis" for numbers and "tab10" for categories.
    :param scale: "linear" or "log": how numbers map to colours. Use "log" when a few large
        values would make all others look the same. Log needs values above zero.
    :param legend: Add one legend for all maps below them: a colour bar for numbers, or a
        coloured box per category for text.
    :param legend_title: Title of the legend. Defaults to the column name.

    All maps share one colour scale, so a colour means the same value on every map.
    A column with text (or True/False) is coloured by category.
    """

    def __init__(
        self,
        gdfs: list,
        title: str = "Cartogram",
        column: str = None,
        labels: str = None,
        subtitles: list = None,
        cmap=None,
        scale: str = "linear",
        legend: bool = False,
        legend_title: str = None,
    ) -> None:
        """

        :param gdfs:
        :param title:
        :param column:
        :param labels:
        :param subtitles:
        :param cmap:
        :param scale:
        :param legend:
        :param legend_title:
        """
        if scale not in ("linear", "log"):
            raise ValueError(f"scale must be 'linear' or 'log', not {scale!r}")

        self.gdfs = gdfs
        self.title = title
        self.column = column
        self.labels = labels
        self.subtitles = subtitles or []
        self.cmap = cmap
        self.scale = scale
        self.legend = legend
        self.legend_title = legend_title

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

        # Legend configuration (height in inches, below the maps)
        self.legend_height = 1.2
        self.legend_font_size = 16

        # Label configuration
        self.label_colour = "#EBEBEB"
        self.label_dark_colour = "#262626"
        self.label_font_path = os.path.join(FONT_DIR, "Quicksand-Regular.ttf")
        self.label_font_size = 6.5
        self.label_font_properties = fm.FontProperties(fname=self.label_font_path)

        # Initialize plot
        self.f, self.ax = plt.subplots(self.nrows, self.ncols, figsize=self.figsize, squeeze=False)

    def create_plot(self, **kwargs):
        """Fill the plot with data from the GeoDataframe(s).
        """
        self.f.suptitle(self.title, fontsize=self.title_font_size, fontproperties=self.title_font_properties)
        self._set_colours()

        c = 0
        for i in range(self.nrows):
            for j in range(self.ncols):
                # Plot Geodataframe with column for fill if present
                if c < len(self.gdfs):
                    self._plot_gdf(self.gdfs[c], self.ax[i][j], **kwargs)

                if c < len(self.subtitles) and self.subtitles[c]:
                    # fontproperties carries its own size, so set the size on a copy
                    font = self.title_font_properties.copy()
                    font.set_size(self.subtitle_font_size)
                    self.ax[i][j].set_title(self.subtitles[c], fontproperties=font)

                # Remove the axes
                self.ax[i][j].axis("off")

                c += 1

        self.fit_figure()
        if self.legend and self.column:
            self.add_legend()

    def is_categorical(self) -> bool:
        """Whether the colour column holds categories (text or True/False) rather than numbers."""
        values = pd.concat([gdf[self.column] for gdf in self.gdfs])
        return not pd.api.types.is_numeric_dtype(values) or pd.api.types.is_bool_dtype(values)

    def _set_colours(self):
        """Set one colour scale for all maps, so a colour means the same on every map."""
        self.norm = None
        self.categories = None
        if not self.column:
            self.colormap = None
            return
        categorical = self.is_categorical()
        cmap = self.cmap or ("tab10" if categorical else "viridis")
        self.colormap = cmap if isinstance(cmap, Colormap) else colormaps[cmap]
        values = pd.concat([gdf[self.column] for gdf in self.gdfs]).dropna()
        if categorical:
            self.categories = sorted(values.unique(), key=str)
            return
        if self.scale == "log":
            values = values[values > 0]
            if values.empty:
                raise ValueError(f"scale='log' needs values above zero in {self.column!r}")
            self.norm = LogNorm(vmin=values.min(), vmax=values.max())
        else:
            self.norm = Normalize(vmin=values.min(), vmax=values.max())

    def category_colour(self, category):
        """The colour of a category: evenly spread over the colour map, or one by one
        for a colour map with a fixed list of colours, such as "tab10" or "Set2"."""
        k = self.categories.index(category)
        n = len(self.categories)
        if getattr(self.colormap, "colors", None) is not None and n <= self.colormap.N:
            return self.colormap(k)
        return self.colormap(k / max(n - 1, 1))

    def _plot_gdf(self, gdf, ax, **kwargs):
        if not self.column:
            gdf.plot(ax=ax, alpha=self.alpha, **kwargs)
        elif self.categories is not None:
            colours = [self.category_colour(v) if pd.notna(v) else "lightgrey" for v in gdf[self.column]]
            gdf.plot(ax=ax, color=colours, alpha=self.alpha, **kwargs)
        else:
            gdf.plot(column=self.column, ax=ax, cmap=self.colormap, norm=self.norm, alpha=self.alpha, **kwargs)

    def add_legend(self):
        """Add one legend below the maps: a colour bar for numbers, or a box per category."""
        font = self.label_font_properties.copy()
        font.set_size(self.legend_font_size)
        title = self.legend_title if self.legend_title is not None else self.column
        height = self.f.get_size_inches()[1]
        if self.categories is not None:
            handles = [
                Patch(facecolor=self.category_colour(c), alpha=self.alpha, label=str(c))
                for c in self.categories
            ]
            title_font = font.copy()
            title_font.set_size(self.legend_font_size + 2)
            self.f.legend(
                handles=handles,
                loc="lower center",
                bbox_to_anchor=(0.5, 0.1 / height),
                ncol=min(len(handles), 6),
                frameon=False,
                prop=font,
                title=title,
                title_fontproperties=title_font,
            )
        else:
            # a bar of 40% of the width, centred, in the room fit_figure left at the bottom
            bar = 0.3 / height
            cax = self.f.add_axes([0.3, (self.legend_height - 0.3) / height - bar, 0.4, bar])
            colourbar = self.f.colorbar(
                ScalarMappable(norm=self.norm, cmap=self.colormap),
                cax=cax,
                orientation="horizontal",
                alpha=self.alpha,
            )
            colourbar.outline.set_visible(False)
            colourbar.set_label(title, fontproperties=font)
            colourbar.ax.xaxis.set_label_position("top")
            colourbar.ax.xaxis.set_minor_locator(NullLocator())
            colourbar.set_ticks(nice_ticks(self.norm.vmin, self.norm.vmax, self.scale))
            colourbar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: short_number(x)))
            for tick in colourbar.ax.get_xticklabels():
                tick.set_fontproperties(font)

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
        legend_height = self.legend_height if self.legend and self.column else 0.0
        height = sum(row_heights) + title_height + subtitle_height * self.nrows + legend_height
        self.ax[0][0].get_gridspec().set_height_ratios(row_ratios)
        self.f.set_size_inches(width, height)
        # hspace is a fraction of the average row height
        hspace = 0.02 + subtitle_height / (sum(row_heights) / len(row_heights))
        top = 1 - (title_height + subtitle_height) / height
        bottom = legend_height / height
        self.f.subplots_adjust(left=0, right=1, bottom=bottom, top=top, wspace=0.02, hspace=hspace)

    def fill_colour(self, value):
        """The fill colour of a shape with this value in the colour column, as RGBA."""
        if not self.column or pd.isna(value):
            return to_rgba("C0") if not self.column else to_rgba("lightgrey")
        if self.categories is not None:
            return to_rgba(self.category_colour(value))
        return self.colormap(self.norm(value))

    def label_colour_on(self, fill) -> str:
        """Dark text on a light fill and light text on a dark fill, so labels stay readable."""
        # the fill is drawn with alpha over a white background
        r, g, b = (self.alpha * c + (1 - self.alpha) for c in fill[:3])
        luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
        return self.label_dark_colour if luminance > 0.5 else self.label_colour

    def add_labels(self):
        """Add labels to the plot.

        Labels grow with their shape, and are dark on light colours and light on dark colours.
        """
        for gdf, ax in zip(self.gdfs, self.ax.flat):
            # geom_size is set by the cartograms; for other maps use the area
            sizes = gdf["geom_size"] if "geom_size" in gdf.columns else gdf.geometry.area
            median = sizes.median()
            for k, (_, row) in enumerate(gdf.iterrows()):
                colour = self.label_colour_on(self.fill_colour(row[self.column] if self.column else None))
                ax.annotate(
                    text=row[self.labels],
                    xy=label_point(row.geometry),
                    ha="center",
                    va="center",
                    color=colour,
                    fontproperties=self.label_font_properties,
                    fontsize=self.label_font_size + 5 * sizes.iloc[k] / median,
                                    )

    def plot(self, **kwargs):
        """Return the figure to display it.
        """
        self.create_plot(**kwargs)
        if self.labels:
            self.add_labels()
        return self.f
