Usage
=====

Installation
------------

.. code-block:: bash

   pip install cartogrammetry

The `HiGHS <https://highs.dev/>`__ solver comes with it, so nothing else needs
to be installed.

Creating a cartogram
--------------------

.. code-block:: python

   import geopandas as gpd
   from cartogrammetry.create import CircleCartogram, SquareCartogram

   gdf = gpd.read_file("my_regions.shp")
   cartogram = SquareCartogram(gdf=gdf, size_column="population", compactness=10, search_rounds=5)
   cartogram.calculate()
   cartogram.gdf.plot()

Use :class:`~cartogrammetry.create.CircleCartogram` for circles,
:class:`~cartogrammetry.create.SquareCartogram` for squares and
:class:`~cartogrammetry.create.HexagonCartogram` for hexagons. After
``calculate()``, ``cartogram.gdf`` holds one shape per region, with the
columns of the input. Without ``size_column``, each shape is sized by the area
of its region.

Hexagons
--------

Squares are kept apart left-right or up-down. Hexagons are kept apart along one
of their three edge directions (0, 60 or 120 degrees), so neighbours can sit
diagonally against each other, like in a honeycomb. The hexagons are
pointy-top. All settings below work for hexagons too.

Tile grid maps
--------------

:class:`~cartogrammetry.create.GridCartogram` gives every region one cell of
the same size, on a hexagon or square grid. The size of a cell doesn't show a
value, so use colour for that. Small regions get as much room as large ones.

.. code-block:: python

   from cartogrammetry.create import GridCartogram

   grid = GridCartogram(gdf=gdf, tile="hexagon")  # or tile="square"
   grid.calculate()
   grid.gdf.plot(column="population")

How it works:

1. The cell size is chosen so that about as many cells fit inside the outline
   of the map as there are regions. Narrow water, such as between islands and
   the coast, counts as land.
2. Every region gets its own cell. Together, the regions move as little as
   possible: the sum of the squared distances between each region and its cell
   is the smallest. Cells outside the outline are only used when needed, so the
   grid keeps the shape of the map.

Regions on land far from the rest, such as Alaska and Hawaii, stay near their
own place. Leave them out for a compact grid. Neighbours on the map usually,
but not always, touch on the grid.

Coordinate reference system
---------------------------

Use data in a projected CRS (in metres), such as a national grid or an
equal-area projection. The cartogram comes back in the CRS of the input.

If the input is in degrees (for example EPSG:4326), it is solved in Web
Mercator and converted back to degrees, which squeezes circles into ovals and
squares into rectangles. Project it first:

.. code-block:: python

   gdf = gdf.to_crs(5070)  # US Albers equal-area, for the United States

Settings
--------

These apply to the square, circle and hexagon cartograms.

``size_column``
   Numeric column that sets the size of each shape. Defaults to the area of
   each region.

``compactness``
   Also keep the width and height of the layout small. ``10`` works well.
   ``0`` (the default) turns it off.

``search_rounds``
   After solving, try placing each pair of neighbours side by side instead of
   on top of each other (or the other way round), and keep the changes that
   pack tighter. Each round takes about as long as solving once per pair of
   neighbours (a few seconds for 60 shapes), and it usually stops improving
   after about 5 rounds.

``anchor``
   Pull each shape toward its place on the map. ``0`` (the default) turns it
   off.

``time_limit``
   The most seconds a single solve may take. The best solution found by then
   is used.

On the Dutch example, the share of the bounding box that is filled goes from
0.56 (defaults) to 0.61 with ``compactness=10``, and to 0.68 with
``search_rounds=5`` as well.

Modes
-----

Mode 5 is the default: only neighbours are modelled, and overlaps are fixed
afterwards. Modes 1 to 4 are older approaches. They are deprecated and will be
removed in a later version.

==== =========================================================================
Mode What it does
==== =========================================================================
1    Every pair is kept apart along one direction. Quick, but leaves gaps.
2    The solver picks the direction. Quick, but shapes may overlap.
3    Like 2 without overlap. Slow.
4    Like 2, then solved again with the directions fixed.
5    **Default.** Only neighbours are modelled; overlaps are fixed afterwards.
     Quick and the tightest packing.
==== =========================================================================

Plotting
--------

:class:`~cartogrammetry.plot.Map` plots several GeoDataFrames side by side,
two per row, with a title, an optional colour column, labels, and a subtitle
per map:

.. code-block:: python

   import matplotlib.pyplot as plt
   from cartogrammetry.plot import Map

   m = Map(
       gdfs=[gdf, cartogram.gdf],
       title="Population per region",
       column="population",
       labels="name",
       subtitles=["Map", "Squares sized by population"],
   )
   m.plot()
   plt.show()

Each row is as tall as its tallest map. See ``example_US_states.py`` and
``example_NL_municipalities.py`` in the repository for full examples.
