Cartogrammetry |version|
========================

A Python package for creating cartograms from a
`GeoPandas <https://geopandas.org/>`__ GeoDataFrame. Each region becomes a
square, a circle or a hexagon, sized by a column such as population, and placed
so that neighbours stay next to each other. It also makes tile grid maps, where
every region gets one cell of the same size.

.. image:: https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_us_states.png?raw=true
   :alt: US states as a map, as circles, squares and hexagons sized by population, and as a hexagon tile grid

.. image:: https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_nl_zuid_holland.png?raw=true
   :alt: Municipalities of Zuid-Holland as a map, as circles, squares and hexagons sized by area, and as a square tile grid

.. image:: https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_de_states.png?raw=true
   :alt: German states as a map, as circles, squares and hexagons sized by inhabitants, and as a hexagon tile grid, coloured by former East and West Germany

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   usage
   api

Links
-----

* `Source code on GitHub <https://github.com/ivodeliefde/cartogrammetry>`__
* `Package on PyPI <https://pypi.org/project/cartogrammetry/>`__

Indices and tables
------------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
