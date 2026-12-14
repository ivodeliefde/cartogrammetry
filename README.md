# Cartogrammetry

A Python package for creating square, circle or hexagon cartograms, and tile grid maps.

![US states](https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_us_states.png?raw=true)
![Dutch municipalities](https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_nl_municipalities.png?raw=true)

## Installation

```bash
pip install cartogrammetry
```

The [HiGHS](https://highs.dev/) solver comes with it, so nothing else needs to be installed.

## Usage

```python
import geopandas as gpd
from cartogrammetry.create import SquareCartogram

gdf = gpd.read_file("my_regions.shp")
cartogram = SquareCartogram(gdf=gdf, size_column="population", compactness=10, search_rounds=5)
cartogram.calculate()
cartogram.gdf.plot()
```

Use `CircleCartogram` for circles and `HexagonCartogram` for hexagons. To compare maps side by side, `cartogrammetry.plot.Map` plots several GeoDataFrames in a grid, with `subtitles` to say what each one shows. See `example_US_states.py` and `example_NL_municipalities.py` for full examples.

Use data in a projected CRS (in metres), such as a national grid or an equal-area
projection. The cartogram comes back in the CRS of the input. If the input is in
degrees (for example EPSG:4326), it is solved in Web Mercator and converted back
to degrees, which squeezes circles into ovals and squares into rectangles.
Project it first, for example with `gdf.to_crs(5070)` for the United States.

### Tile grid maps

`GridCartogram` gives every region one cell of the same size, on a hexagon or square grid. The size
of a cell doesn't show a value, so use colour for that. Small regions get as much room as large ones.

```python
from cartogrammetry.create import GridCartogram

grid = GridCartogram(gdf=gdf, tile="hexagon")  # or tile="square"
grid.calculate()
grid.gdf.plot(column="population")
```

The grid follows the outline of the map, and each region gets a free cell near its own place.
Regions far from the rest (Alaska, Hawaii) stay where they are, so leave them out for a compact grid.

### Settings

- `compactness`: also keep the width and height of the layout small. `10` works well.
- `search_rounds`: after solving, try placing each pair of neighbours side by side instead of on top of each other (or the other way round), and keep the changes that pack tighter. Each round takes about as long as solving once per pair of neighbours (a few seconds for 60 shapes), and it usually stops improving after about 5 rounds.
- `anchor`: pull each shape toward its place on the map.

On the Dutch example, the share of the bounding box that is filled goes from 0.56 (defaults) to 0.61 with `compactness=10`, and to 0.68 with `search_rounds=5` as well.

### Modes

Mode 5 is the default: only neighbours are modelled, and overlaps are fixed afterwards. Modes 1 to 4 are older approaches. They are deprecated and will be removed in a later version.

| Mode | What it does |
|------|--------------|
| 1 | Every pair is kept apart along one direction. Quick, but leaves gaps. |
| 2 | The solver picks the direction. Quick, but shapes may overlap. |
| 3 | Like 2 without overlap. Slow. |
| 4 | Like 2, then solved again with the directions fixed. |
| 5 | **Default.** Only neighbours are modelled; overlaps are fixed afterwards. Quick and the tightest packing. |

## Documentation

Check out the documentation [here](https://ivodeliefde.github.io/cartogrammetry/).

Check out the latest release on PyPi [here](https://pypi.org/project/cartogrammetry/).
