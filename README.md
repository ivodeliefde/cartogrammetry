# Cartogrammetry

A Python package for creating block or circle style cartograms.

![US states](https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_us_states.png?raw=true)
![Dutch municipalities](https://github.com/ivodeliefde/cartogrammetry/blob/main/imgs/readme_nl_municipalities.png?raw=true)

## Installation

```bash
pip install cartogrammetry
```

The solver needs [GLPK](https://www.gnu.org/software/glpk/) (`glpsol`) on your `PATH`, for example `apt install glpk-utils` or `conda install -c conda-forge glpk`.

## Usage

```python
import geopandas as gpd
from cartogrammetry.create import SquareCartogram

gdf = gpd.read_file("my_regions.shp")
cartogram = SquareCartogram(gdf=gdf, size_column="population", mode=5)
cartogram.calculate()
cartogram.gdf.plot()
```

Use `CircleCartogram` for circles. See `example_US_states.py` and `example_NL_municipalities.py` for full examples.

### Modes

| Mode | What it does |
|------|--------------|
| 1 | Every pair is kept apart along one direction. Quick, but leaves gaps. |
| 2 | The solver picks the direction. Quick, but shapes may overlap. |
| 3 | Like 2 without overlap. Slow. |
| 4 | Like 2, then solved again with the directions fixed. |
| 5 | Only neighbours are modelled; overlaps are fixed afterwards. Quick and the tightest packing. **Recommended.** |

Optional settings:

- `compactness`: also keep the width and height of the layout small.
- `anchor`: pull each shape toward its place on the map.

## Documentation

Check out the documentation [here](https://ivodeliefde.github.io/cartogrammetry/).

Check out the latest release on PyPi [here](https://pypi.org/project/cartogrammetry/).
