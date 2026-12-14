import sys
import os
import logging
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt

for name in logging.root.manager.loggerDict:
    logging.getLogger(name).setLevel(logging.ERROR)

from cartogrammetry.create import CircleCartogram, GridCartogram, HexagonCartogram, SquareCartogram
from cartogrammetry.plot import Map


def main():
    """US state population example

    """

    # Log messages to stdout
    logging.basicConfig(
        level=logging.DEBUG,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stdout,
    )

    # Load the sample dataset: the US states and their corresponding population number.
    # (data from https://www.census.gov/)
    base_dir = os.path.dirname(os.path.abspath(__file__))
    us_states_path = os.path.join(base_dir, "sample_data", "cb_2018_us_state_5m.shp")
    us_pop_path = os.path.join(base_dir, "sample_data", "nst-est2019-01.xlsx")
    us_states = gpd.read_file(us_states_path)
    us_inhab = pd.read_excel(us_pop_path, skiprows=3, engine="openpyxl").add_prefix(
        "pop_"
    )
    # Tidy up rows and column names
    us_inhab.rename(columns={us_inhab.columns[0]: "NAME"}, inplace=True)
    us_inhab.NAME = us_inhab.NAME.str.replace(".", "")
    # Join population numbers and us state geometries.
    us_states = us_states.merge(us_inhab, on="NAME").reset_index()
    # Show only the lower 48 states on the original map (selected while still in degrees).
    lower_48 = us_states.cx[-126:-65, 23:50]
    # The shapefile is in degrees (EPSG:4269). Project it to US Albers equal-area
    # (EPSG:5070), so the circles stay round and sizes are measured in real metres.
    us_states = us_states.to_crs(5070)
    lower_48 = lower_48.to_crs(5070)
    # Inspect the data
    print(us_states.info())

    # Initialize a circle style cartogram for inhabitants per state in 2019.
    circle_cg = CircleCartogram(
        gdf=us_states,
        size_column="pop_2019",
        time_limit=60,  # Maximum seconds per solve.
    )
    square_cg = SquareCartogram(
        gdf=us_states,
        size_column="pop_2019",
        time_limit=60,  # Maximum seconds per solve.
    )
    square2_cg = SquareCartogram(
        gdf=us_states,
        size_column="pop_2019",
        time_limit=60,  # Maximum seconds per solve.
        compactness=10,  # Also keep the layout's width and height small.
        search_rounds=5,  # Try other neighbour placements for a tighter packing.
    )
    hexagon_cg = HexagonCartogram(
        gdf=us_states,
        size_column="pop_2019",
        time_limit=60,  # Maximum seconds per solve.
    )
    # A tile grid gives every state one equal hexagon; the population shows only in the colour.
    # It uses the lower 48 states, because Alaska, Hawaii and Puerto Rico would sit far away.
    grid_cg = GridCartogram(gdf=lower_48, tile="hexagon")

    # Calculate the cartogram geometries.
    circle_cg.calculate()
    square_cg.calculate()
    square2_cg.calculate()
    hexagon_cg.calculate()
    grid_cg.calculate()

    # Plot both the original map and the cartogram side by side.
    gdfs = [lower_48, circle_cg.gdf, square_cg.gdf, square2_cg.gdf, hexagon_cg.gdf, grid_cg.gdf]
    m = Map(
        gdfs=gdfs,
        title="Population per US State in 2019",
        column="pop_2019",
        labels="STUSPS",
        subtitles=[
            "Map (lower 48 states)",
            "Circles sized by population",
            "Squares sized by population",
            "Compact squares (compactness=10, search_rounds=5)",
            "Hexagons sized by population",
            "Hexagon tile grid (lower 48, one tile per state)",
        ],
    )
    m.plot()
    plt.show()


if __name__ == "__main__":
    sys.exit(main())
