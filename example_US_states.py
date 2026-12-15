import sys
import os
import logging
import geopandas as gpd
import matplotlib.pyplot as plt

from cartogrammetry.create import CircleCartogram, GridCartogram, HexagonCartogram, SquareCartogram
from cartogrammetry.plot import Map


def main():
    """US state population example

    """

    # Log messages to stdout
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stdout,
    )

    # Load the sample dataset: the US states (with DC and Puerto Rico) and their population
    # on 1 July 2024. Data from the US Census Bureau, see sample_data/prepare_sample_data.py.
    us_states_path = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "sample_data", "us_states_2024.gpkg"
    )
    us_states = gpd.read_file(us_states_path)
    # Show only the lower 48 states on the original map (selected while still in degrees).
    lower_48 = us_states.cx[-126:-65, 23:50]
    # The data is in degrees (EPSG:4269). Project it to US Albers equal-area
    # (EPSG:5070), so the circles stay round and sizes are measured in real metres.
    us_states = us_states.to_crs(5070)
    lower_48 = lower_48.to_crs(5070)
    # Inspect the data
    print(us_states.info())

    # Initialize the cartograms, each shape sized by the population of its state.
    circle_cg = CircleCartogram(
        gdf=us_states,
        size_column="pop_2024",
        time_limit=60,  # Maximum seconds per solve.
    )
    square_cg = SquareCartogram(
        gdf=us_states,
        size_column="pop_2024",
        time_limit=60,  # Maximum seconds per solve.
    )
    square2_cg = SquareCartogram(
        gdf=us_states,
        size_column="pop_2024",
        time_limit=60,  # Maximum seconds per solve.
        compactness=10,  # Also keep the layout's width and height small.
        search_rounds=5,  # Try other neighbour placements for a tighter packing.
    )
    hexagon_cg = HexagonCartogram(
        gdf=us_states,
        size_column="pop_2024",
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

    # Plot the original map and the cartograms side by side.
    gdfs = [lower_48, circle_cg.gdf, square_cg.gdf, square2_cg.gdf, hexagon_cg.gdf, grid_cg.gdf]
    m = Map(
        gdfs=gdfs,
        title="Population per US state in 2024",
        column="pop_2024",
        labels="abbr",
        cmap="YlGnBu",  # Any matplotlib colour map.
        legend=True,  # One colour bar for all maps: they share one colour scale.
        legend_title="Population (1 July 2024)",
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
