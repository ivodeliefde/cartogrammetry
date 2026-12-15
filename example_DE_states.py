import sys
import os
import logging
import geopandas as gpd
import matplotlib.pyplot as plt

from cartogrammetry.create import CircleCartogram, GridCartogram, HexagonCartogram, SquareCartogram
from cartogrammetry.plot import Map


def main():
    """German states example

    """

    # Log messages to stdout
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stdout,
    )

    # Load the sample dataset: the 16 German states and their inhabitants on 31 December 2025,
    # in UTM zone 32N (EPSG:25832). © BKG (2026) dl-de/by-2-0, see sample_data/prepare_sample_data.py.
    de_path = os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "sample_data", "german_states_2025.gpkg"
    )
    de_states = gpd.read_file(de_path)

    # Inspect the data
    print(de_states.info())

    # Initialize the cartograms, each shape sized by the inhabitants of its state.
    circle_cg = CircleCartogram(
        gdf=de_states,
        size_column="inhabitants",
        time_limit=60,  # Maximum seconds per solve.
    )
    square_cg = SquareCartogram(
        gdf=de_states,
        size_column="inhabitants",
        time_limit=60,  # Maximum seconds per solve.
    )
    square2_cg = SquareCartogram(
        gdf=de_states,
        size_column="inhabitants",
        time_limit=60,  # Maximum seconds per solve.
        compactness=10,  # Also keep the layout's width and height small.
        search_rounds=5,  # Try other neighbour placements for a tighter packing.
    )
    hexagon_cg = HexagonCartogram(
        gdf=de_states,
        size_column="inhabitants",
        time_limit=60,  # Maximum seconds per solve.
    )
    # A tile grid gives every state one equal hexagon.
    grid_cg = GridCartogram(gdf=de_states, tile="hexagon")

    # Calculate the cartogram geometries.
    circle_cg.calculate()
    square_cg.calculate()
    square2_cg.calculate()
    hexagon_cg.calculate()
    grid_cg.calculate()

    # Plot the original map and the cartograms side by side.
    gdfs = [de_states, circle_cg.gdf, square_cg.gdf, square2_cg.gdf, hexagon_cg.gdf, grid_cg.gdf]
    m = Map(
        gdfs=gdfs,
        title="Inhabitants per German state in 2025",
        # A column with text is coloured by category: here the former East and West Germany.
        column="part",
        labels="abbr",
        cmap="Set2",  # A colour map with a fixed list of colours suits categories.
        legend=True,
        legend_title="Part of Germany before 1990",
        subtitles=[
            "Map",
            "Circles sized by inhabitants",
            "Squares sized by inhabitants",
            "Compact squares (compactness=10, search_rounds=5)",
            "Hexagons sized by inhabitants",
            "Hexagon tile grid (one tile per state)",
        ],
    )
    m.plot()
    plt.show()


if __name__ == "__main__":
    sys.exit(main())
