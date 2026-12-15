import sys
import os
import logging
import geopandas as gpd
import matplotlib.pyplot as plt

from cartogrammetry.create import CircleCartogram, GridCartogram, HexagonCartogram, SquareCartogram
from cartogrammetry.plot import Map


def main():
    """Municipalities of Zuid-Holland example

    """

    # Log messages to stdout
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stdout,
    )

    # Load the sample dataset: the 50 municipalities of the province of Zuid-Holland and their
    # inhabitants on 1 January 2025. Data from CBS and Kadaster (via PDOK), in the Dutch national
    # grid (EPSG:28992), see sample_data/prepare_sample_data.py.
    zh_path = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "sample_data",
        "zuid_holland_municipalities_2025.gpkg",
    )
    zh_muni = gpd.read_file(zh_path)

    # Inspect the data
    print(zh_muni.info())

    # Initialize the cartograms. Without size_column, each shape is sized by its area.
    circle_cg = CircleCartogram(
        gdf=zh_muni,
        time_limit=60,  # Maximum seconds per solve.
    )
    square_cg = SquareCartogram(
        gdf=zh_muni,
        time_limit=60,  # Maximum seconds per solve.
    )
    square2_cg = SquareCartogram(
        gdf=zh_muni,
        time_limit=60,  # Maximum seconds per solve.
        compactness=10,  # Also keep the layout's width and height small.
        search_rounds=5,  # Try other neighbour placements for a tighter packing.
    )
    hexagon_cg = HexagonCartogram(
        gdf=zh_muni,
        time_limit=60,  # Maximum seconds per solve.
    )
    # A tile grid gives every municipality one equal square; the colour shows the inhabitants.
    grid_cg = GridCartogram(gdf=zh_muni, tile="square")

    # Calculate the cartogram geometries.
    circle_cg.calculate()
    square_cg.calculate()
    square2_cg.calculate()
    hexagon_cg.calculate()
    grid_cg.calculate()

    # Plot the original map and the cartograms side by side.
    gdfs = [zh_muni, circle_cg.gdf, square_cg.gdf, square2_cg.gdf, hexagon_cg.gdf, grid_cg.gdf]
    m = Map(
        gdfs=gdfs,
        title="Municipalities of Zuid-Holland",
        column="inhabitants",
        labels="abbr",  # Three letter abbreviations, see sample_data/prepare_sample_data.py.
        cmap="viridis",
        # A log scale, so that Rotterdam and The Hague don't make all other municipalities look the same.
        scale="log",
        legend=True,
        legend_title="Inhabitants (1 January 2025, log scale)",
        subtitles=[
            "Map",
            "Circles sized by area",
            "Squares sized by area",
            "Compact squares (compactness=10, search_rounds=5)",
            "Hexagons sized by area",
            "Square tile grid (one tile per municipality)",
        ],
    )
    m.plot()
    plt.show()


if __name__ == "__main__":
    sys.exit(main())
