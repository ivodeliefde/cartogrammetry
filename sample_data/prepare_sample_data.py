"""Download the source data and write the sample datasets used by the examples.

The examples read the GeoPackages in this folder, so you only need this script to
rebuild them, for example when newer figures come out. Run it from the repository root:

    python sample_data/prepare_sample_data.py

Sources:

- US states: Census Bureau cartographic boundaries 2024 (1:5,000,000) and the
  Vintage 2024 population estimates (1 July 2024). Public domain.
- Zuid-Holland municipalities: CBS Wijk- en buurtkaart 2025 via PDOK, population on
  1 January 2025, and the Kadaster province boundaries via PDOK, to select the
  municipalities of Zuid-Holland. CC BY 4.0.
- German states: BKG Verwaltungsgebiete 1:250 000 with population (VG250-EW),
  population on 31 December 2025. © BKG (2026) dl-de/by-2-0
  (https://www.govdata.de/dl-de/by-2-0), data sources:
  https://sgx.geodatenzentrum.de/web_public/gdz/datenquellen/datenquellen_vg_nuts.pdf.
  Changed: only the states layer is kept and the outlines are simplified.
"""
import io
import os
import tempfile
import urllib.request
import zipfile

import geopandas as gpd
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

US_STATES = "https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_state_5m.zip"
US_POPULATION = (
    "https://www2.census.gov/programs-surveys/popest/datasets/2020-2024/state/totals/"
    "NST-EST2024-ALLDATA.csv"
)
NL_MUNICIPALITIES = (
    "https://service.pdok.nl/cbs/wijkenbuurten/2025/wfs/v1_0?service=WFS&version=2.0.0"
    "&request=GetFeature&typeNames=wijkenbuurten:gemeenten&outputFormat=application/json"
)
NL_PROVINCES = (
    "https://service.pdok.nl/kadaster/bestuurlijkegebieden/wfs/v1_0?service=WFS&version=2.0.0"
    "&request=GetFeature&typeNames=bestuurlijkegebieden:Provinciegebied"
    "&outputFormat=application/json"
)
DE_STATES = (
    "https://daten.gdz.bkg.bund.de/produkte/vg/vg250-ew_ebenen_1231/aktuell/"
    "vg250-ew_12-31.utm32s.gpkg.ebenen.zip"
)

US_REGIONS = {1: "Northeast", 2: "Midwest", 3: "South", 4: "West"}

# Short names for the municipalities of Zuid-Holland, to label small shapes.
ZH_ABBREVIATIONS = {
    "'s-Gravenhage": "DHG",
    "Alblasserdam": "ALB",
    "Albrandswaard": "ABW",
    "Alphen aan den Rijn": "AAR",
    "Barendrecht": "BAR",
    "Bodegraven-Reeuwijk": "BOR",
    "Capelle aan den IJssel": "CAP",
    "Delft": "DLF",
    "Dordrecht": "DOR",
    "Goeree-Overflakkee": "GOF",
    "Gorinchem": "GOR",
    "Gouda": "GOU",
    "Hardinxveld-Giessendam": "HAG",
    "Hendrik-Ido-Ambacht": "HIA",
    "Hillegom": "HIL",
    "Hoeksche Waard": "HWA",
    "Kaag en Braassem": "KEB",
    "Katwijk": "KAT",
    "Krimpen aan den IJssel": "KRI",
    "Krimpenerwaard": "KRW",
    "Lansingerland": "LAN",
    "Leiden": "LEI",
    "Leiderdorp": "LDD",
    "Leidschendam-Voorburg": "LVB",
    "Lisse": "LIS",
    "Maassluis": "MSL",
    "Midden-Delfland": "MDF",
    "Molenlanden": "MOL",
    "Nieuwkoop": "NKP",
    "Nissewaard": "NIS",
    "Noordwijk": "NWK",
    "Oegstgeest": "OEG",
    "Papendrecht": "PAP",
    "Pijnacker-Nootdorp": "PIN",
    "Ridderkerk": "RID",
    "Rijswijk (ZH.)": "RIJ",
    "Rotterdam": "RTD",
    "Schiedam": "SDM",
    "Sliedrecht": "SLI",
    "Teylingen": "TEY",
    "Vlaardingen": "VLA",
    "Voorne aan Zee": "VAZ",
    "Voorschoten": "VST",
    "Waddinxveen": "WAD",
    "Wassenaar": "WAS",
    "Westland": "WES",
    "Zoetermeer": "ZTM",
    "Zoeterwoude": "ZWD",
    "Zuidplas": "ZUP",
    "Zwijndrecht": "ZWI",
}

# The states of the former GDR. Berlin was split, so it gets its own category.
DE_EAST = {"BB", "MV", "SN", "ST", "TH"}


def download(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=300) as response:
        return response.read()


def us_states() -> gpd.GeoDataFrame:
    states = gpd.read_file(io.BytesIO(download(US_STATES)))
    population = pd.read_csv(io.BytesIO(download(US_POPULATION)), encoding="latin-1")
    population = population[population.SUMLEV == 40]
    population = population.assign(region=population.REGION.map(US_REGIONS).fillna("Puerto Rico"))
    population = population[["NAME", "region", "POPESTIMATE2024"]].rename(
        columns={"NAME": "name", "POPESTIMATE2024": "pop_2024"}
    )
    states = states.rename(columns={"NAME": "name", "STUSPS": "abbr"})[["abbr", "name", "geometry"]]
    # Inner join: drops the territories without population estimates (Guam and others).
    return states.merge(population, on="name").sort_values("abbr").reset_index(drop=True)


def zuid_holland() -> gpd.GeoDataFrame:
    municipalities = gpd.read_file(io.BytesIO(download(NL_MUNICIPALITIES)))
    provinces = gpd.read_file(io.BytesIO(download(NL_PROVINCES)))
    province = provinces.loc[provinces.naam == "Zuid-Holland"].geometry.iloc[0]
    municipalities = municipalities[municipalities.water == "NEE"]
    inside = municipalities.representative_point().within(province)
    zh = municipalities[inside].rename(
        columns={
            "gemeentecode": "code",
            "gemeentenaam": "name",
            "aantalInwoners": "inhabitants",
            "bevolkingsdichtheidInwonersPerKm2": "density",
            "percentagePersonen65JaarEnOuder": "pct_65_plus",
        }
    )
    zh["abbr"] = zh.name.map(ZH_ABBREVIATIONS)
    missing = zh.loc[zh.abbr.isna(), "name"].tolist()
    if missing:
        raise ValueError(f"No abbreviation for: {missing}")
    columns = ["code", "name", "abbr", "inhabitants", "density", "pct_65_plus", "geometry"]
    return zh[columns].sort_values("code").reset_index(drop=True)


def german_states() -> gpd.GeoDataFrame:
    with tempfile.TemporaryDirectory() as tmp:
        with zipfile.ZipFile(io.BytesIO(download(DE_STATES))) as archive:
            name = next(n for n in archive.namelist() if n.endswith(".gpkg"))
            path = archive.extract(name, tmp)
        states = gpd.read_file(path, layer="vg250_lan")
    # GF 4: land areas only (without the coastal waters and Lake Constance).
    states = states[states.GF == 4].rename(columns={"LKZ": "abbr", "GEN": "name", "EWZ": "inhabitants"})
    states["part"] = [
        "Berlin" if s == "BE" else "Former East" if s in DE_EAST else "Former West" for s in states.abbr
    ]
    states["geometry"] = states.geometry.simplify(100)
    columns = ["abbr", "name", "inhabitants", "part", "geometry"]
    return states[columns].sort_values("abbr").reset_index(drop=True)


def main():
    for name, build in [
        ("us_states_2024.gpkg", us_states),
        ("zuid_holland_municipalities_2025.gpkg", zuid_holland),
        ("german_states_2025.gpkg", german_states),
    ]:
        gdf = build()
        path = os.path.join(HERE, name)
        if os.path.exists(path):
            os.remove(path)
        gdf.to_file(path, driver="GPKG")
        print(f"{name}: {len(gdf)} features, {os.path.getsize(path) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
