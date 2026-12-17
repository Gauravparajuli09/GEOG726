# Surface Urban Heat Island of Little Rock, Arkansas (2013–2026)

Gaurav Parajuli, MS in Geography · GEOG 726 Remote Sensing · Final project

This project measures how much hotter Little Rock is than the rural rest of Pulaski County in summer. It uses 14 summers of Landsat 8/9 land surface temperature (LST), USGS Annual NLCD land cover and NOAA air temperature.

**Main result:** Little Rock's surface is on average **8.2 °F hotter** than the rural county, in all 14 summers. Built-up land is 12.3 °F hotter than dense vegetation.

**Complete project folder on GitHub:** https://github.com/Gauravparajuli09/GEOG726/tree/master/UHI_Project

## How to run
1. Install the packages: `pip install -r requirements.txt`
2. Open `UHI_Pulaski_Analysis.ipynb` in Jupyter and run all cells (a few minutes).

All inputs are already in `Datasets/`, so no Earth Engine account is needed. `download_data.py` shows how `Datasets/` was created from Google Earth Engine.

## Folders
| Folder / file | Contents |
|---|---|
| `UHI_Pulaski_Analysis.ipynb` | The analysis, with explanations and outputs |
| `download_data.py` | Earth Engine download of the Landsat and NLCD layers |
| `Datasets/` | Boundaries, yearly Landsat LST/NDVI composites, NLCD land cover, scene list, NOAA air temperature |
| `Figures/` | All figures (PNG) |
| `Tables/` | All results (CSV) |
