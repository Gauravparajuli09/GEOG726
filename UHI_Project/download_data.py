"""
Download the project layers from Google Earth Engine into Datasets/.

You only need this if Datasets/ is missing. The notebook itself reads Datasets/ and
does not need Earth Engine. Requirements: an Earth Engine account and `pip install earthengine-api`.

Steps
1. Find every Landsat 8/9 scene (path 24, row 36) from May to August, 2013-2026.
2. Mask clouds and shadows (QA_PIXEL bits 3 and 4) and keep scenes that are at least 50% clear over the county.
3. For each summer, take the median of the kept scenes and save LST (deg C) and NDVI as a GeoTIFF.
4. Save the Annual NLCD map of each year, grouped into 5 classes.
Run from the UHI_Project folder:  python download_data.py
"""
import json
from pathlib import Path

import ee
import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio.transform import from_origin

GEE_PROJECT = "striking-berm-241917"     # change to your own Earth Engine project
YEARS = range(2013, 2027)
CRS, RES = "EPSG:32615", 30              # UTM zone 15N, 30 m
DATA = Path("Datasets")
NLCD_ID = "projects/sat-io/open-datasets/USGS/ANNUAL_NLCD/LANDCOVER"
CLASS_CODES = [[41, 42, 43, 52, 90], [71, 81, 82, 95], [31], [11], [21, 22, 23, 24]]   # 0-4, same order as the notebook

# Boundaries (made once from the original shapefiles in Datasets/Boundary)
for sub in ["Boundary", "Landsat", "NLCD"]:
    (DATA / sub).mkdir(parents=True, exist_ok=True)
county_file, city_file = DATA / "Boundary" / "pulaski_county.gpkg", DATA / "Boundary" / "little_rock.gpkg"
if not county_file.exists():
    gpd.read_file("Datasets/Boundary/Pulaski_Boundary.shp").to_crs(CRS).to_file(county_file)
if not city_file.exists():
    county_tmp = gpd.read_file(county_file)
    gpd.read_file("Datasets/Boundary/Little_Rock_Boundary.shp").to_crs(CRS).dissolve().clip(county_tmp).to_file(city_file)
county = gpd.read_file(county_file)

# 30 m grid around the county (1 km margin), snapped to 30 m
x0, y0, x1, y1 = county.total_bounds
x0, y0 = np.floor((x0 - 1000) / RES) * RES, np.floor((y0 - 1000) / RES) * RES
x1, y1 = np.ceil((x1 + 1000) / RES) * RES, np.ceil((y1 + 1000) / RES) * RES
W, H = int((x1 - x0) / RES), int((y1 - y0) / RES)
TRANSFORM = from_origin(x0, y1, RES, RES)

ee.Initialize(project=GEE_PROJECT)       # run ee.Authenticate() once before, if needed
aoi = ee.Geometry(json.loads(county.to_crs(4326).dissolve().to_json())["features"][0]["geometry"])


def prep(img):
    """Cloud/shadow mask, scale factors, and the clear share of the county."""
    qa = img.select("QA_PIXEL")
    clear = qa.bitwiseAnd(1 << 3).eq(0).And(qa.bitwiseAnd(1 << 4).eq(0))
    sr = img.select("SR_B.").multiply(0.0000275).add(-0.2)
    st = img.select("ST_B10").multiply(0.00341802).add(149.0)          # Kelvin
    img = img.addBands(sr, None, True).addBands(st, None, True).updateMask(clear).clip(aoi)
    valid = img.select("ST_B10").mask().reduceRegion(ee.Reducer.mean(), aoi, 90, maxPixels=1e9, tileScale=4)
    return img.set("valid_frac", valid.get("ST_B10"))


def pixels(image, nodata):
    """Download one band on the project grid as a numpy array."""
    grid = {"dimensions": {"width": W, "height": H},
            "affineTransform": {"scaleX": RES, "shearX": 0, "translateX": x0, "shearY": 0, "scaleY": -RES, "translateY": y1},
            "crsCode": CRS}
    arr = ee.data.computePixels({"expression": image.unmask(nodata), "fileFormat": "NUMPY_NDARRAY", "grid": grid})
    return np.array(arr[arr.dtype.names[0]])


def write(path, bands, dtype, nodata, scales=None):
    profile = dict(driver="GTiff", width=W, height=H, count=len(bands), dtype=dtype, crs=CRS,
                   transform=TRANSFORM, nodata=nodata, compress="deflate", predictor=2)
    with rasterio.open(path, "w", **profile) as dst:
        for i, b in enumerate(bands, start=1):
            dst.write(b.astype(dtype), i)
        if scales:
            dst.scales = scales


landsat = (ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"))
           .filter(ee.Filter.eq("WRS_PATH", 24)).filter(ee.Filter.eq("WRS_ROW", 36))
           .filterDate("2013-01-01", "2027-01-01").filter(ee.Filter.calendarRange(5, 8, "month"))
           .map(prep))

# 1) scene list
rows = []
for y in YEARS:
    fc = landsat.filter(ee.Filter.calendarRange(y, y, "year")).map(lambda img: ee.Feature(None, {
        "id": img.get("system:index"), "time": img.get("system:time_start"), "satellite": img.get("SPACECRAFT_ID"),
        "scene_cloud": img.get("CLOUD_COVER"), "valid_frac": img.get("valid_frac")}))
    rows += [f["properties"] for f in fc.getInfo()["features"]]
scenes = pd.DataFrame(rows)
scenes["date"] = pd.to_datetime(scenes.pop("time"), unit="ms").dt.date
scenes["year"] = pd.to_datetime(scenes["date"]).dt.year
scenes["kept"] = scenes["valid_frac"] >= 0.5
scenes.sort_values("date").to_csv(DATA / "landsat_scenes.csv", index=False)
kept_ids = scenes.loc[scenes["kept"], "id"].tolist()

# 2) summer median composites: LST (deg C x 100) and NDVI (x 10000)
for y in sorted(scenes.loc[scenes["kept"], "year"].unique()):
    comp = (landsat.filter(ee.Filter.inList("system:index", kept_ids))
            .filter(ee.Filter.calendarRange(int(y), int(y), "year")).median())
    lst = comp.select("ST_B10").subtract(273.15).multiply(100).round().toInt16()
    ndvi = comp.normalizedDifference(["SR_B5", "SR_B4"]).multiply(10000).round().toInt16()
    write(DATA / "Landsat" / f"landsat_summer_{y}.tif", [pixels(lst, -32768), pixels(ndvi, -32768)],
          "int16", -32768, scales=(0.01, 0.0001))
    print(f"Landsat {y} saved")

# 3) Annual NLCD grouped into 5 classes
src = [c for codes in CLASS_CODES for c in codes]
dst = [i for i, codes in enumerate(CLASS_CODES) for _ in codes]
for y in range(2013, 2026):
    img = ee.ImageCollection(NLCD_ID).filter(ee.Filter.stringContains("system:index", str(y))).first()
    write(DATA / "NLCD" / f"nlcd_grouped_{y}.tif", [pixels(img.select(0).remap(src, dst).clip(aoi).toUint8(), 255)], "uint8", 255)
    print(f"NLCD {y} saved")
