"""Download the open inputs for Chrissiesmeer revisited.

Digital Earth Africa (no login), read from Cloud-Optimised GeoTIFFs and cut to the
pans with a 3 km margin, in EPSG:6933 (equal area) at 30 m:
  * Water Observations from Space (WOfS): annual frequency 1990-2024, all-time
    frequency, and the single Landsat 8 scenes from the 13 dates of the 2016
    honours study (path 169).
  * Sentinel-2 annual GeoMAD 2017 and 2024: green, NIR and SWIR at 10 m, for the
    same water index (NDWI) the honours study used, but sharper.
TerraClimate monthly rainfall at Lake Chrissie, 1985-2024.
Landsat fractional cover (bare ground) 1990-2024 at 60 m around the mines.
Global mining polygons v2 (Maus et al. 2022) and the WRI Global Power Plant
Database, cut to the Highveld.

Needs GDAL only: python-qgis-ltr scripts/fetch_inputs.py
"""

import csv
import io
import json
import os
import time
import urllib.request
import zipfile

from osgeo import gdal, osr

gdal.UseExceptions()
for k, v in {"GDAL_HTTP_MAX_RETRY": "4", "GDAL_HTTP_RETRY_DELAY": "3",
             "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR", "AWS_NO_SIGN_REQUEST": "YES",
             "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif,.zip"}.items():
    gdal.SetConfigOption(k, v)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "inputs")
STAC = "https://explorer.digitalearth.africa/stac/search"
S3 = "https://deafrica-services.s3.af-south-1.amazonaws.com/"
PANS_BBOX = [30.12, -26.48, 30.42, -26.17]        # lon/lat, the 49 pans plus about 3 km
MINES_BBOX = [29.6, -26.9, 30.95, -25.75]         # about 60 km around Lake Chrissie
HIGHVELD_BBOX = [28.3, -27.6, 31.0, -25.3]        # Highveld coal and power stations
HONOURS_DATES = ["2016-01-31", "2016-03-03", "2016-04-20", "2016-05-06", "2016-05-22", "2016-06-07",
                 "2016-07-09", "2016-08-10", "2016-08-26", "2016-09-11", "2016-09-27", "2016-10-29",
                 "2016-11-30"]
RAIN_POINT = (30.22, -26.30)
MINES_URL = "https://download.pangaea.de/dataset/942325/files/global_mining_polygons_v2.gpkg"
GPPD_URL = "https://wri-dataportal-prod.s3.amazonaws.com/manual/global_power_plant_database_v_1_3.zip"
TERRA = ("https://thredds.northwestknowledge.net/thredds/ncss/TERRACLIMATE_ALL/data/TerraClimate_ppt_{y}.nc"
         "?var=ppt&north=-26.25&south=-26.35&west=30.17&east=30.27&temporal=all&accept=netcdf")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def post(body):
    req = urllib.request.Request(STAC, data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json", "User-Agent": "chrissiesmeer-revisited/0.1"})
    for i in range(4):
        try:
            return json.load(urllib.request.urlopen(req, timeout=120))["features"]
        except Exception as e:
            log("  retry search", i + 1, e)
            time.sleep(5 * (i + 1))
    raise RuntimeError("STAC search failed")


def href(f, asset):
    return "/vsicurl/" + f["assets"][asset]["href"].replace("s3://deafrica-services/", S3)


def bounds_6933(bb):
    wgs = osr.SpatialReference()
    wgs.ImportFromEPSG(4326)
    wgs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ea = osr.SpatialReference()
    ea.ImportFromEPSG(6933)
    ct = osr.CoordinateTransformation(wgs, ea)
    xs, ys = [], []
    for x in (bb[0], bb[2]):
        for y in (bb[1], bb[3]):
            px, py, _ = ct.TransformPoint(x, y)
            xs.append(px)
            ys.append(py)
    r = 30
    return [min(xs) // r * r, min(ys) // r * r, -(-max(xs) // r) * r, -(-max(ys) // r) * r]


B = bounds_6933(PANS_BBOX)
CO = ["COMPRESS=DEFLATE", "TILED=YES"]


def water_freq(urls, dst):
    """WOfS frequency is Float32 0-1 with NaN for no clear look: store as percent in a byte (255 = none)."""
    tmp = gdal.Warp("/vsimem/w.tif", urls, dstSRS="EPSG:6933", outputBounds=B, xRes=30, yRes=30,
                    resampleAlg="near", srcNodata="nan", dstNodata="nan", outputType=gdal.GDT_Float32)
    gdal.Translate(dst, tmp, outputType=gdal.GDT_Byte, scaleParams=[[0, 1, 0, 100]], noData=255, creationOptions=CO)
    tmp = None
    gdal.Unlink("/vsimem/w.tif")


def wofs():
    d = os.path.join(OUT, "wofs")
    os.makedirs(d, exist_ok=True)
    dst = os.path.join(d, "wofs_alltime.tif")
    if not os.path.exists(dst):
        water_freq([href(f, "frequency") for f in post({"collections": ["wofs_ls_summary_alltime"], "bbox": PANS_BBOX, "limit": 10})], dst)
        log("  all-time")
    for year in range(1990, 2025):
        dst = os.path.join(d, f"wofs_{year}.tif")
        if os.path.exists(dst):
            continue
        fs = post({"collections": ["wofs_ls_summary_annual"], "bbox": PANS_BBOX, "limit": 10,
                   "datetime": f"{year}-01-01/{year}-12-31"})
        if not fs:
            log("  no annual", year)
            continue
        water_freq([href(f, "frequency") for f in fs], dst)
        log("  wofs", year)
    for year in range(1990, 2025):
        dst = os.path.join(d, f"clear_{year}.tif")   # how many clear looks each pixel had that year
        if os.path.exists(dst):
            continue
        fs = post({"collections": ["wofs_ls_summary_annual"], "bbox": PANS_BBOX, "limit": 10,
                   "datetime": f"{year}-01-01/{year}-12-31"})
        gdal.Warp(dst, [href(f, "count_clear") for f in fs], dstSRS="EPSG:6933", outputBounds=B, xRes=30, yRes=30,
                  resampleAlg="near", outputType=gdal.GDT_Int16, creationOptions=CO)
    log("  clear counts")
    for day in HONOURS_DATES:
        dst = os.path.join(d, f"scene_{day}.tif")
        if os.path.exists(dst):
            continue
        fs = [f for f in post({"collections": ["wofs_ls"], "bbox": PANS_BBOX, "limit": 20,
                               "datetime": f"{day}T00:00:00Z/{day}T23:59:59Z"})
              if f["properties"].get("platform") == "landsat-8"]
        if not fs:
            log("  no scene", day)
            continue
        # bit flags: 128 wet and clear, 0 dry and clear, anything else not clear; 1 = no data
        gdal.Warp(dst, [href(f, "water") for f in fs], dstSRS="EPSG:6933", outputBounds=B, xRes=30, yRes=30,
                  resampleAlg="near", srcNodata=1, dstNodata=1, outputType=gdal.GDT_Byte, creationOptions=CO)
        log("  scene", day, len(fs))


def geomad():
    d = os.path.join(OUT, "s2")
    os.makedirs(d, exist_ok=True)
    for year in (2017, 2024):
        fs = post({"collections": ["gm_s2_annual"], "bbox": PANS_BBOX, "limit": 10,
                   "datetime": f"{year}-01-01/{year}-12-31"})
        if year == 2017:
            log("  geomad assets", sorted(fs[0]["assets"]))
        for band in ("B03", "B08", "B11"):
            dst = os.path.join(d, f"s2_{year}_{band}.tif")
            if os.path.exists(dst):
                continue
            gdal.Warp(dst, [href(f, band) for f in fs], dstSRS="EPSG:6933", outputBounds=B, xRes=10, yRes=10,
                      resampleAlg="bilinear" if band == "B11" else "near", srcNodata=0, dstNodata=0,
                      outputType=gdal.GDT_UInt16, creationOptions=CO + ["PREDICTOR=2"])
            log("  geomad", year, band)


def bare_ground():
    """Landsat fractional cover, median bare ground (%) per year at 60 m around the mines: when the ground opened."""
    d = os.path.join(OUT, "bare")
    os.makedirs(d, exist_ok=True)
    bm = bounds_6933(MINES_BBOX)
    for year in range(1990, 2025):
        dst = os.path.join(d, f"bare_{year}.tif")
        if os.path.exists(dst):
            continue
        fs = post({"collections": ["fc_ls_summary_annual"], "bbox": MINES_BBOX, "limit": 20,
                   "datetime": f"{year}-01-01/{year}-12-31"})
        if not fs:
            log("  no bare ground", year)
            continue
        gdal.Warp(dst, [href(f, "bs_pc_50") for f in fs], dstSRS="EPSG:6933", outputBounds=bm, xRes=60, yRes=60,
                  resampleAlg="average", srcNodata=255, dstNodata=255, outputType=gdal.GDT_Byte, creationOptions=CO)
        log("  bare", year)


def rain():
    """Monthly rainfall (mm), mean of the 4 x 4 TerraClimate cells around Lake Chrissie, 1985-2024."""
    dst = os.path.join(OUT, "rain_terraclimate.csv")
    if os.path.exists(dst):
        return
    rows = []
    for y in range(1985, 2025):
        tmp = os.path.join(ROOT, "data", f"tc_{y}.nc")
        urllib.request.urlretrieve(TERRA.format(y=y), tmp)
        ds = gdal.Open(tmp)
        a = ds.ReadAsArray().astype("float64") * 0.1   # stored as tenths of a mm
        ds = None
        os.remove(tmp)
        if a.shape[0] != 12:
            raise RuntimeError(f"rainfall {y}: {a.shape[0]} months")
        rows += [(y, m + 1, round(float(a[m].mean()), 1)) for m in range(12)]
    with open(dst, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["year", "month", "ppt_mm"])
        w.writerows(rows)
    log("  rain", len(rows), "months")


def clip_vector(src, dst, bb, layer=None, where=None):
    gdal.VectorTranslate(dst, src, format="GPKG", spatFilter=bb, layers=[layer] if layer else None,
                         where=where, dstSRS="EPSG:4326")


def mines():
    raw = os.path.join(ROOT, "data", "raw")
    os.makedirs(raw, exist_ok=True)
    dst = os.path.join(OUT, "mines_maus_v2.gpkg")
    if not os.path.exists(dst):
        src = os.path.join(raw, "global_mining_polygons_v2.gpkg")
        if not os.path.exists(src):
            urllib.request.urlretrieve(MINES_URL, src)
        clip_vector(src, dst, MINES_BBOX)
        log("  mines")
    dst = os.path.join(OUT, "power_plants_wri.csv")
    if not os.path.exists(dst):
        z = os.path.join(raw, "gppd.zip")
        if not os.path.exists(z):
            urllib.request.urlretrieve(GPPD_URL, z)
        zf = zipfile.ZipFile(z)
        name = [n for n in zf.namelist() if n.endswith("global_power_plant_database.csv")][0]
        rd = csv.DictReader(io.TextIOWrapper(zf.open(name), encoding="utf-8"))
        keep = [r for r in rd if r["country"] == "ZAF" and r["primary_fuel"] == "Coal"
                and HIGHVELD_BBOX[0] <= float(r["longitude"]) <= HIGHVELD_BBOX[2]
                and HIGHVELD_BBOX[1] <= float(r["latitude"]) <= HIGHVELD_BBOX[3]]
        with open(dst, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["name", "capacity_mw", "latitude", "longitude", "commissioning_year", "owner"])
            w.writeheader()
            for r in keep:
                w.writerow({k: r[k] for k in w.fieldnames})
        log("  power plants", len(keep))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for step in (rain, mines, wofs, geomad, bare_ground):
        try:
            step()
        except Exception as e:  # keep going: each step can be rerun on its own
            log("FAILED", step.__name__, repr(e))
    log("done")
