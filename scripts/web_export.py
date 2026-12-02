"""Export the story map assets: overlays as PNG in Web Mercator with their corners,
small GeoJSON layers, the field photos, and story.json with the numbers the story quotes."""
import json
import os
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from PIL import Image, ImageOps
from pyproj import Transformer
from rasterio.transform import array_bounds
from rasterio.warp import Resampling, calculate_default_transform, reproject

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
import analysis as A  # noqa: E402

OUT = os.path.join(ROOT, "web")
HON_DATES = ["2016-01-31", "2016-03-03", "2016-04-20", "2016-05-06", "2016-05-22", "2016-06-07", "2016-07-09",
             "2016-08-10", "2016-08-26", "2016-09-11", "2016-09-27", "2016-10-29", "2016-11-30"]
HON_FILES = ["Jan", "Mar", "Apr", "May_06", "May_22", "Jun", "Jul", "Aug_10", "Aug_26", "Sep_11", "Sep_27", "Oct", "Nov"]
NAMES = {"Pan_01": "Lake Chrissie", "Pan_04": "Hendrik Beukes Pan", "Pan_05": "Tweelingspan (east)", "Pan_06": "Tweelingspan (west)"}
PHOTOS = [("Pan 1(a).jpeg", "Lake Chrissie on the morning of the field day, 16 April 2018."),
          ("Pan 1(c).jpeg", "The YSI probe on the shore of Lake Chrissie, reading temperature, pH and conductivity."),
          ("Pan 4(e).jpeg", "Pink-tinged sand and boot prints at one of the saltier pans."),
          ("Pan 2(a).jpeg", "Grass growing in shallow water: hard for a satellite to call water or land."),
          ("Pan 7(e).jpeg", "A shallow pan spilling into the grassland after a wet summer."),
          ("Pan a(4).jpeg", "Sedges standing in a pan. Under them, water the water index cannot see.")]

LAB = [("WP_20180530_09_43_38_Pro.jpg", "Sample bottles in the Wits lab, labelled in the field: Lake Chrissie, Pan 4, and \u201cTwee surface\u201d from Tweelingspan."),
       ("WP_20180530_09_41_38_Pro.jpg", "Filter papers after the samples went through. Same method, very different pans."),
       ("WP_20180530_09_42_52_Pro.jpg", "Pan 4 and Pan 7 side by side: one clear, one the colour of strong tea."),
       ("WP_20180529_10_51_19_Pro.jpg", "A note to the rest of the lab.")]


def to_mercator(arr, transform, crs, resampling=Resampling.nearest, max_px=1400):
    h, w = arr.shape
    t, W, H = calculate_default_transform(crs, "EPSG:3857", w, h, *array_bounds(h, w, transform))
    scale = max(1.0, max(W, H) / max_px)
    W2, H2 = int(W / scale), int(H / scale)
    t2 = t * t.scale(W / W2, H / H2)
    dst = np.full((H2, W2), np.nan, "float32")
    reproject(arr.astype("float32"), dst, src_transform=transform, src_crs=crs, dst_transform=t2,
              dst_crs="EPSG:3857", resampling=resampling, src_nodata=np.nan, dst_nodata=np.nan)
    left, bottom, right, top = array_bounds(H2, W2, t2)
    tr = Transformer.from_crs("EPSG:3857", "EPSG:4326", always_xy=True)
    (lo0, la0), (lo1, la1) = tr.transform(left, bottom), tr.transform(right, top)
    return dst, [[round(lo0, 5), round(la1, 5)], [round(lo1, 5), round(la1, 5)],
                 [round(lo1, 5), round(la0, 5)], [round(lo0, 5), round(la0, 5)]]


def ramp(stops):
    vals = np.array([s[0] for s in stops], float)
    cols = np.array([[int(s[1][i:i + 2], 16) for i in (1, 3, 5)] + [s[2]] for s in stops], float)

    def f(a):
        out = np.zeros(a.shape + (4,), "uint8")
        ok = np.isfinite(a)
        x = np.clip(a[ok], vals[0], vals[-1])
        for ch in range(4):
            out[..., ch][ok] = np.interp(x, vals, cols[:, ch]).round().astype("uint8")
        return out
    return f


# NDWI as the honours maps showed it: dry pan floor in sand, water in blue
NDWI = ramp([(-0.30, "#B79A6A", 235), (-0.05, "#E6DCC3", 225), (0.0, "#BFD8E6", 235), (0.08, "#5E95BA", 245),
             (0.18, "#1E4E72", 250)])
# WOfS: share of clear looks that saw water
FREQ = ramp([(5, "#CFE3EE", 0), (10, "#B6D4E6", 150), (50, "#5E95BA", 220), (100, "#1E4E72", 245)])


def save_png(rgba, path, colours=64):
    Image.fromarray(rgba, "RGBA").quantize(colours, method=Image.Quantize.FASTOCTREE).save(path, optimize=True)


def overlay(arr, transform, crs, name, fn, layers, resampling=Resampling.nearest):
    m, corners = to_mercator(arr, transform, crs, resampling)
    save_png(fn(m), os.path.join(OUT, "overlays", name + ".png"))
    layers[name] = corners


def gj(g, name, cols, simplify_m=None, precision=5):
    g = g.copy()
    if simplify_m:
        g = g.to_crs(A.EA)
        g["geometry"] = g.geometry.simplify(simplify_m, preserve_topology=True)
    g = g.to_crs(4326)[cols + ["geometry"]]
    g.to_file(os.path.join(OUT, name + ".geojson"), driver="GeoJSON", COORDINATE_PRECISION=precision)


def main():
    os.makedirs(os.path.join(OUT, "overlays"), exist_ok=True)
    os.makedirs(os.path.join(OUT, "photos"), exist_ok=True)
    summary, pans, yr, h16, s2, fld, mines, pp, pe, lab, prof = A.main()
    layers = {}

    # the honours NDWI maps, pans only (as in the report's figures 8 and 9)
    for d, f in zip(HON_DATES, HON_FILES):
        with rasterio.open(os.path.join(A.HON, "Chrissies_Raster", "Chrissies_Extractions", f"{f}NDWI.tif")) as s:
            a = s.read(1, masked=True).filled(np.nan).astype("float32")
            a[(a < -1) | (a > 1)] = np.nan
            overlay(a, s.transform, s.crs, "hon_" + d, NDWI, layers)
    # 40 years of water, and each year
    a, p = A.read(os.path.join(A.INP, "wofs", "wofs_alltime.tif"))
    a = np.where(a == 255, np.nan, a).astype("float32")
    overlay(a, p["transform"], p["crs"], "wofs_alltime", FREQ, layers)
    for y in A.YEARS:
        a, p = A.read(os.path.join(A.INP, "wofs", f"wofs_{y}.tif"))
        a = np.where(a == 255, np.nan, a).astype("float32")
        overlay(a, p["transform"], p["crs"], f"wofs_{y}", FREQ, layers)

    # vector layers
    wide = yr.pivot(index="label", columns="year", values="water_km2").round(3)
    pans = pans.copy()
    pans["w"] = pans.label.map(lambda k: wide.loc[k].tolist())
    pans["w"] = pans.w.apply(json.dumps)
    known = fld.dropna(subset=["label"]).set_index("pan").label.astype(int)
    lab2name = {v: NAMES[k] for k, v in known.items() if k in NAMES}
    pans["n"] = pans.label.map(lab2name).fillna("")
    pans["r"] = pans.regime.map({"Permanent": "p", "Seasonal": "s", "Temporary": "t"})
    pans["a"] = pans.area_km2.round(3)
    pans["yw"] = pans.share_years_wet.round(2)
    pans["yf"] = pans.share_years_full.round(2)
    pans["mk"] = pans.mine_km.round(1)
    pans["id"] = pans.label.astype(int)
    gj(pans, "pans", ["id", "n", "r", "a", "yw", "yf", "mk", "w"], simplify_m=8)
    hon = gpd.read_file(os.path.join(A.HON, "pans_2016.geojson"))
    gj(hon, "pans_2016", ["pan"], simplify_m=8)
    pe2 = pe.copy()
    gj(pe2, "protected_environment", ["CUR_NME"], simplify_m=25)
    near = mines[mines.distance(pe.geometry.iloc[0]) <= 45_000].copy()
    near["a"] = near.area_km2.round(2)
    gj(near, "mines", ["a"], simplify_m=20)
    pp2 = pp.copy()
    pp2["n"] = pp2["name"].str.replace(" power station", "", case=False).str.replace(" Power Station", "")
    pp2["mw"] = pp2.capacity_mw.round(0)
    pp2["y"] = pp2.commissioning_year
    gj(pp2, "power_stations", ["n", "mw", "y"])
    f = fld.copy()
    f["n"] = f.pan.map(lambda k: NAMES.get(k, k.replace("_", " ")))
    f = gpd.GeoDataFrame(f, geometry=gpd.points_from_xy(f.lon, f.lat), crs=4326)
    f = f.rename(columns={"ec_us_cm": "ec", "ph": "ph", "temp_c": "t", "tds_mg_l": "tds"})
    f["tds"] = f.tds.round(0)
    f["r"] = f.regime.fillna("")
    gj(f, "field_2018", ["pan", "n", "ec", "ph", "t", "tds", "r"])

    # photos, resized for the web
    for i, (fn, cap) in enumerate(PHOTOS):
        im = ImageOps.exif_transpose(Image.open(os.path.join(A.HON, "photos", fn))).convert("RGB")
        im.thumbnail((1200, 1200))
        im.save(os.path.join(OUT, "photos", f"field_{i + 1}.jpg"), quality=78, optimize=True, progressive=True)

    for i, (fn, cap) in enumerate(LAB):
        im = ImageOps.exif_transpose(Image.open(os.path.join(A.HON, "lab_photos", fn))).convert("RGB")
        if im.height > im.width:   # the dishes were shot from above with the labels sideways
            im = im.rotate(90, expand=True)
        im.thumbnail((1200, 1200))
        im.save(os.path.join(OUT, "photos", f"lab_{i + 1}.jpg"), quality=78, optimize=True, progressive=True)

    # numbers and series for the story
    bounds = {
        "district": [float(v) for v in pe.to_crs(4326).total_bounds],
        "pans": [float(v) for v in pans.to_crs(4326).total_bounds],
        "highveld": [28.9, -27.15, 30.6, -25.85],
        "mines": [29.55, -26.75, 30.5, -25.85],
    }
    def pan_bounds(names, pad=0.012):
        lbl = [int(known[n]) for n in names if n in known]
        b = pans[pans.label.isin(lbl)].to_crs(4326).total_bounds
        return [float(b[0] - pad), float(b[1] - pad), float(b[2] + pad), float(b[3] + pad)]
    bounds["twins"] = pan_bounds(["Pan_05", "Pan_06", "Pan_01"], 0.025)
    rain = pd.read_csv(os.path.join(A.INP, "rain_terraclimate.csv"))
    rain["hy"] = np.where(rain.month >= 7, rain.year + 1, rain.year)
    story = {
        "summary": summary,
        "layers": layers,
        "bounds": bounds,
        "photos": [{"src": f"photos/field_{i + 1}.jpg", "caption": c} for i, (_, c) in enumerate(PHOTOS)],
        "lab_photos": [{"src": f"photos/lab_{i + 1}.jpg", "caption": c} for i, (_, c) in enumerate(LAB)],
        "honours_dates": HON_DATES,
        "water_years": [{"year": int(y), "water": round(float(v), 2)} for y, v in summary["water"]["by_year_km2"].items()],
        "rain_years": [{"year": int(y), "rain": float(v)} for y, v in summary["rain_hy_mm"].items() if int(y) >= 1990],
        "honours_by_date": pd.read_csv(os.path.join(A.OUT, "honours_2016_by_date.csv")).round(2).to_dict("records"),
        "mines_opened": [{"year": int(y), "km2": round(v, 1)} for y, v in summary["mines_opened_20km"]["opened_km2_by_year"].items()],
        "field": f.drop(columns="geometry")[["pan", "n", "ec", "ph", "t", "tds", "r"]].to_dict("records"),
    }
    json.dump(story, open(os.path.join(OUT, "story.json"), "w"), separators=(",", ":"), default=float)
    print("layers", len(layers), "story bytes", os.path.getsize(os.path.join(OUT, "story.json")))


if __name__ == "__main__":
    main()
