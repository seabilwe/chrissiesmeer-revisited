"""Chrissiesmeer revisited: the numbers behind the story.

Pans are drawn from 40 years of Landsat water observations (WOfS all-time
frequency), then followed year by year from 1990 to 2024. The 2016 honours
results (NDWI on 13 Landsat 8 dates) are checked against WOfS on the same
dates, mines and power stations are measured against the pans, and the 2018
field readings are set beside each pan's water record.
"""

from __future__ import annotations

import json
import os

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize, shapes
from scipy import ndimage, stats
from shapely.geometry import shape

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INP = os.path.join(ROOT, "data", "inputs")
HON = os.path.join(ROOT, "data", "honours")
OUT = os.path.join(ROOT, "data", "outputs")
YEARS = list(range(1990, 2025))
EA = "EPSG:6933"
PIX_KM2 = 30 * 30 / 1e6

# Thresholds, in percent of clear looks that saw water
PAN_SEEN = 10        # a pixel belongs to a pan if water was seen there in >= 10% of all looks since 1984
MIN_PIXELS = 11      # about 0.01 km2, the smallest pan the honours study mapped
WET_YEAR = 50        # a pixel counts as water in a year if it was wet in >= half that year's clear looks
UNSURE = {1992, 1993, 1994, 1995}   # early-1990s drought: little water seen, even in Lake Chrissie (see README)


def read(path):
    with rasterio.open(path) as s:
        return s.read(1), s.profile


def pans_from_wofs():
    a, prof = read(os.path.join(INP, "wofs", "wofs_alltime.tif"))
    seen = (a != 255) & (a >= PAN_SEEN)
    lab, n = ndimage.label(seen, structure=np.ones((3, 3)))
    sizes = ndimage.sum(np.ones_like(lab), lab, index=np.arange(1, n + 1))
    keep = np.zeros(n + 1, bool)
    keep[1:] = sizes >= MIN_PIXELS
    lab = np.where(keep[lab], lab, 0)
    geoms = [(shape(g), int(v)) for g, v in shapes(lab.astype("int32"), mask=lab > 0, transform=prof["transform"])]
    g = gpd.GeoDataFrame({"label": [v for _, v in geoms]}, geometry=[s for s, _ in geoms], crs=EA).dissolve("label").reset_index()
    g["area_km2"] = g.area / 1e6
    return g, lab, prof


def tag_dams(pans):
    """Drop farm dams and river channels: keep units that the national wetland map calls depressions."""
    w = gpd.read_file(os.path.join(HON, "Chrissies_Shapefiles", "Polygon_Datasets", "Chrissies_Depressions", "CHRISSIES_WETL.shp"),
                      bbox=tuple(pans.to_crs(32735).total_bounds)).to_crs(EA)
    w = w[["HGM_Fi", "geometry"]]
    inter = gpd.overlay(pans[["label", "geometry"]], w, how="intersection", keep_geom_type=True)
    inter["a"] = inter.area
    best = inter.sort_values("a").groupby("label").tail(1).set_index("label")["HGM_Fi"]
    pans["hgm"] = pans["label"].map(best).fillna("none")
    return pans, w


def yearly(lab, pans):
    rows = []
    idx = pans["label"].to_numpy()
    for y in YEARS:
        f, _ = read(os.path.join(INP, "wofs", f"wofs_{y}.tif"))
        clear = f != 255
        ff = np.where(clear, f, np.nan).astype("float64")
        wet = (clear & (f >= WET_YEAR)).astype("float64")
        mean = ndimage.mean(np.nan_to_num(ff), lab, index=idx)
        cov = ndimage.mean(clear.astype("float64"), lab, index=idx)
        area = ndimage.sum(wet, lab, index=idx) * PIX_KM2
        # the wettest part of the pan: 90th percentile of how often its pixels held water that year
        core = ndimage.labeled_comprehension(ff, lab, idx, lambda v: np.nanpercentile(v, 90) if np.isfinite(v).any() else np.nan,
                                             float, np.nan)
        for k, m, c, a, q in zip(idx, mean, cov, area, core):
            rows.append({"label": int(k), "year": y, "wetness": m / max(c, 1e-9), "core": q, "clear_share": c, "water_km2": a})
    return pd.DataFrame(rows)


def classify(yr):
    """Hydroperiod from the wettest part of each pan (see yearly):
    Permanent - water all year (>= 90% of looks) in at least 80% of years;
    Seasonal  - water for part of the year (>= 25% of looks) in at least two years in three;
    Temporary - holds water only in wetter years."""
    g = yr[~yr.year.isin(UNSURE)].groupby("label")
    allyear = g.apply(lambda d: (d.core >= 90).mean())
    part = g.apply(lambda d: (d.core >= 25).mean())
    cls = np.where(allyear >= 0.8, "Permanent", np.where(part >= 2 / 3, "Seasonal", "Temporary"))
    return pd.DataFrame({"share_years_full": allyear, "share_years_wet": part, "regime": cls})


def honours_2016(lab_prof):
    """Water area per honours pan on each 2016 date: the NDWI results against WOfS on the same scene."""
    pans = gpd.read_file(os.path.join(HON, "pans_2016.geojson")).to_crs(EA)
    t = pd.read_excel(os.path.join(HON, "Chrissies_Tables", "Area", "Area of Water for Depression 2016.xlsx"),
                      sheet_name="Area(km^2)").rename(columns={"Pan_Name": "pan"})
    cols = [c for c in t.columns if c.endswith("_AR")]
    dates = ["2016-01-31", "2016-03-03", "2016-04-20", "2016-05-06", "2016-05-22", "2016-06-07", "2016-07-09",
             "2016-08-10", "2016-08-26", "2016-09-11", "2016-09-27", "2016-10-29", "2016-11-30"]
    _, prof = lab_prof
    hl = rasterize([(g, i + 1) for i, g in enumerate(pans.geometry)], out_shape=(prof["height"], prof["width"]),
                   transform=prof["transform"], fill=0).astype("int32")
    idx = np.arange(1, len(pans) + 1)
    rows = []
    for col, d in zip(cols, dates):
        s, _ = read(os.path.join(INP, "wofs", f"scene_{d}.tif"))
        clear = (s == 0) | (s == 128)
        wet = s == 128
        cov = ndimage.mean(clear.astype("float64"), hl, index=idx)
        area = ndimage.sum(wet.astype("float64"), hl, index=idx) * PIX_KM2
        for i, p in enumerate(pans.pan):
            ndwi = t.loc[t.pan == p, col]
            rows.append({"pan": p, "date": d, "ndwi_km2": float(ndwi.iloc[0]) if len(ndwi) else np.nan,
                         "wofs_km2": float(area[i]), "clear_share": float(cov[i])})
    return pd.DataFrame(rows)


def sentinel2(lab, prof30, yr):
    """Same index as the honours study (NDWI, green vs near infrared), from yearly Sentinel-2 medians at 10 m,
    compared with WOfS inside the pans. A yearly median above 0 means water for most of the year."""
    out = {}
    for y in (2017, 2024):
        g, p = read(os.path.join(INP, "s2", f"s2_{y}_B03.tif"))
        n, _ = read(os.path.join(INP, "s2", f"s2_{y}_B08.tif"))
        g = g.astype("float64")
        n = n.astype("float64")
        ndwi = np.where((g + n) > 0, (g - n) / (g + n), np.nan)
        # pans at 10 m: repeat each 30 m label 3 x 3 (the grids share an origin)
        lab10 = np.kron(lab, np.ones((3, 3), dtype=lab.dtype))[: ndwi.shape[0], : ndwi.shape[1]]
        water = (ndwi > 0) & (lab10 > 0)
        per = ndimage.sum(water.astype("float64"), lab10, index=np.unique(lab[lab > 0])) * 100 / 1e6
        w = yr[yr.year == y].set_index("label").water_km2
        labels = np.unique(lab[lab > 0])
        seen_s2 = int((per > 0.0).sum())
        seen_wofs = int((w.reindex(labels).fillna(0).to_numpy() > 0).sum())
        out[y] = {"water_km2_s2": float(water.sum() * 100 / 1e6), "water_km2_wofs": float(w.sum()),
                  "pans_with_water_s2": seen_s2, "pans_with_water_wofs": seen_wofs, "ndwi": ndwi, "profile": p}
    return out


def mines_and_power(pans, pe):
    m = gpd.read_file(os.path.join(INP, "mines_maus_v2.gpkg")).to_crs(EA)
    m["area_km2"] = m.area / 1e6
    pp = pd.read_csv(os.path.join(INP, "power_plants_wri.csv"))
    pp = gpd.GeoDataFrame(pp, geometry=gpd.points_from_xy(pp.longitude, pp.latitude), crs=4326).to_crs(EA)
    allm = m.union_all()
    pans = pans.copy()
    pans["mine_km"] = pans.geometry.distance(allm) / 1000
    pans["power_km"] = pans.geometry.apply(lambda g: pp.distance(g).min() / 1000)
    ring = {}
    peg = pe.geometry.iloc[0]
    for km in (5, 10, 20):
        zone = peg.buffer(km * 1000).difference(peg)
        ring[km] = float(m.intersection(zone).area.sum() / 1e6)
    inside = float(m.intersection(peg).area.sum() / 1e6)
    return pans, m, pp, {"mine_km2_inside_pe": inside, "mine_km2_ring": ring,
                         "nearest_mine_to_pe_km": float(m.distance(peg).min() / 1000),
                         "nearest_power_station": pp.assign(d=pp.distance(peg) / 1000).sort_values("d").iloc[0][["name", "d"]].to_dict()}


def mines_opened(mines, pe, km=20, bare=40):
    """When did the ground inside today's mine outlines (within `km` of the Protected Environment) open up?
    A 60 m cell counts as opened in the first year it is mostly bare (median bare ground >= 40%)
    two years running. Returns cumulative km2 by year."""
    near = mines[mines.distance(pe.geometry.iloc[0]) <= km * 1000]
    with rasterio.open(os.path.join(INP, "bare", "bare_2024.tif")) as s:
        prof = s.profile
    mk = rasterize([(g, 1) for g in near.geometry], out_shape=(prof["height"], prof["width"]),
                   transform=prof["transform"]).astype(bool)
    cell = abs(prof["transform"].a * prof["transform"].e) / 1e6
    st = np.stack([read(os.path.join(INP, "bare", f"bare_{y}.tif"))[0][mk] for y in YEARS]).astype("float64")
    st[st == 255] = np.nan
    b = st >= bare
    two = b[:-1] & b[1:]
    first = np.full(st.shape[1], np.nan)
    for i in range(len(YEARS) - 1):
        first[np.isnan(first) & two[i]] = YEARS[i]
    cum = {y: float(np.sum(first <= y) * cell) for y in YEARS[:-1]}
    return {"n_mines": int(len(near)), "mine_km2": float(near.area.sum() / 1e6), "outline_km2_raster": float(mk.sum() * cell),
            "opened_km2_by_year": cum, "never_bare_share": float(np.isnan(first).mean())}


def field(pans, lab, prof, yr, regime):
    """The 15-16 April 2018 readings. Names follow the honours maps; conductivity was recorded as mS/cm
    but the values (100-4000) are microsiemens per cm."""
    f = pd.DataFrame({
        "pan": ["Pan_01", "Pan_02", "Pan_03", "Pan_04", "Pan_05", "Pan_06", "Pan_07", "Pan_08"],
        "lat": [-26.325917, -26.289222, -26.377111, -26.400778, -26.356916, -26.361722, -26.347222, -26.344056],
        "lon": [30.206694, 30.257611, 30.280639, 30.246500, 30.250083, 30.248472, 30.352972, 30.355250],
        "ec_us_cm": [2458, 1053, 4034, 1357, 150.1, 101.8, 400.9, 2713],
        "ph": [8.43, 7.51, 8.84, 8.28, 7.49, 7.70, 7.10, 8.41],
        "temp_c": [19.1, 21.1, 20.9, 18.1, 18.6, 18.6, 20.6, 26.6],
        "tds_mg_l": [2249, 682.653, 2909.375, 2043.8775, 162.6262, 86.1702, 194.8979, 2556.5656],
    })
    pts = gpd.GeoDataFrame(f, geometry=gpd.points_from_xy(f.lon, f.lat), crs=4326).to_crs(EA)
    j = gpd.sjoin_nearest(pts, pans[["label", "area_km2", "regime", "mine_km", "geometry"]], distance_col="dist_m")
    far = j.dist_m > 60   # the reading was taken at a pan too small or too vegetated for Landsat to outline
    j.loc[far, ["label", "area_km2", "regime", "mine_km"]] = np.nan
    w18 = yr[yr.year == 2018].set_index("label")["wetness"]
    w16 = yr[yr.year == 2016].set_index("label")["wetness"]
    j["share_years_full"] = j.label.map(regime["share_years_full"])
    j["wetness_2016"] = j.label.map(w16)
    j["wetness_2018"] = j.label.map(w18)
    j["share_years_wet"] = j.label.map(regime["share_years_wet"])
    return j.drop(columns=["index_right"])


def main():
    os.makedirs(OUT, exist_ok=True)
    pans, lab, prof = pans_from_wofs()
    pans, nfepa = tag_dams(pans)
    keep = pans.hgm.isin(["Depression", "Flat", "none"])
    dropped = pans[~keep]
    pans = pans[keep].reset_index(drop=True)
    lab = np.where(np.isin(lab, pans.label.to_numpy()), lab, 0)
    yr = yearly(lab, pans)
    reg = classify(yr)
    pans = pans.join(reg, on="label")
    total = yr.groupby("year").water_km2.sum()

    pe = gpd.read_file(os.path.join(ROOT, "data", "raw", "sapad_chrissiesmeer_pe.geojson")).to_crs(EA)
    pans, mines, pp, mstats = mines_and_power(pans, pe)
    pans["in_pe"] = pans.geometry.intersects(pe.geometry.iloc[0])
    opened = mines_opened(mines, pe)
    nf = nfepa[nfepa.HGM_Fi == "Depression"]
    nf_in = nf[nf.intersects(pe.geometry.iloc[0])]

    h16 = honours_2016((lab, prof))
    s2 = sentinel2(lab, prof, yr)
    fld = field(pans, lab, prof, yr, reg)

    rain = pd.read_csv(os.path.join(INP, "rain_terraclimate.csv"))
    rain["hy"] = np.where(rain.month >= 7, rain.year + 1, rain.year)
    hy = rain.groupby("hy").ppt_mm.sum().loc[1986:2024]
    # water area in a calendar year against rain in the season that ended in it plus the one before
    two = (hy + hy.shift(1)).loc[1990:2024]
    rho, p_rho = stats.spearmanr(two.values, total.loc[1990:2024].values)

    ok = h16[(h16.clear_share >= 0.9)]
    by_date = ok.groupby("date")[["ndwi_km2", "wofs_km2"]].sum()
    per_pan = ok.groupby("pan")[["ndwi_km2", "wofs_km2"]].mean()
    r_pan = stats.pearsonr(per_pan.ndwi_km2, per_pan.wofs_km2)[0]
    big = per_pan[per_pan.ndwi_km2 >= 0.1]
    small = per_pan[per_pan.ndwi_km2 < 0.1]

    fo = fld.dropna(subset=["label"])
    ec_rho = stats.spearmanr(fo.ec_us_cm, fo.share_years_full)
    ec_mine = stats.spearmanr(fo.ec_us_cm, fo.mine_km)

    summary = {
        "pans": {"n": int(len(pans)), "n_in_pe": int(pans.in_pe.sum()), "area_km2": float(pans.area_km2.sum()),
                 "regime_counts": pans.regime.value_counts().to_dict(),
                 "regime_area_km2": pans.groupby("regime").area_km2.sum().round(2).to_dict(),
                 "dropped_dams_channels": int(len(dropped)), "honours_pans": 49,
                 "nfepa_depressions_in_box": int(len(nf)), "nfepa_depressions_in_pe": int(len(nf_in))},
        "water": {"by_year_km2": total.round(2).to_dict(), "min_year": int(total.idxmin()), "max_year": int(total.idxmax()),
                  "y2016": float(total.loc[2016]), "y2023": float(total.loc[2023]),
                  "mean_1996_2024": float(total.loc[1996:2024].mean()),
                  "rain_two_season_vs_water_spearman": [float(rho), float(p_rho)]},
        "rain_hy_mm": hy.round(0).to_dict(),
        "honours_check": {"dates_compared": int(by_date.shape[0]), "pans_compared": int(per_pan.shape[0]),
                          "total_ndwi_km2_mean": float(by_date.ndwi_km2.mean()), "total_wofs_km2_mean": float(by_date.wofs_km2.mean()),
                          "pearson_per_pan": float(r_pan),
                          "ratio_big": float(big.wofs_km2.sum() / big.ndwi_km2.sum()),
                          "ratio_small": float(small.wofs_km2.sum() / max(small.ndwi_km2.sum(), 1e-9)),
                          "n_small": int(len(small))},
        "sentinel2": {str(y): {k: v[k] for k in ("water_km2_s2", "water_km2_wofs", "pans_with_water_s2", "pans_with_water_wofs")}
                      for y, v in s2.items()},
        "mines": mstats | {"n_polygons": int(len(mines)), "area_km2": float(mines.area_km2.sum()),
                           "pans_within_5km_of_mine": int((pans.mine_km <= 5).sum()),
                           "pans_within_10km_of_mine": int((pans.mine_km <= 10).sum()),
                           "median_pan_mine_km": float(pans.mine_km.median())},
        "mines_opened_20km": opened,
        "field": {"ec_vs_share_years_full_spearman": [float(ec_rho[0]), float(ec_rho[1])],
                  "ec_vs_mine_km_spearman": [float(ec_mine[0]), float(ec_mine[1])]},
    }
    pans.to_crs(4326).to_file(os.path.join(OUT, "pans.geojson"), driver="GeoJSON")
    yr.to_csv(os.path.join(OUT, "pan_water_by_year.csv"), index=False)
    h16.to_csv(os.path.join(OUT, "honours_2016_vs_wofs.csv"), index=False)
    fld.drop(columns="geometry").to_csv(os.path.join(OUT, "field_2018.csv"), index=False)
    by_date.to_csv(os.path.join(OUT, "honours_2016_by_date.csv"))
    json.dump(summary, open(os.path.join(OUT, "summary.json"), "w"), indent=1, default=float)
    return summary, pans, yr, h16, s2, fld, mines, pp, pe, lab, prof


if __name__ == "__main__":
    s = main()[0]
    print(json.dumps(s, indent=1, default=float))
