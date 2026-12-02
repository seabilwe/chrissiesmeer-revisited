# Chrissiesmeer revisited

My BSc Honours project (Wits, 2018) mapped the water in 49 pans around Chrissiesmeer, Mpumalanga, from 13 Landsat 8 images of 2016. This repository goes back to it with 35 years of open satellite data: it checks the 2016 maps, classifies every pan as permanent, seasonal or temporary, and puts the pans next to the coal mines and power stations around them.

The story map is at https://seabilwe.github.io/model-chrissiesmeer.html.

## What came out

* **The 2016 maps hold up, mostly.** Against Digital Earth Africa's water classification of the same 13 scenes, the honours NDWI maps agree on which pans are big and which are small (r = 0.98 across 45 pans), but found about 53% more water on an average day, and more than four times as much in the ten smallest pans. The NDWI threshold counted wet mud and grassy edges as water.
* **2016 was a dry year.** Only 31 of 92 pans held water for most of 2016, the fewest since the mid-1990s; 74 did in 2018 and 85 in 2023, the wettest year since 1990.
* **92 pans, not 49.** 15 permanent, 51 seasonal and 26 temporary. Most pans are seasonal, as the report concluded, but the permanent ones hold 68% of the pan area.
* **Mines are close.** Within 20 km of the Chrissiesmeer Protected Environment, 58 mine sites cover 70 km² (2019 outlines). About 6 km² of that ground had been opened by 1999 and 44 km² by 2023. 12 pans are within 10 km of a mine.
* **Field readings, corrected.** The 15–16 April 2018 conductivity values were recorded as mS/cm; they are µS/cm (about 100 to 4 000).

## Method

* **Pans:** Water Observations from Space (WOfS, Digital Earth Africa): cells where water was seen in at least 10% of clear Landsat looks since 1984, patches of at least 0.01 km², kept if the NFEPA wetland map calls them depressions (dams and river channels are left out).
* **Each year, 1990–2024:** WOfS annual frequency. A cell is water in a year if it was wet in at least half that year's clear looks. A pan's hydroperiod is read from its wettest part (90th percentile of frequency): permanent if water all year in at least 80% of years, seasonal if water for part of the year in at least two years in three, temporary otherwise. 1992–1995 are left out of the classes: after the early-1990s drought WOfS saw almost no water, even in Lake Chrissie, and shallow muddy water may simply not have been detected.
* **2016 check:** honours NDWI water areas against single-scene WOfS on the same dates, for pans at least 90% clear.
* **Mines:** Maus et al. (2022) global mining polygons v2. A 60 m cell inside them counts as opened in the first year Landsat fractional cover shows median bare ground of at least 40% two years running.
* **Rain:** TerraClimate monthly precipitation, summed July to June.

## Run it

```bash
pip install -r requirements.txt
# 1. Open inputs (needs GDAL; Digital Earth Africa, PANGAEA, WRI, TerraClimate; about 400 MB kept):
python scripts/fetch_inputs.py
# 2. The honours data (not in this repository) go in data/honours/, and the SAPAD outline of the
#    Chrissiesmeer Protected Environment in data/raw/sapad_chrissiesmeer_pe.geojson
# 3. The analysis and the web export:
python src/analysis.py
python scripts/web_export.py
python -m pytest -q
```

Outputs in `data/outputs/`: the pans with their class (GeoJSON), water by pan and year, the 2016 comparison, the field readings, and `summary.json`.

## Limits

* Landsat sees open water. Pans under reeds or sedges, and very small pans, are under-counted.
* Eight field readings on one day show how different the pans are; they cannot show change, or link a pan to a mine.
* Mines and pans are mapped side by side. How water moves between them underground needs field work.
* The pans are on private land.

## How to cite

> Tilodi, S.P.L. (2026). *Chrissiesmeer revisited: the pans of the Mpumalanga Lake District, then and now* (Version 0.1.0) [Computer software]. https://github.com/seabilwe/chrissiesmeer-revisited

The original study: Tilodi, S.P.L. (2018). *Classification of depressional wetlands in Chrissiesmeer, Mpumalanga, South Africa.* BSc Honours research report, University of the Witwatersrand. Supervisor: Prof Christopher Curtis.

## Data and credits

Digital Earth Africa (WOfS, fractional cover, Sentinel-2 GeoMAD) from USGS/NASA Landsat and ESA Copernicus Sentinel-2; Maus et al. (2022), *Scientific Data* 9, 433, mining polygons v2 (PANGAEA); WRI Global Power Plant Database v1.3; TerraClimate (Abatzoglou et al. 2018); DFFE South African Protected Areas Database 2026 Q2; NFEPA wetlands (Nel et al. 2011). Sediment results quoted in the story: Curtis et al. (2024), *Science of the Total Environment* 938, 173493. Field and lab photos and readings: Seabilwe Tilodi, April and May 2018.

A personal project, not affiliated with or endorsed by any organisation whose data are used. Code licence: MIT.
