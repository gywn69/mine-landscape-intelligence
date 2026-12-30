# Operational decision intelligence
**Case study: Sangatta mining landscape, Indonesia · screening period through 2025**

## What this adds
A reproducible, rule-based workload triage raster and 600 m planning-cell queue. It is not a mine boundary, risk probability, cause attribution, regulatory audit, certified reclamation map or accuracy assessment. Results include non-mine landscape processes. No new Earth Engine export is required.

## Inputs and reproducibility
Extract these into one input folder (retain original filenames):
- uncertainty assessment Model Uncertainty Evidence: `uncertainty_q1_q3_q5.tif` and `study_zones.geojson`.
- annual cube Landsat spectral cube: 2016–2019, 2020–2023, and 2024–2025 TIFFs.
- cross-sensor assessment Automated CrossSensor Results: `automated_recent_change_screen.csv` (point sample only).
Use Python 3 with NumPy, GDAL Python bindings and Matplotlib (system GDAL version must match bindings).
```bash
python build_monitoring_actions.py --inputs ./inputs --screen ./automated_recent_change_screen.csv --out ./results
python plot_monitoring_actions.py ./results
```
The exact center-of-pixel Z00 intersection limits analysis to upstream supported cells. UTM EPSG:32650, native 30 m pixel = 0.09 ha. Zones Z01–Z03 partition the AOI; Z00 is their aggregate. No resampling is used.

## Evidence and action rules
Median annual harmonized Landsat NDVI and NBR for 2019–2021 versus 2023–2025. Joint year eligibility: both indices in [-1,1], each observation count >=3; at least two joint valid years per epoch. Delta = late minus early. Direction is decrease <= -0.10, increase >= +0.10, otherwise stable. The 0.10 threshold is a screening choice, not an externally calibrated decision threshold; 0.05 and 0.15 are tested.

Priority in rule evaluation (not a probability or ranking of environmental risk):
1. Recent dual-index decline: both deltas <= -threshold, regardless of historical model agreement. Investigate cause.
2. Evidence gap/disagreement (code 3): if not code 1, any insufficient recent coverage, discordant recent index directions, fewer than 3 fitted models, lack of unanimous MMU class, or Q3 uncertain/small-patch code 8/9. Resolve evidence first.
3. Historical corroborated loss (code 2): if neither above, all three models detected loss, none have MMU rebound and Q3 MMU class 3 (corroborated loss without paired event) or 7 (later loss). Inspect historical trajectory.
4. Persistent rebound candidate (code 4): if neither above, all three models classify persistent rebound.
5. Rebound candidate (code 5): if neither above, all three models classify rebound (5/6).
6. Other consistent baseline (code 6): remainder, routine scan; not necessarily pristine or unchanged.

Reason flags in raster are additive bits: 1 recent dual decline, 2 historical corroborated no-rebound criterion, 4 insufficient recent data, 8 direction disagreement, 16 model count !=3, 32 MMU class not unanimous, 64 Q3 class 8/9, 128 unanimous persistent, 256 unanimous rebound. Flags can overlap; action codes are exclusive. Raster nodata = -9999.

600 m cells are fixed grid rectangles (edge cells truncated to raster), not real operating blocks. Cell hectares count only supported pixels, not rectangle geometry area. Queue sorted lexicographically by decline hectares, historical-loss hectares, evidence-gap hectares, then stable cell ID. This prioritizes magnitude of spectral decline, not economic or environmental severity. Dominant zone is based on supported pixels. Ties resolved by cell ID, not by urgency.

480 cross-sensor assessment sample point outcomes are spatially joined against the action raster. They are *not* independent field truth and are not extrapolated to unsampled pixels. Point analysis used its own eligibility procedure; some disagreement may arise from coverage choices as well as sensor response. No accuracy claims or statistically representative area inference.

## Outputs
- Operational actions multiband GeoTIFF (action code, two deltas, epoch valid-year counts, historical model diagnostics, reason flags, zone).
- Planning grid GeoPackage and ranked CSV.
- Zone-specific counts, threshold sensitivity, sample overlay CSV/GeoJSON, cross-tab, run manifest.
- Map figure and reproducible Python scripts.
