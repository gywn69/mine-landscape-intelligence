# Multi-index trajectory screening (Q3)

Deterministic spatial screening using the historical NBR LandTrendr event chronology from spectral event extraction and annual Landsat NBR, NDVI, NDMI, BSI and EVI composites from sensor and annual-cube assessment.3. **This is not supervised classification, an accuracy assessment, or verified reclamation/land use acreage.** Z03 is a reference candidate, not independently validated control. No new GEE export required for baseline.

## Rules
For the primary loss, compare annual observed index medians near start and trough vertices; for paired rebound, compare near trough and fitted peak. Endpoint windows are at most ±1 year, split by midpoint to ensure no shared annual observations, and each needs at least one valid Q3 annual composite (index-specific observation count ≥3). Missing evidence never counts as agreement. Positive oriented change means expected direction: loss = NDVI↓, EVI↓, NDMI↓, BSI↑; rebound opposite. Thresholds in index units (NDVI 0.10, NDMI 0.08, BSI 0.08, EVI 0.08). Baseline requires ≥3 out of 4 votes and at least one vegetation-family and one moisture/bare-family agreement. Indices are correlated and not independent observations. Thresholds provisional and uncalibrated; scenarios multiply thresholds by 0.75 and 1.25 with 2 and 4 votes, respectively; low scenario still requires ≥3 available. Strict scenario requires all four available. Different rules may change review classes; class agreement is not probability.

Persistence requires corroborated peak rebound, no later qualifying NBR loss, trough ≤2022, fitted recovery window-end ratio ≥0.75, all Q3-valid observed annual NBR in 2023–2025 ≥ fitted trough + 0.5×primary loss magnitude, and supportive recent change vs trough (same multi-index rule, recent endpoint centered at 2024). This is a persistent spectral rebound candidate across three observed years, not confirmed ecological recovery or continuous ground condition.

Technical screen from spectral event extraction: reconstructed RMSE ≤0.15, ≥20 valid NBR years and no fitted NBR outside physical range. No qualifying event does not mean stable: low observed variability class additionally requires ≥20 valid years for each of five indices and observed max–min ranges ≤0.25 NBR/NDVI/EVI and ≤0.20 NDMI/BSI. All other no-loss pixels are unresolved/variable. Later qualifying NBR loss is prioritized over earlier rebound, only primary event is multi-index corroborated in that class. Other temporal quality flags are inherited and retained; 2013 crossing and censored onset are not silently removed.

Spatial screening: independent 8-neighbor connected components within each raw event class (2–7); <9 pixels (<0.81 ha) become class 9 review in the MMU layer, never silently relabeled stable. Raw classifications are preserved and sensitivity scenarios are pixel-based. MMU rule provisional. Pixel area = 0.09 ha nominal EPSG:32650 projected area. Zonal statistics use original center-in-polygon zones, SUPPORT includes original 1,821 extra boundary pixels. Do not mix denominators.

## Outputs
- 40-band Float32 evidence stack, EPSG:32650, 30 m, NoData -32768. Class codes, votes, available, flags and patch sizes are integer-valued floats. Oriented deltas are true index units; invalid comparison is NoData, available-count band is zero when missing. Recent metrics exported only for paired rebound with trough ≤2022. *_MIN_VALID_YEARS_* is minimum number of valid years across two windows.
- Byte class GeoTIFF, palette, NoData=255. Code dictionary CSV.
- Area by zone (raw and MMU), sensitivity by scenario, supporting-index vote audit, zone summary, QA gates.
- Source scripts and figure. No external ground reference acquired.

## Reproduce
Python + GDAL, NumPy, SciPy; pandas and matplotlib for plots.
```
python screen_trajectories.py --events spectral_event_metrics.tif --cube raw_cube --zones study_zones.geojson --out results
python plot_trajectories.py
```
The plot script reads CSV files from its own directory.
