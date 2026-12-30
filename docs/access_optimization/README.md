# Access-aware spatial monitoring optimization
Sangatta mine landscape · spectral change through 2025.

## Reproduce
Required: monitoring-triage outputs, spatial-optimization outputs, original terrain/road export TIFF, Python 3, NumPy, SciPy, GDAL/OGR, Matplotlib.
    python optimize_access_selection.py --terrain M01_Phase43_Terrain_Road_30m.tif --monitoring ./monitoring_triage --spatial ./spatial_optimization --out ./results
    python plot_access_selection.py ./results
Inputs and checksums are recorded. No additional export required. Source data: Copernicus GLO-30 (2024_1) DSM (historical observations), GRIP4 South-East Asia (historical mapped road network); GEE export script included. See https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_DEM_GLO30_2024_1 and https://gee-community-catalog.org/projects/grip/. Retain provider attribution and comply with dataset terms when redistributing.

## Method
- Fixed native UTM 50N (EPSG:32650), 30 m. Terrain input includes 200 pixels (6 km) of padding around 995×996 prior raster. Exact grid, six band descriptions and padding verified.
- Horn 3×3 slope gradient computed on padded elevation DSM; degree slope = arctan of gradient magnitude. Euclidean nearest rasterized mapped-road center distance, truncated at 6,000 m due to finite road extent. This is not network distance; zero means a mapped road in that raster pixel.
- Water mask 0 means no historical water category; valid slope and road distance required. Strict proxy: slope ≤10° and road distance ≤500 m; central ≤15° and ≤1,000 m; broad ≤25° and ≤2,000 m. These illustrative analyst-selected thresholds are not operational safety or access limits. Edited and missing height-error values are reported rather than set to zero.
- Intersect proxy with monitoring triage recent dual-index decline (NDVI and NBR medians 2019–21 vs 2023–25). Baseline 93,347 decline pixels (8,401.23 ha). Qualified area = pixel count × 0.09 ha. Retain original spatial optimization connected hotspot IDs, not new threshold-specific clustering. A hotspot is represented when at least one selected grid contains ≥9 proxy-qualified decline pixels in that hotspot.
- Each grid = one monitoring workload unit, not a cost or visit. At K=25, 50, 100 cells, evaluate both existing spatial optimization selections under each proxy definition. Then select K cells with maximum qualified decline area; break ties by total decline area and cell ID. In diversified MILP maximize number of represented hotspots, with ≥90% of area-only optimum enforced in integer pixels; second stage maximizes qualified area subject to preserved representation. Solver gap and feasibility audited. All nine scenario/capacity combinations solved. Selection identities can vary among exact ties.
- Accessibility proxy is for screening. Copernicus DSM represents historical surface, not necessarily current ground in active mines; road inventory is incomplete, may include non-traversable roads, and does not establish legal or safe access. Water mask historical. No routing, mine permission, actual field costs, safety evaluation, cause attribution, or ground verification. Pixels excluded by proxy may deserve alternative remote review, not dismissal. Reported areas describe spectral change, not confirmed reclamation failure.

## Outputs
- 12-band native-grid GeoTIFF: elevation, slope, capped road distance, water, height error, edit mask, road mask, strict/central/broad proxies, decline flag and original hotspot ID. NoData outside AOI = -9999; missing height error remains NoData.
- GeoPackage: 2,017 nominal grid rectangles, three proxy-qualified area attributes, and central scenario selection flags for each capacity and strategy. coverage_ha is supported area, not nominal polygon area.
- CSV: sensitivity, capacity comparisons, selections (all three scenarios), grid access matrix, solver audit. Manifest records QA and data caveats.
- Comparison figure: central scenario, 50 grids, spatial-only versus access-aware optimization.
