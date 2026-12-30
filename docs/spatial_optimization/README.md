# Spatial monitoring priority optimization
**Sangatta mine landscape · operational screening through 2025**

## Purpose
Compare two ways of allocating a limited number of 600 m grid cells to review spectral decline: maximum signal area versus diverse hotspot representation. No new GEE export, external field validation, or actual staffing or route schedule is assumed.

## Reproduce
Extract monitoring triage Operational Intelligence ZIP into an input directory; the script reads `monitoring_actions.tif` and `planning_grid_queue.csv`. Python 3, NumPy, SciPy (MILP/HiGHS), GDAL/OGR with GEOS, and Matplotlib required. Use a matching installed GDAL Python binding.
```bash
bash run_all.sh /path/to/monitoring_triage /path/to/spatial_optimization
```
Main results, threshold sensitivity, two additional retention sweep runs, and figure are generated automatically. The main scenario uses 25, 50, 100 cells and 90% retention. CLI can override capacity, retention, hotspot minimum, overlap minimum and solver time limit. Equal-optimal solutions can differ in selected cell identity; objectives and feasibility are decisive.

## Methods
- Recent decline is monitoring triage action 1 (both Landsat NDVI and NBR median changes <= −0.10, 2019–21 vs 2023–25; valid data in both epochs). Native EPSG:32650, 30 m.
- Eight-neighbor spatial connected components; retain >=25 pixels (2.25 ha) as an illustrative hotspot minimum. A hotspot is represented only when at least one selected cell intersects >=9 hotspot pixels (0.81 ha). This is a sampling opportunity, not complete coverage of that hotspot or a point visit. No cause attribution.
- Variables x_i and y_j are binary for selected cell i and represented hotspot j; a_i is recent-decline pixel count; A(K) is maximum area achievable with K equal-effort cells; B_ji is a qualified overlap indicator.
- Area-only: sort by decreasing a_i, break ties by monitoring triage historical-loss area, evidence-gap area, then cell ID. This maximizes area with K cells.
- Diversified stage 1: maximize sum(y_j) subject to sum(x_i)=K, sum(a_i*x_i)>=ceil(rho*A(K)), and y_j<=sum(B_ji*x_i). Stage 2: maximize sum(a_i*x_i) while preserving the stage-1 hotspot count and constraints. Exact integer pixel arithmetic for retention. Both objectives are verified for chosen incumbents; report solver status and gap. Area is measured within grid, not total cluster area.
- Threshold sensitivity: re-rank by decline area at 0.05 and 0.15; compare top-K overlap/Jaccard and economic-free area retention. Also test fixed diversified selections' area at both alternative thresholds. No claim of hotspot-ID stability across thresholds.
- Component minimum sensitivity 4, 9, 25, 40, 100 pixels; K=50 retention sweep 80%, 90%, 95%. These are analyst choices, not calibrated operational limits.
- Each grid = one workload unit. No access, cost, terrain, safety, ownership or operation-specific constraints. The alternative maximizes count, treating qualified hotspots equally; it does not rank ecological harm.

## Results and limitations
179 retained hotspots (7,630.11 ha of 8,401.23 ha decline footprint), all reachable under the overlap definition. For 50 cells, compare 3 vs 25 represented hotspots while retaining 90.62% of area-only maximum (1,628.37 vs 1,796.94 ha). At alternative 0.15 threshold the diversified selection retains 88.99% of alternative maximum; the 90% floor is only guaranteed at the optimization threshold.
The minimum-patch rule excludes small scattered clusters from the representation objective, but all recent-decline pixels count toward area. No claim of exhaustive or statistically representative field coverage. Candidate hotspots may involve non-mining changes.

## Outputs
- `decline_hotspots.tif`: integer IDs (1–179), 0 in AOI outside retained clusters, nodata −9999 outside AOI.
- `spatial_selection.gpkg`: grid selection flags for six main scenarios; valid multipart hotspot polygons derived from raster. Grid rectangular area is nominal; valid-area coverage_ha is the actual supported area.
- CSV: hotspot inventory, capacity scenarios, selected cells, grid selection matrix, solver audit, threshold rank stability, retention sensitivity. `run_manifest.json` and `quality_checks.json` document checks. Main figure compares K=50 selections and capacity scenarios.
