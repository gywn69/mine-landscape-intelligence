# Mine Landscape Intelligence

**An Uncertainty-Aware Geospatial Framework for Environmental Monitoring and Spatial Optimization**

*Sangatta, East Kalimantan, Indonesia | 2000–2025*

A reproducible remote-sensing and spatial decision-support case study that translates long-term landscape trajectories into an evidence-aware monitoring strategy. The framework combines Landsat time-series segmentation, multi-index corroboration, Sentinel-2 consistency assessment, uncertainty screening, and capacity-constrained spatial optimization.

**Core question:** How can environmental monitoring teams allocate a limited number of inspection units across a mining landscape without overlooking dispersed change hotspots, uncertain evidence, or terrain and road-proximity constraints?

[Key findings](#key-findings) · [Methodology](#methodology) · [Reproduce the analysis](#reproduce-the-analysis) · [Repository structure](#repository-structure) · [Limitations](#limitations)

![Access-aware spatial monitoring optimization under the central proxy scenario](results/access_optimization/access_aware_optimization.png)

*Figure 1. Comparison of monitoring selections under the same 50-cell capacity and historical terrain/road-proximity proxy. These are candidate review locations, not approved field inspection sites.*

## Key findings

| Result | Evidence |
| --- | --- |
| **26 years of landscape history** | 2000–2025 Landsat time series, 30 m resolution; 771,985 supported pixels covering 69,478.65 nominal ha. |
| **74.28% model agreement** | Exact minimum-mapping-unit class agreement across three observation-support scenarios (Q1/Q3/Q5). |
| **8,401.23 ha of recent spectral decline** | 12.09% of the study area meets the dual-index decline rule for 2019–2021 versus 2023–2025. |
| **8.33× hotspot representation** | With 50 planning cells, diversified optimization represents 25 hotspot IDs versus 3 for area-only selection, retaining 90.62% of maximum captured decline area. |
| **49.01% more proxy-qualified decline area** | At the same 50-cell capacity, access-aware diversification captures 1,431.18 ha versus 960.48 ha for the previous diversified selection evaluated with the same central proxy. |

The results describe **spectral evidence, model agreement, and optimization performance**, not mine-attributed damage, verified reclamation outcomes, classification accuracy, or safe field access.

### 1. Evidence-aware environmental monitoring

The operational triage partitions the entire Z00 analytical study area into six mutually exclusive actions. Instead of forcing uncertain pixels into a disturbance or recovery category, the workflow explicitly retains evidence gaps and model disagreement for review.

| Suggested monitoring action | Area (ha) | Share of Z00 |
| --- | ---: | ---: |
| Investigate recent dual-index decline | 8,401.23 | 12.09% |
| Inspect historical corroborated loss | 3,168.90 | 4.56% |
| Resolve evidence gaps or disagreement | 24,291.27 | 34.96% |
| Monitor persistent spectral rebound candidates | 6,850.80 | 9.86% |
| Track other spectral rebound candidates | 2,061.90 | 2.97% |
| Routine scan of other consistent baseline | 24,704.55 | 35.56% |
| **Total** | **69,478.65** | **100.00%** |

![Spatial distribution of operational monitoring actions](results/monitoring_triage/monitoring_actions.png)

*Figure 2. Decision-rule-based monitoring actions. The review category is not equivalent to missing satellite coverage; rebound is not proof of ecological recovery.*

Source: [action areas by zone](results/monitoring_triage/action_by_zone.csv) · [action definitions](docs/action_dictionary.csv).

### 2. Spatial prioritization beyond area ranking

An area-only approach can concentrate monitoring effort in a few large clusters. This framework uses mixed-integer linear programming (MILP) to maximize the number of distinct decline hotspots represented while retaining at least 90% of the area-only optimum for a fixed monitoring capacity.

| Monitoring capacity | Area-only hotspot IDs | Diversified hotspot IDs | Area retained |
| ---: | ---: | ---: | ---: |
| 25 cells | 2 | 16 | 90.82% |
| 50 cells | 3 | 25 | 90.62% |
| 100 cells | 6 | 46 | 90.17% |

At 50 cells, the area-only selection captures 1,796.94 ha, while the diversified selection captures 1,628.37 ha. This is an explicit trade-off between captured signal area and geographical representation.

![Area-only and hotspot-diversified spatial selection](results/spatial_optimization/spatial_optimization.png)

*Figure 3. Spatial selections and capacity trade-offs. A represented hotspot requires at least nine overlapping decline pixels within a selected cell; representation does not mean that the entire hotspot is covered.*

Source: [capacity scenarios](results/spatial_optimization/capacity_scenarios.csv) · [retention sensitivity](results/spatial_optimization/retention_sensitivity.csv).

### 3. Incorporating terrain and road proximity

A second optimization incorporates a historical terrain and road-proximity proxy. Under the central scenario (DSM-derived slope ≤15°, mapped-road distance ≤1 km, historical water excluded), 5,670.45 ha of the recent-decline footprint meets the proxy criteria.

The following comparison holds both the proxy definition and monitoring capacity constant:

| Strategy, 50 cells | Proxy-qualified decline (ha) | Represented hotspot IDs | Cells with qualified decline |
| --- | ---: | ---: | ---: |
| Original diversified selection | 960.48 | 19 | 41/50 |
| Access-aware area-only selection | 1,580.13 | 4 | 50/50 |
| **Access-aware diversified selection** | **1,431.18** | **26** | **50/50** |

Compared with the original diversified selection, the access-aware diversified model captures **49.01% more proxy-qualified area** and represents **36.84% more hotspot IDs**. It also retains 90.57% of the access-aware area-only optimum.

All nine tested access-scenario/capacity combinations reported zero MILP optimality gap in both stages. These are optimal solutions for the defined mathematical proxy, not evidence of actual access, cost savings, or route efficiency.

Source: [capacity comparison](results/access_optimization/capacity_comparison.csv) · [access sensitivity](results/access_optimization/access_sensitivity.csv) · [solver audit](results/access_optimization/solver_audit.csv).

## Study area and data

The case study covers an analyst-defined landscape around Sangatta, East Kalimantan. Z00 is the entire analytical study area; Z01–Z03 are its spatial subdivisions (stable analytical zone IDs). These boundaries are not official mining concessions, surveyed mine footprints, or independently verified controls.

- **Period:** 2000–2025 (26 complete calendar years).
- **Working grid:** WGS 84 / UTM zone 50N (EPSG:32650), 30 m, 0.09 nominal ha per pixel.
- **Annual cube:** 286 bands across 26 years, containing NBR, NDVI, NDMI, BSI, EVI and observation-support information.
- **Recent cross-sensor assessment:** 2019–2025, 480 fixed sample locations.
- **Optimization:** 2,017 nominal 600 m planning cells; 179 retained decline hotspots.

| Dataset | Role in the workflow |
| --- | --- |
| Landsat 5/7/8/9 Collection 2 Level-2 | Historical spectral trajectories and annual observation support |
| Sentinel-2 SR Harmonized | Recent NDVI and NBR sample-level consistency |
| CHIRPS monthly rainfall | Seasonal context and observation-window assessment |
| Copernicus DEM GLO-30 (2024_1) | Historical DSM-derived slope and water mask |
| GRIP4 South-East Asia | Historical mapped-road proximity |
| Analyst-defined study zones and fixed sampling design | Spatial aggregation, consistency assessment, and reproducibility |

See [data lineage, source attribution and redistribution boundaries](docs/DATA.md) and the [input manifest](config/input_manifest.json).

## Methodology

```mermaid
flowchart TD
    A["Data acquisition and observation audit"] --> B["Annual Landsat cube and LandTrendr segmentation"]
    B --> C["Multi-index screening and Q1/Q3/Q5 disagreement"]
    B --> D["Landsat–Sentinel-2 sample consistency"]
    C --> E["Evidence-aware operational triage"]
    D --> E
    E --> F["Hotspot representation and capacity-constrained MILP"]
    F --> G["Terrain/road-proximity-aware MILP"]
    G --> H["Monitoring priorities, sensitivity tests and audit trail"]
```

The six modules mirror the function-based repository structure.

| Module | Analytical implementation | Repository evidence |
| --- | --- | --- |
| Observation audit | Seasonal-window evaluation, valid acquisition support, pilot diagnostics and cross-sensor transform testing. | [Observation audit](docs/observation_audit/README.md), [Pilot quality assessment](docs/pilot_quality/README.md), [Sensor assessment](docs/sensor_assessment/README.md) |
| Historical trajectories | Annual cube normalization, NBR LandTrendr segmentation, loss/rebound event extraction. | [Annual cube](docs/annual_cube/README.md), [Landtrendr audit](docs/landtrendr_audit/README.md), [Spectral event extraction](docs/spectral_events/README.md) |
| Evidence and uncertainty | Multi-index rules, spatial MMU, observation-threshold sensitivity, and recent cross-sensor assessment. | [Multi-index screening](docs/trajectory_screening/README.md), [Uncertainty assessment](docs/uncertainty/README.md), [Cross-sensor assessment](docs/cross_sensor/README.md) |
| Operational triage | Recent dual-index change, historical trajectories and disagreement translated into six review actions. | [Monitoring triage](docs/monitoring_triage/README.md) |
| Spatial allocation | Connected components and two-stage MILP with fixed cell capacity and area-retention constraints. | [Spatial optimization](docs/spatial_optimization/README.md) |
| Access-proxy allocation | Slope/water/road-proximity constraints, re-optimization, and scenario comparisons. | [Access-aware optimization](docs/access_optimization/README.md) |

### Historical trajectories and uncertainty

The annual cube is screened for observation support and valid data. An exterior zero-fill issue in the original export is corrected only outside the known support mask; valid interior zeros are preserved. The identity sensor baseline is retained following evaluation of candidate sensor transformations.

LandTrendr is fitted to annual NBR using Q1, Q3 and Q5 minimum-observation scenarios. Q3 is the baseline. Indicative historical thresholds are 0.15 NBR loss and 0.10 rebound gain; baseline corroboration requires at least three of four supporting indices (NDVI, NDMI, BSI and EVI), including both vegetation and moisture/bare-surface evidence. Raw trajectories and review flags are retained; event patches smaller than nine pixels are assigned to review in the MMU layer.

The three-model exact MMU class agreement is 74.28% (573,425 of 771,985 Z00 pixels). Agreement includes no-event and review classes; it is neither a probability of correctness nor independent validation.

![Observation-threshold model disagreement](results/uncertainty/uncertainty_map.png)

*Figure 4. Spatial model disagreement under different annual observation requirements.*

### Cross-sensor corroboration

Landsat and Sentinel-2 NDVI and NBR are compared at 480 fixed sample locations over 2019–2025. The analysis uses design weights and eligible paired observations.

| Consistency metric | NDVI | NBR |
| --- | ---: | ---: |
| Eligible sample-years | 3,296 / 3,360 | 3,301 / 3,360 |
| Pooled weighted Pearson correlation | 0.9382 | 0.9445 |
| Weighted directional agreement at ±0.10 | 88.88% | 92.17% |
| Directional agreement excluding both-stable pairs | 67.95% | 77.63% |

The active-change comparison is deliberately included: high overall correlation and directional agreement can coexist with disagreement on changing locations. Repeated sample-years are not independent reference observations.

![Landsat and Sentinel-2 annual agreement](results/cross_sensor/results/fig_annual_cross_sensor_agreement.png)

*Figure 5. Sample-level cross-sensor consistency, not wall-to-wall validation or independent classification accuracy.*

Sources: [annual agreement](results/cross_sensor/results/annual_agreement_metrics.csv) · [threshold sensitivity](results/cross_sensor/results/change_threshold_sensitivity.csv) · [active-change agreement](results/cross_sensor/results/active_change_agreement_0.10.csv).

### Recent decline and optimization formulation

Recent decline requires both Landsat NDVI and NBR median changes to be ≤ −0.10 when comparing 2019–2021 with 2023–2025, with at least two jointly valid annual observations per epoch. The change mask is partitioned into eight-neighbor connected components. The representation objective retains hotspots of at least 25 pixels (2.25 ha), while all eligible decline pixels contribute to the area objective.

For a fixed capacity `K`, let `x_i` indicate selection of planning cell `i`, `y_j` indicate representation of hotspot `j`, `a_i` denote eligible decline pixels in each cell, and `B_ji` indicate qualified cell–hotspot overlap.

```text
Stage 1: maximize Σ y_j
Subject to:
  Σ x_i = K
  Σ a_i x_i ≥ ceil(ρ × A(K))
  y_j ≤ Σ B_ji x_i    for each hotspot j
  x_i, y_j ∈ {0, 1}

Stage 2: maximize Σ a_i x_i
         while preserving the optimal hotspot count and all constraints.
```

Here `A(K)` is the maximum eligible decline area (in pixels) achievable with `K` cells, and `ρ` is the area-retention floor (0.90 in the main scenario). The access-aware formulation uses proxy-qualified pixels and overlaps instead of the unrestricted counterparts.

The sensitivity analysis evaluates observation thresholds, change thresholds, minimum component size, area-retention requirements and strict/central/broad access-proxy definitions. The retention guarantee is conditional on the optimized threshold and proxy, not transferable to every alternative scenario.

## Reproduce the analysis

### 1. Inspect the archived results

The repository includes source code, figures, aggregate result tables, small fixed design/geometry inputs and audit evidence. Archived numerical consistency checks can be run without GIS libraries or original satellite exports:

```bash
python tests/verify_metrics.py --archived
```

### 2. Set up the local environment

A suggested Conda environment is provided:

```bash
conda env create -f environment.yml
conda activate mine-landscape-gis
```

The actual replay used separate geospatial and tabular Python environments; see the [recorded package versions](results/reproducibility/) and [reproducibility notes](docs/REPRODUCIBILITY.md). The suggested combined Conda environment has not been independently tested.

### 3. Replay the core analysis

Obtain the six original Earth Engine export inputs listed as `core_required` in [config/input_manifest.json](config/input_manifest.json). Place them in a local directory named `raw/` using the exact filenames and unmodified bytes. Bulk source exports are not bundled in the repository.

```bash
python run_core.py --raw ./raw --out ./outputs
```

Use a new or empty output directory. The runner verifies SHA-256 input hashes, executes the core uncertainty, cross-sensor, triage and optimization modules, and records per-step logs. It can also accept separate Python interpreters through `--geo-python` and `--table-python`.

The fixed-input local replay does not require a GEE session, API token or internet connection. Allow several GB of temporary storage and sufficient RAM for raster processing. The archived GEE JavaScript scripts can be inspected separately in [gee/](gee/); earlier acquisition scripts were not recovered, so exact remote reacquisition is not demonstrated.

### Reproducibility status

| Audit scope | Recorded outcome |
| --- | --- |
| Core replay comparisons | 32/32 passed (51 raster bands compared exactly; 28 CSV tables compared byte-for-byte or within numerical tolerances) |
| High-level regression evidence checks | 23/23 passed on archived and regenerated evidence |
| Q1/Q3/Q5 internal QA | 398/398 passed |
| Access-aware MILP scenario/capacity combinations | 9/9 reported zero solver gap in both stages |
| Independent human or field validation | Not completed |
| Exact source-platform reacquisition and GitHub CI execution | Not demonstrated |

These are reproducibility, consistency and feasibility checks—not predictive model accuracy.

Audit artifacts: [replay summary](results/reproducibility/replay_summary.json) · [comparison table](results/reproducibility/replay_comparison.csv) · [metric audit](results/reproducibility/metric_audit.json) · [release naming and integrity checks](results/reproducibility/release_checks.json).

## Repository structure

```text
.
├── README.md
├── environment.yml
├── run_core.py
├── config/                # Input manifest and checksums
├── data/                  # Study zones, sample design and support inputs
├── gee/                   # Earth Engine export scripts
├── src/
│   ├── observation_audit/
│   ├── pilot_quality/
│   ├── sensor_assessment/
│   ├── annual_cube/
│   ├── landtrendr_audit/
│   ├── spectral_events/
│   ├── trajectory_screening/
│   ├── uncertainty/
│   ├── reference_assessment/
│   ├── cross_sensor/
│   ├── monitoring_triage/
│   ├── spatial_optimization/
│   └── access_optimization/
├── results/               # Evidence tables, charts and maps
├── docs/                  # Methods, source lineage and dictionaries
├── tests/                 # Regression and replay checks
└── .github/workflows/     # Automated checks configuration
```

The core replay can regenerate raster evidence stacks, monitoring-action maps, hotspot IDs, GeoPackage planning selections, optimization tables and figures. Large raster and vector outputs are intentionally excluded from this lightweight release candidate.

## Practical relevance

The workflow demonstrates how geospatial analysis can support environmental monitoring and reclamation-planning discussions without treating satellite indices as direct measures of reclamation success. Potential applications include:

- Screening large landscapes for candidate environmental changes.
- Prioritizing areas that require additional evidence or independent review.
- Comparing monitoring allocations under a transparent capacity constraint.
- Quantifying the trade-off between captured signal area and hotspot representation.
- Adapting a reproducible decision-support approach to other extractive-industry landscapes after local calibration and validation.

**Technical stack:** Google Earth Engine · Python · GDAL/OGR · NumPy · SciPy (MILP/HiGHS) · pandas · Matplotlib · Landsat · Sentinel-2 · GeoTIFF · GeoPackage.

## Limitations

- **Attribution:** spectral decline and rebound may reflect mining, vegetation dynamics, agriculture, fire, hydrology, seasonal variability or other processes. The framework does not establish cause or operator responsibility.
- **Reference evidence:** the independent interpretation protocol is documented but not completed. Cross-sensor consistency and model agreement do not substitute for ground observations or independent labels.
- **Thresholds:** spectral, minimum-patch, observation-support and access-proxy thresholds are analyst-selected screening parameters, not locally calibrated operational standards.
- **Accessibility:** the historical DSM and road inventory do not establish current terrain, navigability, ownership, authorization or safety. Road distance is Euclidean, not routed. Excluded pixels may still warrant remote review or other investigation.
- **Optimization:** each cell represents one illustrative workload unit, not measured staff time, cost or an actual site visit. The objective does not quantify ecological harm.
- **Reproducibility:** the audited core begins with fixed Earth Engine exports; earlier acquisition code and exact remote replay are incomplete.

For source-file compatibility, see [evidence lineage](docs/PROVENANCE.md).

See the [scientific claim register](docs/CLAIMS.md), [independent review protocol](docs/independent_review_protocol.md), and [data limitations](docs/DATA.md) for the detailed qualifiers behind reported results.

## Release status and attribution

Independent GIS portfolio case study. No company affiliation, endorsement, commercial deployment, regulatory conclusion, or field access approval is implied.

This is a publication-ready portfolio package, pending licensing and source redistribution review. Code licensing and the redistribution terms of third-party-derived data and figures must be confirmed before an open-source release. Source providers and attribution requirements are documented in [docs/DATA.md](docs/DATA.md).

When referencing this project, use the title **Mine Landscape Intelligence: An Uncertainty-Aware Geospatial Framework for Environmental Monitoring and Spatial Optimization** (Sangatta case study, 2000–2025) and cite the corresponding result table or claim ID.
