# Data sources, lineage and release boundaries

| Source / provider | Scope | Function | Archive and attribution |
|---|---|---|---|
| USGS Landsat 5/7/8/9 Collection 2 Level-2 optical | 2000–2025, native 30 m | Annual indices, temporal support, matched-date sensor evaluation, LandTrendr | Original user GEE exports; https://www.usgs.gov/landsat-missions/landsat-collection-2 |
| ESA Sentinel-2 SR harmonized | 2019–2025, 10 m NDVI / 20 m NBR band basis | Sample-based recent cross-sensor consistency | GEE COPERNICUS/S2_SR_HARMONIZED; https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED |
| CHIRPS monthly rainfall | 2000–2025 | Seasonal context; not part of operational model | Archived audit; https://www.chc.ucsb.edu/data/chirps |
| Google Earth Engine LandTrendr | 2000–2025 | Q1/Q3/Q5 temporal segmentation of NBR | https://developers.google.com/earth-engine/apidocs/ee-algorithms-temporalsegmentation-landtrendr |
| Copernicus DEM GLO-30 (2024_1) DSM | Historical surface observations, 30 m | Slope and historical water / error masks | COPERNICUS/DEM/GLO30_2024_1; https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_DEM_GLO30_2024_1 |
| GRIP4 South-East Asia | Historical vector road inventory rasterized to 30 m | Distance proxy, not navigation | https://gee-community-catalog.org/projects/grip/; https://www.globio.info/download-grip-dataset |
| Analyst-defined Z00–Z03 | Local study geometry | Partition and area denominator, not concession boundaries | data/study_zones.geojson |
| Reference design | 480 fixed point centers | Sample-based screening; planned independent interpretation | data/locked_samples.csv, design_weights.csv; docs/independent_review_protocol.md |

Original input hashes and filenames are in config/input_manifest.json (six required core source files; additional historical audit inputs listed). User retains exports separately. The release package excludes large scientific rasters and original data ZIPs, includes aggregate tables, figures, local code, analyst-created zones/sample-design inputs and a small pilot support mask. Redistribution of any third-party-derived data, images or geospatial products requires confirming provider terms and retaining attribution before making the repo public. Public license selection is intentionally not finalized; proposed MIT for original code after owner confirmation, separate from data licenses.

## Data model
- Normalized grid: EPSG:32650; 30 m (0.09 nominal ha/pixel), 995×996, origin (538980,84420), affine (30,0,538980,0,-30,84420).
- Annual-cube and uncertainty-model support 773,806; Z00 exact center inclusion 771,985. All monitoring triage statistics use Z00. The raw annual cube export may contain exterior zero-fill; pilot support delimits it. Corrected normalized cube replaces exterior values only. Do not mistake outside support for valid zero.
- Native raster band schemas in raster_band_dictionary.csv (440 rows, covering raw annual cube, archived trajectory and optimization rasters, and terrain input). Trajectory and uncertainty outputs use NoData -32768, except the byte class map. Monitoring triage uses -9999. See per-row schema for exact values.
- Raster values with scale_to_physical=0.0001 need division by 10,000; no scale for counts, flags, true float values. Action and class codes are independent taxonomies, not interchangeable.
- Original 600 m planning rectangles can extend past AOI. Use supported area fields, never polygon nominal area for qualified hectares.
- See action_dictionary.csv, class_dictionary.csv and bitfield_dictionary.csv for coded fields.

## Coverage of source reproduction
The local core runner starts from fixed Earth Engine exports, not raw remote acquisitions. It regenerates model uncertainty, cross-sensor sample consistency, monitoring actions, spatial allocation and access-aware allocation; the earlier observation audit/pilot quality assessment/sensor assessment/annual cube/LandTrendr audit–multi-index screening audit source scripts are retained with their original module reproduction notes and aggregate outputs. Early Earth Engine acquisition scripts were not recovered in the available archives; no claim of exact reacquisition. Reference protocol files are retained as methodology only; no completed independent labels are represented. This draft is not yet a published GitHub repository.
