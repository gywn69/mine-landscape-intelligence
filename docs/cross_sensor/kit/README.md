# Automated cross-sensor corroboration
No manual annotations required. The previous AI-assisted blind pilot is archival and is NOT used as a ground-truth reference or to tune these thresholds.

## Workflow
1. Run sentinel2_cross_sensor.js in Google Earth Engine. The compact base-36 grid encoding exactly reconstructs all 480 locked sample IDs and 30 m cell centers. Export three CSV batches to the configured Drive folder and ZIP them together.
2. Run:
```bash
python evaluate_cross_sensor.py s2_exports.zip landsat_annual_2019_2025.csv locked_samples.csv design_weights.csv results
```
Requires Python 3, pandas and numpy.  No reviewer UI or labels required.

## Methods
Existing Landsat annual cube indexes and counts extracted at the exact 480 centers (all 3,360 point-years). Index integer scale factor 10,000; no-data sentinel -32768. Reproduce with extract_landsat.py using Python GDAL and numpy and original annual cube spectral cube ZIP.
S2 annual per-scene index medians over the 30 m target sampled on 3x3 aligned 10 m grid. NDVI B8/B4 native 10 m; NBR B8A/B12 native 20 m, nearest-neighbor sampling at 10 m does not create extra independent information. SCL 4/5/6 mask, scene cloud <80%, count valid scene observations not unique dates. Median S2 target value from at least 7 of 9 eligible cells with at least 3 scene observations each. Landsat annual index must have >=3 valid observations. Results represent differing sensors, spectral responses, grids, masks, temporal sampling and aggregation. A conditional comparison rather than a formal design-based accuracy estimate.
Paired annual indices: bias S2−Landsat, MAE, RMSE, Pearson correlation, design-weight-adjusted descriptive metrics and resolved weight coverage.
Paired change: median 2023–25 minus median 2019–21 using the same eligible years across sensors; >=2 paired years per window; classify increase/stable/decrease at thresholds 0.05, 0.10, 0.15 and generate agreement matrices. These are pre-specified sensitivity thresholds, not validated event thresholds. No model class or predicted reclamation label used for evaluation; design weights only.

## Real pilot diagnostic (not final method)
pilot_ndvi_diagnostic.csv uses previously exported 30-point annual median red/NIR reflectance (NDVI calculated after reflectance median), a different statistic from the new per-scene index median. QA >=7/9 core pixels with scene count >=3 and Landsat NDVI count >=3. 203 of 210 pairs eligible, Pearson r = 0.915747, mean absolute difference 0.085818, mean S2−Landsat bias -0.070546. These pooled repeated observations are exploratory, not independent samples for inferential tests. No NBR diagnostic until new S2 export.

## Limitations
Not an accuracy assessment of 2000–2025 land-change classification or confirmed mine reclamation. Historical period lacks comprehensive independent comparable optical observations; retain historical model uncertainty and report only recent observation agreement. Thresholds are not ground truth, and neither sensor is assumed correct. Sample weighting provides conditional descriptive comparisons for resolved records and is not an unbiased claim for missing data. No reviewer labels generated. GEE script syntax checked, server execution not yet tested. Local evaluator tested on synthetic fixture only; fixture and synthetic outputs intentionally excluded.
