# LandTrendr Q3 technical evidence

Input: four original Q3 GEE TIFF exports, plus seven annual cube raw cube TIFFs and validated 2011 pilot support. Native 30 m, EPSG:32650. The mosaic preserves original output values and descriptions without resampling. Tests: 171/171. All 773,806 supported pixels have a model; center-in-polygon Z00 contains 771,985 pixels. The 1,821 boundary support pixels are retained for consistency with annual cube, not included in center-based Z00 zonal estimates.

## Quality flags
- 81 active vertices in 81 pixels exceed the physical NBR range; fitted max 1.1365, min -0.7022. Keep original values, flag for exclusion or sensitivity review; do not silently clamp.
- GEE reported RMSE = 0 for 17,772 pixels, of which 17,770 have reconstructed RMSE > 0.01. Cause not established; reported RMSE and reconstructed residual may reflect different fitting conventions. Use the independently reconstructed residual for quality screening. It is computed against all Q3 valid original annual NBR observations using linear interpolation between exported vertices, including endpoint years. Vertex quantization is 1e-4.
- QA raster: RMSE_RECONSTRUCTED_X10000 (NBR × 10000), FITTED_VERTEX_OUTSIDE_NBR_RANGE (1 flag), EE_RMSE_ZERO (1 flag). NoData -32768 outside fitted support. No thresholds are treated as validation of land use or reclamation.
- Median maximum absolute negative and positive segment changes are descriptive; a positive segment does not necessarily follow the largest decline. spectral event extraction must evaluate chronology, duration, residuals, and reference validation.
- Model availability is not classification accuracy. Historical sensor transitions, weak years 2003/2011, and confounders remain unresolved.

## Reproduce
Requires GDAL and NumPy; plots require pandas and matplotlib. Extract original exports into tiles/, annual cube cube into cube/, and supply original 2011 pilot TIFF.
```
python audit_landtrendr.py --tiles tiles --cube cube --pilot M01_Landsat_Pilot_Cube_2011.tif --zones study_zones.geojson --out results
python plot_audit.py
```
Plot script reads CSVs from its own directory. Evidence contains mosaic, QA raster, checks, zone and tile summaries and vertex histogram.
