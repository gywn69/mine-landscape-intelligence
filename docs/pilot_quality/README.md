# Pilot spectral cube audit
## Inputs
Four original pilot GeoTIFFs (2002, 2011, 2013, 2025), pilot metadata CSV, study zones GeoJSON, and combined seasonal Landsat table (landsat_seasonal_2000_2025.csv in the input directory).
## Reproduction
Requires GDAL Python bindings and NumPy for audit, pandas/Matplotlib for visualizations.
```bash
python audit_pilot.py /path/to/input /path/to/evidence
python plot_pilot.py /path/to/input /path/to/evidence
```
The audit generates a temporary preview_arrays.npz consumed by the plotting script; it is not included in this evidence archive. The maps are visualization downsampling at 2x; all reported statistics use the native 30 m pixel grid.
## Verified
All four 22-band Int16 COG rasters aligned on EPSG:32650, 995 x 996 cells, 30 m. Scale factor 0.0001 for science bands; count/quality bands are unscaled. Nodata -32768. 148 numerical/schema checks with zero violations; sensor contributions sum exactly to unique-date common observations, index counts do not exceed common counts, science availability matches corresponding counts, all mapped values are within configured plausibility ranges, and NBR quality flags match counts. 1,821 additional export edge pixels outside the Z00 pixel-center mask are excluded consistently.
## Findings
2002 has L7 only, not L5/L7 joint calibration support. 2011 Z01 shows 10.886% no NBR observation, 66.437% 1–2, 22.219% 3–4 and 0.458% >=5; visible gaps and striping are consistent with sparse data / possible Landsat 7 SLC-off effects. 2013 is an L7/L8 transition; 2025 is L8/L9. observation audit Z01 >=5 NIR count was 91.884% in 2025, versus 91.572% common spectral and 88.760% valid NBR in the pilot; the differences also reflect grid and mask choices, not a direct decomposition of causality.
NBR medians in Z01: 0.659 (2002), 0.467 (2011), 0.347 (2013), 0.526 (2025), descriptive only. Spatial sampling availability, sensor response, and trajectories differ. Correlation is descriptive, not independent validation or accuracy evidence. No claim of confirmed reclamation or spectral harmonization.
## Gate
PASS for pilot quality assessment spectral cube integrity; transition to sensor assessment matched-date cross-sensor bias assessment. Preserve masks and investigate correction separately; compare L5–L7, L7–L8 and L8–L9 where adequate matched observations exist. Do not interpolate low-observation years without explicit sensitivity analysis.
