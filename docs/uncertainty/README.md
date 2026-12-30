# Observation-threshold sensitivity

Three LandTrendr fits Q1/Q3/Q5 on identical 30 m grid, 2000–2025, same parameters except minimum observations per annual image. Q3 reproduced exactly for published event loss/pair counts and MMU rebound/persistent counts. 398/398 checks pass; all 773,806 supported pixels have three models. Z00 center-based denominator 771,985; SUPPORT includes 1,821 edge pixels from original 1.3 support.

## Comparison design
- Extract primary largest contiguous decreasing event (minimum NBR decline 0.15), rebound after trough up to next qualifying loss or model endpoint (gain ≥0.10), same spectral event extraction logic. Fixed multi-index screening consensus thresholds NDVI 0.10, NDMI 0.08, BSI 0.08, EVI 0.08; ≥3 votes spanning vegetation and moisture/bare families. For each fit, event windows move with its own vertices, but corroborating index data always Q3. Class rules and same-class 8-neighbor MMU ≥9 pixels (0.81 ha) preserved. No field truth.
- Own-fit RMSE reconstructed against respective annual data. Class screen anchored to Q3 observations within each fit's temporal span (RMSE ≤0.15, ≥20 evaluable Q3 years and physical fitted values); this reproduces baseline while avoiding an automatic penalty for simply having lower Q5 training count. Common RMSE separately computed over exact intersection of Q3 observations where all three fits have interpolated values (no extrapolation). This is fit consistency, not independent accuracy.
- Class agreement is exact equality after the MMU operation, including review classes. Rebound agreement counts models assigning either class 5 or 6. Persistent agreement counts class 6 only. All-3 intersection and any-model union are scenario envelopes, not confidence intervals or probability. Timing and magnitude spread is max minus min conditional on all three having relevant primary event or paired rebound. Largest event may differ chronologically, so spread captures event selection as well as timing variation.
- All event area = nominal 0.09 ha per projected pixel; no claims of verified disturbance, reclamation or compliance. Cross-sensor bias, spatial dependence, reference class uncertainty, threshold choice, and independent validation remain.

## Output and reproducibility
25-band Float32 GeoTIFF, EPSG:32650, 995 x 996, 30 m, NoData -32768. Class codes 0–9 from multi-index trajectory screening. CLASS_RAW/MMU are per model; model-count fields 0–3, binary all-three agreement fields 0/1. Timing/magnitude spread is NoData when event does not exist in all three; no missing event represented as zero spread. RMSE common in NBR units. Class agreement may occur on no-loss and uncertainty/review classes.
```
python assess_uncertainty.py --q3 q3_tiles --alternatives q1_q5_tiles --cube annual_cube --pilot M01_Landsat_Pilot_Cube_2011.tif --zones study_zones.geojson --out results
python plot_uncertainty.py
```
Requires Python, NumPy, GDAL, SciPy; matplotlib/pandas for figure. Input Q3 original four LandTrendr audit exports and eight uncertainty assessment Q1/Q5 exports, annual cube original seven TIFFs and pilot support. Original input files not duplicated in evidence package. Results CSVs, reproducible script, figures, uncertainty raster. 
