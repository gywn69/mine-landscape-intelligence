# Independent reference assessment (design complete, labels pending)

Sampling design: stratified random sampling without replacement across 30 nonempty strata (3 mutually exclusive zones × 10 Q3 MMU classes). Frame = 771,985 center-in-polygon Z00 pixels, 69,478.65 projected ha, excludes 1,821 support edge pixels outside zone polygon. 480 unique sample cells = purposive budget choice, not a formal precision guarantee. Minimum 12 per stratum, remaining allocated iteratively using sqrt(N_h)/(n_h+1); n_h 12–29. RNG fixed seed 20261229; simple random selection inside each stratum. Every pixel has known inclusion n_h/N_h, weight N_h/n_h. IDs shuffled. No additional distance filter or purposive replacements; spatial clustering is not silently removed. Pilot subset = one randomly sampled cell per stratum (30) for protocol calibration, not separate accuracy inference. Main analysis requires all locked samples. No labels fabricated.

## Folder roles
01_ANNOTATOR_BLIND: only this folder is shared with reviewers; KML, CSV, GeoJSON points and actual pixel footprints, pilot CSV, protocol and 3 blank response tables. Do not give analyst-only prediction data to reviewers.
02_ANALYST_ONLY: sample master with map strata, Q3 map class, inclusion weights and model agreement; frame strata table and original zone geometry.
03_SCRIPTS: deterministic sampling, independent reviewer comparison, area-weighted estimator, optional Sentinel-2 GEE reference viewer.

## Estimation
Two binary targets: mapped rebound (Q3 MMU class 5/6) and persistent rebound (class 6); review classes 8/9 abstain; all other classes are map nonpositive decisions, not a declaration that all are true negatives. Estimate area-weighted map decision × reference YES/NO/UNKNOWN matrix using W_h = N_h/N and within-stratum sample proportions. Area adjusted positive estimate = area × weighted positive reference proportion. Design-based variance: sum W_h² (1−n_h/N_h) s_h²/n_h; approximate normal 95% CI clipped to logical bounds. UA, PA and OA ratios use delta-method linearization; report OA on classified subset and correct fraction of entire domain, where abstentions are not scored correct. Producer accuracy includes abstentions as missed; label uncertainty not silently omitted. Small sample or zero-cell variance can make normal CI unstable; report caveat. Reference UNKNOWN/blank labels block final adjusted estimate and accuracy for that target/domain; lower/upper point-estimate envelopes (all unknown NO vs YES) are reported separately, not confidence intervals. No reference data collected yet, so no actual accuracy or adjusted area reported.

The reference targets are visible vegetation trajectories, not legally recognized disturbance/reclamation. Mine attribution requires separate corroborating records. The chosen sample size and visual response definition are provisional; decide protocol after pilot without viewing predictions, then apply consistently across all samples.

## Run after interpretation
```
python src/reference_assessment/compare_reviewers.py --a 01_ANNOTATOR_BLIND/reviewer_A.csv --b 01_ANNOTATOR_BLIND/reviewer_B.csv --out reviewer_disagreements.csv
python src/reference_assessment/estimate_accuracy.py --master 02_ANALYST_ONLY/sample_master_DO_NOT_SHOW_ANNOTATORS.csv --labels 01_ANNOTATOR_BLIND/adjudicated_labels.csv --out results
```
No Python dependencies for estimator. Sampling script needs GDAL and NumPy; original uncertainty assessment uncertainty TIFF and original zones. 
```
python src/reference_assessment/create_sample.py --raster uncertainty_q1_q3_q5.tif --zones data/study_zones.geojson --out recreated_kit
```

Method reference: Olofsson et al. (2014), Good practices for estimating area and assessing accuracy of land change, Remote Sensing of Environment 148, 42–57. https://www.sciencedirect.com/science/article/abs/pii/S0034425714000704
Sentinel-2 SR harmonized catalog (from 2017): https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED
