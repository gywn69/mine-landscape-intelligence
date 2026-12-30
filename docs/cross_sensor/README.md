# Full-scale automated cross-sensor corroboration
Actual supplied GEE output, automated evaluation, 480 locked samples and 2019–2025 overlap. No manual labels or model predictions consumed.

## Export audit
All 3 expected files, 30,240 grid rows, 3,360 target-year combinations, 9 rows per target-year; no duplicates; exact locked centers and 10 m offsets. NDVI QA pair count 3296/3360, NBR 3301/3360. NBR native 20 m; repeated 10 m samples are not independent new information. Eligibility >=7/9 core sampling cells with >=3 scene observations, Landsat >=3; scene observations not distinct dates.

## Results
Weighted descriptive pooled Pearson r: NDVI 0.938195; NBR 0.944468. Bias S2 minus Landsat: -0.064160, -0.083050. MAE: 0.081121, 0.092253; RMSE: 0.121244, 0.117060. Repeated observations are not independent. Weight-adjusted results conditional on eligible data, no formal unbiased missing-data adjustment or inference.
At ±0.10 thresholds, weighted directional agreement NDVI 88.8841%, NBR 92.1684%; unweighted 407/467 and 416/470. Both-stable pairs dominate: 299 NDVI, 292 NBR. Excluding both-stable pairs, unweighted agreement NDVI 108/168=64.29%, NBR 124/178=69.66%; weighted 67.95%, 77.63%. When both sensors classify a change, directional agreement 108/110 and 124/127 (conditional subset only, not overall accuracy).
Automated screen at descriptive threshold 0.10: all four directions agree in 273 STABLE, 46 INCREASE, 44 DECREASE. 84 cross-sensor disagreements, 20 cross-index disagreements (within-index sensors agree but indices disagree), and 13 insufficient paired coverage. No threshold was calibrated to ground truth; 0.10 is one prespecified sensitivity scenario. Use this screen for recent evidence prioritization, not mine attribution or verified recovery.

## Reproduce
python kit/evaluate_cross_sensor.py sentinel2_exports.zip kit/landsat_annual_2019_2025.csv kit/locked_samples.csv kit/design_weights.csv results
python kit/summarize_results.py results kit/locked_samples.csv
Requires Python pandas, numpy, matplotlib. The GEE script and Landsat extraction script are retained under kit. Source hashes in results/run_manifest.json. No fabricated rows. All 480 sample IDs retained in screening.

## Limits and next step
The 2019–2025 agreement is a recent cross-sensor consistency assessment, not classification accuracy or validation of historical 2000–2025 events. Index biases remain and no correction is claimed. A stable class is absence of net index change above threshold between time windows, not evidence of absence of any intervening disturbance. Increase/decrease is index change, not proof of mine reclamation or degradation. Next: integrate sample-level screening and full-area model uncertainty into an operational evidence-priority framework; do not extrapolate sample labels directly to an unsampled map.
