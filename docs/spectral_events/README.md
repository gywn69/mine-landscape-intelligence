# Disturbance and recovery spectral candidates (Q3 baseline)

This phase extracts chronology from the LandTrendr audit LandTrendr vertices. No new remote-sensing exports are required. Results are spectral candidates, not confirmed mine disturbance, reclaimed area, or legal compliance. The reference candidate is not a verified control.

## Definitions and decisions
- Adjacent strictly negative fitted NBR segments form a loss run. Zero or positive slopes end the run. Loss magnitude is pre-run NBR minus trough NBR; qualifying runs meet the threshold. The largest qualifying run is primary, with earliest tie-break. All qualifying runs (maximum three for seven vertices) are preserved.
- Rebound is sought only after primary trough up to (and including) the start of the next qualifying loss, otherwise the last observed fitted vertex. The peak is the earliest maximal fitted NBR in that window. A pair requires a post-trough interval and net peak gain at least the scenario gain threshold. Recovery start is the first positive segment start in the window, not a confirmed reclamation date.
- Peak ratio = gain / primary loss. Endpoint ratio = net window-end gain / primary loss. Ratio >1 is permitted and does not establish full ecological recovery. Recovery rate = peak gain / trough-to-peak elapsed years. Event timing is vertex timing, not known actual start/end. Primary start at record boundary and trough at final vertex are censored cautions.
- Threshold scenarios (loss/gain in NBR): permissive 0.10/0.05, baseline 0.15/0.10, conservative 0.20/0.15. These are provisional, not calibrated. Paired masks need not be nested: changing loss threshold changes the next-loss stopping rule. Threshold overlap alone does not quantify uncertainty from Q1/Q5 model fitting.
- SCREEN_OK = fitted vertex range physical, reconstructed RMSE <=0.15, and >=20 Q3 valid years. This is a provisional technical screen, not probability or guaranteed correctness. No spatial MMU filter used; pixel area = 0.09 ha in UTM. All summaries preserve unfiltered and screened candidates.
- Z00/Z01/Z02/Z03 use center-in-polygon zones, SUPPORT retains 1,821 extra edge pixels matching original annual cube support. Do not mix denominators.
- High candidate rates in Z03 demonstrate lack of proven specificity; multi-index screening should incorporate other indices/land cover, MMU and reference validation. No reclamation hectares claimed.

## Raster schema
32 Float32 bands, 995 x 996, 30 m EPSG:32650, NoData -32768. Event-specific metrics are NoData when undefined. EVENT_STATUS: 0 no qualifying loss, 1 loss with follow-up but gain below threshold, 2 paired rebound, 3 no post-trough interval. QUALIFYING_LOSS_COUNT = 0–3. QA_FLAGS is additive bitfield:
1 physical fitted NBR out of range; 2 reconstructed RMSE >0.15; 4 fewer than 20 Q3 years; 8 GEE RMSE zero; 16 primary loss interval intersects 2013; 32 primary loss begins at first vertex; 64 trough is last vertex; 128 last fitted year before 2025 (loss candidates only); 256 primary loss interval intersects 2003 or 2011. Multiple flags may coexist. SCREEN_OK only uses bits 1/2/4. Other flags retained for review.
Recovery peak gain & ratios are available wherever follow-up exists, including subthreshold rebound. Paired recovery dates/duration/rate are available only in status 2. Event years and counts stored as integer-valued floats; magnitudes and RMSE in true NBR units. Other band names are self-explanatory, see band_manifest.csv.

## Reproduce
Requires Python, GDAL, NumPy; plots additionally pandas/matplotlib.
```
python extract_events.py --tiles tiles --cube cube --pilot M01_Landsat_Pilot_Cube_2011.tif --zones study_zones.geojson --out results
python plot_events.py
```
Inputs: original Q3 four TIFFs; raw annual cube seven TIFFs (pilot support masks exterior zeros); 2011 pilot TIFF; included audit zones. Plot script reads tables from same location.
26 audit gates passed (including a gate encompassing six synthetic test cases). Raster reopened and independently verified. No field validation undertaken.
