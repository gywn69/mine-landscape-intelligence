# Blind reference interpretation — Sangatta 2000–2025
Do not read analyst master, predicted class, uncertainty, or model trajectories while labeling. Open the KML or point CSV in a compatible viewer and inspect exactly the selected 30 m cell; use surrounding 100–300 m context for interpretation, not for changing the sampled point. The supplied GeoJSON footprint is the precise cell. All 480 sample IDs are locked; start with the 30 pilot IDs, then complete the remainder. Pilot is for protocol calibration only, not accuracy estimation.

## Evidence priority
1. Dated historic high-resolution aerial/satellite imagery (e.g., historical imagery in Google Earth Pro where available); record provider and acquisition date, not display/copyright year.
2. Independently acquired historical evidence or documented mine/reclamation records with spatial/time match.
3. Sentinel-2 2017–2025 RGB/false color as independent-sensor supporting evidence; the optional GEE viewer uses annual medians (not a dated individual image). Record composite year/range and sensor. Sentinel-2 SR is not available for the entire 2000–2025 interval.
4. Landsat may be used for context only: the same Landsat data informed the evaluated model and cannot alone establish independent reference. Do not use model NDVI/NBR curves, predictions or threshold labels as reference.
If timing or evidence is ambiguous, clouds, mixed pixels or historical gaps prevent classification, enter UNKNOWN rather than guessing. Leave no ID out. No guarantee historical imagery exists for every point.

## Response categories
- NO_CLEAR_LOSS: sufficient time evidence and no obvious major vegetation/land-cover loss.
- LOSS_NO_REBOUND: major loss followed by no appreciable vegetative return through endpoint.
- REBOUND: major prior loss, subsequent observable vegetative return, no later major loss through 2025, persistence not established.
- PERSISTENT_REBOUND: as above, vegetative return observed in each of 2023, 2024, 2025 (or independently dated records supporting all three).
- LATER_LOSS: primary major loss followed by another major loss after rebound/partial stabilization; no unambiguous qualifying rebound of primary event through 2025.
- UNKNOWN: insufficient or conflicting evidence.
Interpret primary event as greatest visibly evident loss in 2000–2025, not the algorithm's threshold; a major loss in the cell should be clear enough to distinguish from seasonal change. If this distinction is ambiguous, UNKNOWN. Record year intervals rather than exact day/year when uncertain. The independent target is visually interpretable disturbance–vegetation trajectory, not exact spectral threshold verification.
ref_rebound: YES for REBOUND or PERSISTENT_REBOUND; NO for adequately evidenced NO_CLEAR_LOSS, LOSS_NO_REBOUND or LATER_LOSS; UNKNOWN when not resolvable.
ref_persistent: YES only when rebound and persistence evidenced; NO when sufficient evidence excludes persistent rebound; UNKNOWN when three-year evidence is insufficient. REBOUND may imply UNKNOWN persistence, not automatic NO. A persistent YES requires rebound YES.
mine_attribution: DOCUMENTED_MINE_RELATED (spatially and temporally matched records), VISUAL_MINE_COMPATIBLE (context suggests but unverified), OTHER_CAUSE, or UNKNOWN. This is separate from vegetative trajectory. No verified reclamation claim on imagery alone.
reference_quality: HIGH (clear, independent, well-dated and adequately spanning interval); MEDIUM (sufficient despite limited ambiguity); LOW/UNKNOWN (cannot resolve target). Record early, middle and late sources/dates, reviewer_id, dates/intervals and notes; dates may be ISO day or explicit year/interval. Do not assign YES/NO from LOW-quality evidence. Adjudicator checks source sufficiency, especially 2000–2016.
Two reviewers interpret independently; reconcile disagreements blind, preferably with third reviewer. Record adjudicated labels in adjudicated_labels.csv. Keep original two sheets. Do not substitute points, delete rows, or fill from model classes.
