# Scientific claim register — portfolio release candidate
Use the exact denominator, time window, qualifying rule and evidence class on slides. Do not silently replace "spectral" with "mining", "reclaimed" or "safe".

| ID | Supported claim | Evidence | Guardrail |
|---|---|---|---|
| C01 | 26 complete years, 2000–2025. | observation_audit README; annual_cube band manifest | Partial 2026 excluded. Weak 2003/2011; no imputation. |
| C02 | Annual cube: 286 bands (26×11), 30 m UTM 50N. | annual_cube normalized_audit | Original outside-mask zero fill repaired only outside support; do not globally replace valid zero. |
| C03 | Identity baseline retained after cross-validation of four sensor-transform candidates. | sensor_assessment/cv_metrics.csv | Matched dates approximately 8 days apart; not spectral equivalence or pure calibration. |
| C04 | 771,985 supported pixel centers, 69,478.65 nominal ha (Z00). | uncertainty/agreement_by_zone.csv; monitoring_triage/action_by_zone.csv | Analytical landscape, not company concession or surveyed mine area. Full support includes 1,821 outside-Z00 edge pixels. |
| C05 | Q1/Q3/Q5 exact MMU class agreement: 573,425 / 771,985 = 74.28%. | uncertainty/agreement_by_zone.csv | Agreement includes review/no-event categories, not model accuracy. |
| C06 | Unanimous MMU persistent rebound candidates 7,455.96 ha under uncertainty assessment historical models. | uncertainty/agreement_by_zone.csv | Not verified recovery. monitoring triage action 4 is a narrower operational rule (6,850.80 ha), not an inconsistency. |
| C07 | Pooled weighted Pearson r 0.9382 NDVI, 0.9445 NBR (2019–25). | cross_sensor/results/annual_agreement_metrics.csv | Conditional eligible paired data 3296/3360 and 3301/3360, repeated observations, no independence or classification accuracy. |
| C08 | At threshold 0.10, weighted direction agreement 88.88% NDVI, 92.17% NBR. Excluding both-stable pairs 67.95%, 77.63%. | cross_sensor/results/change_threshold_sensitivity.csv and active_change_agreement_0.10.csv | Use both headline and active-change comparison. Not field accuracy or statistically representative area. |
| C09 | 480 sample screens: 273 stable, 46 increase, 44 decrease, 84 cross-sensor disagreements, 20 cross-index disagreements, 13 insufficient coverage. | cross_sensor/results/screen_summary.json | Automated evidence flags, not independent labels; don't extrapolate. |
| C10 | 8,401.23 ha (12.09% of Z00) recent dual-index decline. | monitoring_triage/action_by_zone.csv | Median 2019–21 vs 2023–25, threshold −0.10 for both; not mine-attributed damage. |
| C11 | 24,291.27 ha evidence-gap/disagreement action (34.96%). | monitoring_triage/action_by_zone.csv | Operational review bucket, not missing coverage alone. |
| C12 | 2,017 nominal planning cells 600 m; 179 retained decline hotspots ≥25 pixels (7,630.11 ha). | spatial_optimization/run_manifest.json | Analytical units, patch rule chosen for screening, not real operational blocks. |
| C13 | At 50 cells, area-only vs diversified: 3 vs 25 hotspot representations, 1,796.94 vs 1,628.37 ha; 90.62% retained. | spatial_optimization/capacity_scenarios.csv | ≥9 overlap pixels in at least one selected cell, not complete hotspot coverage. Compare same capacity and threshold. |
| C14 | Historical access proxy central: 5,670.45 ha of decline (67.50%); 160 of 179 hotspot IDs qualify for representation somewhere. | access_optimization/access_sensitivity.csv | DSM slope ≤15°, mapped-road distance ≤1 km, historical water excluded. Not safe access or routing. |
| C15 | With 50 cells, spatial optimization diversified evaluated under central proxy = 960.48 ha, 19 qualified hotspot IDs; access-aware diversified = 1,431.18 ha, 26. | access_optimization/capacity_comparison.csv | Same proxy and capacity (+49.01% area, +36.84% IDs). Not reduction in cost/time or verified accessibility. |
| C16 | All nine access-aware optimization scenario/capacity MILPs solved with reported zero gap in both stages. | access_optimization/solver_audit.csv | Optimal for defined proxy model, not real-world objective. |
| C17 | 32 local replay comparisons passed, including exact values and grid/schema of 51 raster bands. | reproducibility/replay_comparison.csv | Local computation from fixed archived GEE inputs; excludes source-platform reacquisition and independent field truth. |
| C18 | 23 integration evidence checks pass on archived and regenerated evidence. | tests/verify_metrics.py; reproducibility/metric_audit.json | Regression/consistency tests, not model predictive accuracy. |

## Explicitly unsupported
- Ground-verified reclamation success, final closure status, mine operator-specific impacts or IUP boundary compliance.
- Classification overall accuracy / kappa / F1 against independent labels. Independent reference protocol exists, but no completed independent human/field label set was used for these results.
- Site access permission, safe slope, route, travel time, inspection cost savings, precise operational risk probability.
- Confidence intervals based on model agreement or weighted repeated sample rows; no justified independent sampling inference supplied.
- Attribution of recent decline to mining rather than other land-cover dynamics (plantation, clearing, fire, hydrology, seasonality).

## Citation conventions
All numerical claims above point to the bundled result tables; source provider URLs and usage conditions are in DATA.md. For public deck, call this an independent remote-sensing case study, not commissioned company work.
