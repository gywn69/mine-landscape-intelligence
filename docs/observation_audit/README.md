# Final data-quality evidence
Source exports: M01_Reclamation_Intelligence-20261228T121324Z-1-001.zip and drive-download-20261228T122238Z-1-001.zip. All 14 observation audit deliverables received (plus two initial acquisition files). Study data span complete years 2000–2025; partial 2026 excluded.
## Reproducibility
Extract both exports into one directory containing the input GeoJSON, CSV and TIFF files. Run with system Python GDAL/OGR and NumPy for raster audit, then Python with pandas/NumPy/Matplotlib for tables and plots:
```bash
python compute_sentinel_zonal.py /path/to/inputs sentinel_stats.csv
python verify_sentinel_dates.py /path/to/inputs
python final_audit.py /path/to/inputs .
python plot_evidence.py /path/to/inputs .
```
## Verified
7 aligned COGs, EPSG:32650, 90 m, 333×332, 12 bands/year, UInt16, nodata 65535. 84 monthly bands checked against acquisition-date counts; no exceedances. 521 scenes and 520 unique dates. 1,248 Landsat monthly zone records, 1,040 Landsat annual/seasonal records, 616 computed Sentinel-2 records, 312 precipitation records. No duplicate keys or missing cells in audited tables. Landsat seasonal mean observations reconcile with monthly sums to 1.25e-14, date counts exactly. Center-pixel sampling on the three independent zones partitions Z00. Comparing 5× fractional supersampling gives maximum absolute coverage≥3 difference 0.052 percentage point. Raster export includes edge pixels outside AOI-center mask; those pixels excluded from zonal stats. Area attributes refer to GEE geometry, not UTM pixel counts.
## Methodological gate
PASS for data quality audit (not final reclamation accuracy). Annual baseline, historical 2000–2013 with explicit per-pixel quality flags (no manufactured observations); modern 2014–2025 for high-confidence comparison; S2 2019–2025 for detail. February–May maximin candidate in overlap (mean/min coverage≥3 81.29/45.10%); April–July S2-only best maximin (92.76/77.70%). Every 4-month window has historical worst zone-year coverage≥3 of zero. Do not equate satellite spectral recovery with field-verified reclamation success. Historical 2003 and 2011 require especially cautious temporal interpretation. Annual coverage threshold choices are screening decisions, not industry standards. Full spectral index-specific cloud/validity masks and sensor harmonization still require testing in sensor and annual-cube assessment.
