# Historical spectral cube QA
Raw input: 7 GeoTIFFs in drive-download-20261229T020328Z-1-001.zip.
2000–2025, 11 bands per year, 286 bands, 30 m EPSG:32650, 995 x 996.
Science values encoded as Int16 ×10000; count bands unscaled; NoData = -32768.
Raw audit: 174 of 816 checks fail due to zero-fill outside the pilot support. All 4 pilot common-count support masks agree (773,806 supported pixels). Outside it, 217,214 pixels are filled with 0 in each raw band. Do not globally replace zero: zero is valid for both counts and science indices.
Repair: change only those exterior pixels to -32768, preserving every interior value and band description. See repair_verification.csv for all 286 bands. Corrected audit: 816/816 checks pass, including 44 exact pilot band comparisons. The 1,821 support pixels outside the center-in-polygon Z00 footprint are retained to match the pilot raster; zonal statistics use center-in-polygon rasterization. This is not independent accuracy validation.

## Reproduce
Dependencies: Python 3, GDAL Python bindings, NumPy; pandas and matplotlib for plot.
Unzip original cubes to raw_cube; put four original pilot TIFFs in pilot.
Run from this directory:
```
python normalize_cube.py --cube raw_cube --mask pilot_support.tif --out normalized_cube
python audit_cube.py --cube normalized_cube --pilot pilot --zones study_zones.geojson --season seasonal_windows_landsat_2000_2013.csv seasonal_windows_landsat_2014_2025.csv --out recheck
python plot_audit.py
```
Do not overwrite raw exports. The corrected rasters are not included in this evidence zip; regenerate them with the mask and repair script.
## Temporal gate
Use annual NBR support of at least three observations as proposed baseline, one and five as sensitivity scenarios. Counts reflect valid unique-date observations. Six years is only a preliminary temporal count threshold, not proof of LandTrendr suitability. Weak 2003/2011 may alter segmentation. 2013 sensor transition remains a confounder; identity harmonization was selected in prior phase, which does not establish equivalence. Z01 NBR decline/rebound is an aggregate spectral signal, not an independently validated disturbance or reclamation area. No confirmed reclamation hectares claimed.
