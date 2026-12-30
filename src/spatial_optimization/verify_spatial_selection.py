import sys,json,csv
from pathlib import Path
from osgeo import gdal,ogr
import numpy as np
p=Path(sys.argv[1]);d=gdal.Open(str(p/'decline_hotspots.tif'));a=d.GetRasterBand(1).ReadAsArray()
m=json.load((p/'run_manifest.json').open());g=ogr.Open(str(p/'spatial_selection.gpkg'))
h=g.GetLayerByName('decline_hotspots');f=g.GetLayerByName('monitoring_grid')
area_error=[];valid=True
for r in h:
 geom=r.GetGeometryRef();valid &= bool(geom.IsValid());area_error.append(abs(geom.GetArea()/10000-np.count_nonzero(a==int(r['hotspot_id']))*.09))
grid_valid=all(bool(r.GetGeometryRef().IsValid()) for r in f)
rows=list(csv.DictReader((p/'capacity_scenarios.csv').open()));sel=list(csv.DictReader((p/'scenario_selected_cells.csv').open()));audit=list(csv.DictReader((p/'solver_audit.csv').open()))
unique_counts=all(len({r['cell_id'] for r in sel if r['capacity']==s['capacity'] and r['strategy']==s['strategy']})==int(s['capacity']) for s in rows)
checks=dict(hotspot_ids_match=bool(len(np.unique(a[a>0]))==h.GetFeatureCount()==m['hotspot_count']),all_hotspot_geometries_valid=valid,all_grid_geometries_valid=grid_valid,hotspot_area_raster_vector_match=bool(max(area_error)<.00001),grid_feature_count_match=f.GetFeatureCount()==m['grid_cells'],all_capacity_constraints=unique_counts,all_retention_constraints=all(float(r['area_retained_pct'])>=m['area_retention']*100 for r in rows),all_main_solver_gap_zero=all(float(r['stage1_gap'])==float(r['stage2_gap'])==0 for r in audit))
assert all(checks.values()),checks
(p/'quality_checks.json').write_text(json.dumps(checks,indent=2));print(checks)
