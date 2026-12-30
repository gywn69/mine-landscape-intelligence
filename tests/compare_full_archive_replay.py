from pathlib import Path
import json,csv,hashlib,math,argparse
import numpy as np
from osgeo import gdal
ap=argparse.ArgumentParser();ap.add_argument('--archive',required=True,type=Path);ap.add_argument('--replay',required=True,type=Path);ap.add_argument('--out',required=True,type=Path);args=ap.parse_args();a=args.archive;r=args.replay;out=args.out
out.mkdir(exist_ok=True,parents=True);checks=[]
# Source archives retain their original path and filename identities.
LEGACY_DIR = {'uncertainty':'p31','cross_sensor':'p33','monitoring_triage':'p4','spatial_optimization':'p42','access_optimization':'p43'}
LEGACY_RASTER = {'uncertainty_q1_q3_q5.tif':'M01_Phase31_Q1_Q3_Q5_Uncertainty.tif','monitoring_actions.tif':'M01_Phase4_Operational_Actions.tif','decline_hotspots.tif':'M01_Phase42_Hotspots.tif','access_proxy.tif':'M01_Phase43_Accessibility_Proxy.tif'}
def archived_path(module, filename):
    subdir = 'results' if module == 'cross_sensor' else ''
    candidates = [a / module / subdir / filename, a / module / subdir / LEGACY_RASTER.get(filename,filename),
                  a / LEGACY_DIR[module] / subdir / filename, a / LEGACY_DIR[module] / subdir / LEGACY_RASTER.get(filename,filename)]
    return next((p for p in candidates if p.is_file()), candidates[0])
def record(ph,artifact,method,ok,detail):
 checks.append(dict(phase=ph,artifact=artifact,method=method,status='PASS' if ok else 'FAIL',details=detail))
for ph,fn in [('uncertainty','uncertainty_q1_q3_q5.tif'),('monitoring_triage','monitoring_actions.tif'),('spatial_optimization','decline_hotspots.tif'),('access_optimization','access_proxy.tif')]:
 x=gdal.Open(str(archived_path(ph,fn)));y=gdal.Open(str(r/ph/fn));ok=(x.RasterCount==y.RasterCount and x.GetGeoTransform()==y.GetGeoTransform() and x.GetProjection()==y.GetProjection())
 neq=0
 for i in range(1,x.RasterCount+1):
  xb=x.GetRasterBand(i);yb=y.GetRasterBand(i)
  ok &= (xb.GetDescription()==yb.GetDescription() and xb.GetNoDataValue()==yb.GetNoDataValue())
  neq+=int(np.count_nonzero(xb.ReadAsArray()!=yb.ReadAsArray()))
 record(ph,fn,'pixel exact + grid and band schema',ok and neq==0,f'{x.RasterCount} bands; {neq} differing pixel-band values')
tablefiles={
'uncertainty':['checks.csv','agreement_by_zone.csv','class_area.csv','class_transition.csv','scenario_summary.csv','pairwise_agreement.csv','tile_audit.csv'],
'cross_sensor':['annual_agreement_metrics.csv','change_threshold_sensitivity.csv','active_change_agreement_0.10.csv','automated_recent_change_screen.csv','annual_pairs.csv','sample_change_pairs.csv'],
'monitoring_triage':['action_by_zone.csv','planning_grid_queue.csv','threshold_sensitivity.csv','sample_action_crosstab.csv'],
'spatial_optimization':['capacity_scenarios.csv','threshold_rank_stability.csv','solver_audit.csv','hotspot_inventory.csv','grid_selection_matrix.csv','retention_sensitivity.csv'],
'access_optimization':['access_sensitivity.csv','capacity_comparison.csv','solver_audit.csv','grid_access_matrix.csv','selected_cells.csv']}
def csv_compare(x,y):
 if x.read_bytes()==y.read_bytes():return True,'byte exact'
 with x.open() as xf,y.open() as yf:
  u=list(csv.reader(xf));v=list(csv.reader(yf))
 if len(u)!=len(v) or u[0]!=v[0]:return False,'different table shape or columns'
 n=0
 for i,j in zip(u[1:],v[1:]):
  if len(i)!=len(j):return False,'row width differs'
  for p,q in zip(i,j):
   if p==q:continue
   try:
    p1,q1=float(p),float(q)
    if not (math.isclose(p1,q1,rel_tol=1e-8,abs_tol=1e-9) or math.isnan(p1) and math.isnan(q1)):return False,f'number mismatch {p} vs {q}'
    n+=1
   except ValueError:return False,f'text mismatch {p} vs {q}'
 return True,f'row/column matched; {n} float formatting differences within tolerance'
for ph,files in tablefiles.items():
 for f in files:
  x=archived_path(ph,f);y=r/ph/f
  ok,d=csv_compare(x,y);record(ph,f,'row-wise CSV; exact strings, numeric tolerance 1e-9 abs / 1e-8 rel',ok,d)
with (out/'replay_comparison.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,list(checks[0]));w.writeheader();w.writerows(checks)
(out/'replay_summary.json').write_text(json.dumps({'check_count':len(checks),'passed':sum(x['status']=='PASS' for x in checks),'failed':sum(x['status']=='FAIL' for x in checks),'scope':'Local replay using archived GEE exports; no new GEE run. Full one-command core replay with newly calculated uncertainty outputs. Figures and reference field truth not in this comparison.'},indent=2))
print((out/'replay_summary.json').read_text());print([x for x in checks if x['status']!='PASS'])
