"""Extract existing Landsat annual cube, no model labels used. Requires GDAL Python."""
import argparse,csv,zipfile,tempfile,os
from pathlib import Path
from osgeo import gdal
import numpy as np
p=argparse.ArgumentParser();p.add_argument('cube_zip',type=Path);p.add_argument('points',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
gdal.UseExceptions()
pts=list(csv.DictReader(a.points.open()));assert len(pts)==480
rows=np.array([round((84405-float(t['northing']))/30) for t in pts]);cols=np.array([round((float(t['easting'])-538995)/30) for t in pts])
assert all(538995+30*x==float(t['easting']) and 84405-30*y==float(t['northing']) for x,y,t in zip(cols,rows,pts))
data={}
with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(a.cube_zip) as z:
 for name in z.namelist():
  if not any(x in name for x in ['2016_2019','2020_2023','2024_2025']):continue
  fp=z.extract(name,tmp);ds=gdal.Open(fp)
  assert ds.GetGeoTransform()==(538980.,30.,0.,84420.,0.,-30.)
  for i in range(1,ds.RasterCount+1):
   b=ds.GetRasterBand(i);desc=b.GetDescription()
   y=int(desc[1:5]);metric=desc[6:]
   if y not in range(2019,2026) or metric not in ['NDVI','NBR','NOBS_NDVI','NOBS_NBR']:continue
   arr=b.ReadAsArray()[rows,cols];data[(y,metric)]=arr
  ds=None;os.unlink(fp)
assert len(data)==28
with a.out.open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['sample_id','year','landsat_ndvi','landsat_nbr','landsat_ndvi_nobs','landsat_nbr_nobs'])
 for i,t in enumerate(pts):
  for y in range(2019,2026):
   vals=[data[y,m][i] for m in ['NDVI','NBR','NOBS_NDVI','NOBS_NBR']]
   w.writerow([t['sample_id'],y]+[('' if v==-32768 else float(v)/10000 if j<2 else int(v)) for j,v in enumerate(vals)])
print('Landsat 480 x 7 years extracted')
