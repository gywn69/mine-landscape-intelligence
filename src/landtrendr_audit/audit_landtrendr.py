#!/usr/bin/env python3
"""Audit M01 Phase 2.1 Q3 exports against Phase 1.3 annual NBR/count cube and pilot.
Usage: python audit_landtrendr.py --tiles DIR --cube DIR --pilot FILE --zones GEOJSON --out DIR
Requires GDAL and NumPy."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from osgeo import gdal,ogr,osr
gdal.UseExceptions()
p=argparse.ArgumentParser()
for k in ['tiles','cube','pilot','zones','out']: p.add_argument('--'+k,required=True)
a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
ND=-32768; h,w=996,995; gt=(538980.,30.,0.,84420.,0.,-30.)
names=['AOI_SUPPORT','VALID_YEARS_GE1','VALID_YEARS_GE3','VALID_YEARS_GE5','FIT_OK','N_VERT','RMSE_X10000']+[f'VYEAR_{j}' for j in range(1,8)]+[f'VNBR_{j}' for j in range(1,8)]
tiles={'NW':(0,0,498,498),'NE':(498,0,995,498),'SW':(0,498,498,996),'SE':(498,498,995,996)}
checks=[];tile_metrics=[]
def check(name,errors):
 checks.append(dict(check=name,error_count=int(errors),status='PASS' if errors==0 else 'FAIL'))
def count(x): return np.count_nonzero(x)
def save(name,rows):
 with open(out/name,'w',newline='') as f:
  wri=csv.DictWriter(f,fieldnames=list(rows[0]));wri.writeheader();wri.writerows(rows)
cube=np.full((21,h,w),ND,np.int32); occupancy=np.zeros((h,w),np.uint8)
for tile,(x0,y0,x1,y1) in tiles.items():
 f=Path(a.tiles)/f'M01_Phase21_LT_NBR_Q3_{tile}.tif';d=gdal.Open(str(f));pgt=(gt[0]+x0*30,30.,0.,gt[3]-y0*30,0.,-30.)
 check(tile+' dimensions',int((d.RasterXSize,d.RasterYSize,d.RasterCount)!=(x1-x0,y1-y0,21)))
 check(tile+' projection/grid',int(d.GetGeoTransform()!=pgt or d.GetSpatialRef().GetAuthorityCode(None)!='32650'))
 for i,n in enumerate(names,1):
  b=d.GetRasterBand(i);check(f'{tile} band {i} {n} schema',int(b.GetDescription()!=n or b.GetNoDataValue()!=ND or b.DataType!=gdal.GDT_Int32))
 arr=d.ReadAsArray();cube[:,y0:y1,x0:x1]=arr;occupancy[y0:y1,x0:x1]+=1
 m=arr[0]==1;ok=arr[4]==1;tile_metrics.append(dict(tile=tile,pixels=int(m.sum()),fit_pixels=int(ok.sum()),fit_pct=float(100*ok.sum()/m.sum()),median_rmse=float(np.median(arr[6][ok])/10000),median_vertices=float(np.median(arr[5][ok]))))
check('tile occupancy exactly once',count(occupancy!=1))
pd=gdal.Open(a.pilot);pb=next(pd.GetRasterBand(i) for i in range(1,pd.RasterCount+1) if pd.GetRasterBand(i).GetDescription()=='NOBS_COMMON')
support=pb.ReadAsArray()!=ND;check('pilot reference grid',int(pd.GetGeoTransform()!=gt or pd.GetSpatialRef().GetAuthorityCode(None)!='32650' or support.shape!=(h,w)))
m=cube[0]==1;ok=cube[4]==1;check('support equals pilot',count(m!=support));check('AOI support domain',count((cube[0]!=1)&(cube[0]!=ND)))
for j,n in enumerate(names):check(n+' exterior ND',count(cube[j][~support]!=ND))
years=list(range(2000,2026));raw=np.full((26,h,w),ND,np.int16);obs=raw.copy();seen=[]
for f in sorted(Path(a.cube).glob('M01_Phase13_Spectral_Cube_*.tif')):
 d=gdal.Open(str(f));check(f.name+' reference grid',int(d.GetGeoTransform()!=gt or d.GetSpatialRef().GetAuthorityCode(None)!='32650' or (d.RasterXSize,d.RasterYSize)!=(w,h)))
 bm={d.GetRasterBand(i).GetDescription():i for i in range(1,d.RasterCount+1)}
 for y in years:
  if f'Y{y}_NBR' not in bm:continue
  raw[y-2000]=d.GetRasterBand(bm[f'Y{y}_NBR']).ReadAsArray();obs[y-2000]=d.GetRasterBand(bm[f'Y{y}_NOBS_NBR']).ReadAsArray();seen.append(y)
check('reference years complete and unique',int(seen!=years))
valid_base=(raw>=-10000)&(raw<=10000)&support
for j,t in enumerate([1,3,5],1):
 n=(valid_base&(obs>=t)).sum(axis=0);check(f'Q{t} annual support exact',count((cube[j]!=n)&support))
v=valid_base&(obs>=3);eligible=v.sum(axis=0)>=6
check('FIT_OK domain',count(support&~np.isin(cube[4],[0,1])))
check('fit implies sufficient years',count(ok&~eligible))
check('missing model count zero',count(support&~ok&(cube[5]!=0)))
check('RMSE valid where fit',count(ok&(cube[6]<0)))
check('RMSE ND where no fit',count(support&~ok&(cube[6]!=ND)))
nv=cube[5];vy=cube[7:14];vn=cube[14:21];check('vertex counts 2–7 where fit',count(ok&((nv<2)|(nv>7))))
first=2000+np.argmax(v,axis=0);last=2025-np.argmax(v[::-1],axis=0)
last_vertex=np.take_along_axis(vy,np.clip(nv-1,0,6)[None],axis=0)[0]
check('first vertex equals first Q3 valid year',count(ok&(vy[0]!=first)))
check('last vertex equals last Q3 valid year',count(ok&(last_vertex!=last)))
for i in range(7):
 active=ok&(nv>i);inactive=~active
 check(f'vertex {i+1} year valid range',count(active&((vy[i]<2000)|(vy[i]>2025))))
 observed=np.take_along_axis(v,np.clip(vy[i]-2000,0,25)[None],axis=0)[0]
 check(f'vertex {i+1} corresponds to valid observation',count(active&~observed))
 check(f'vertex {i+1} fitted value present',count(active&(vn[i]==ND)))
 check(f'vertex {i+1} inactive slots nodata',count(inactive&((vy[i]!=ND)|(vn[i]!=ND))))
 if i:check(f'vertex {i+1} strictly increasing',count(active&(vy[i]<=vy[i-1])))
# Reconstruct piecewise linear fitted NBR at observed times, independently calculate residual RMSE.
# EE's reported RMSE may reflect fitting conventions, so comparison is diagnostic, not an equality gate.
ss=np.zeros((h,w),np.float64);nr=np.zeros((h,w),np.int16)
for y in years:
 pred=np.full((h,w),np.nan,np.float32)
 for j in range(6):
  active=ok&(nv>j+1)&(vy[j]<=y)&(vy[j+1]>=y)
  if active.any():
   pred[active]=vn[j][active]+(vn[j+1][active]-vn[j][active])*(y-vy[j][active])/(vy[j+1][active]-vy[j][active])
 valid=v[y-2000]&ok&np.isfinite(pred)
 ss[valid]+=(pred[valid]-raw[y-2000][valid])**2;nr[valid]+=1
check('all Q3 observations covered by reconstructed segments',count(ok&(nr!=v.sum(axis=0))))
emp=np.sqrt(ss/np.maximum(nr,1))/10000
ee=cube[6]/10000
# Rasterize center-in-polygon zones for consistency with Phase 1.3.
zd=ogr.Open(a.zones);zl=zd.GetLayer();src=zl.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
crs=pd.GetSpatialRef();crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);tr=osr.CoordinateTransformation(src,crs)
zones={'SUPPORT':support}
for feat in zl:
 geom=feat.GetGeometryRef().Clone();geom.Transform(tr)
 vd=ogr.GetDriverByName('Memory').CreateDataSource('');vl=vd.CreateLayer('zone',crs,geom.GetGeometryType());f=ogr.Feature(vl.GetLayerDefn());f.SetGeometry(geom);vl.CreateFeature(f)
 r=gdal.GetDriverByName('MEM').Create('',w,h,1,gdal.GDT_Byte);r.SetGeoTransform(gt);r.SetProjection(crs.ExportToWkt());gdal.RasterizeLayer(r,[1],vl,burn_values=[1])
 zones[feat['zone_id']]=r.ReadAsArray().astype(bool)
# Descriptive magnitude statistics, not detection or attribution.
seg=vn[1:]-vn[:-1];valid_seg=np.arange(1,7)[:,None,None]<nv[None]
decline=np.maximum(0,np.max(np.where(valid_seg,-seg,0),axis=0))/10000
increase=np.maximum(0,np.max(np.where(valid_seg,seg,0),axis=0))/10000
metrics=[];hist=[]
for z,mask in zones.items():
 fit=mask&ok
 row=dict(zone=z,zone_pixels=int(mask.sum()),fit_pixels=int(fit.sum()),fit_pct=float(100*fit.sum()/mask.sum()),median_valid_years=float(np.median(cube[2][mask])),median_nvert=float(np.median(nv[fit])),rmse_ee_median=float(np.median(ee[fit])),rmse_ee_p90=float(np.quantile(ee[fit],.9)),rmse_ee_p95=float(np.quantile(ee[fit],.95)),rmse_reconstructed_median=float(np.median(emp[fit])),rmse_difference_median=float(np.median(ee[fit]-emp[fit])),rmse_difference_abs_p95=float(np.quantile(np.abs(ee[fit]-emp[fit]),.95)),rmse_reconstructed_le_010_pct=float(100*np.mean(emp[fit]<=.1)),rmse_reconstructed_gt_015_pct=float(100*np.mean(emp[fit]>.15)),median_largest_decline=float(np.median(decline[fit])),median_largest_increase=float(np.median(increase[fit])))
 metrics.append(row)
 for n in range(2,8):hist.append(dict(zone=z,vertices=n,pixels=int(count(fit&(nv==n))),pct=float(100*count(fit&(nv==n))/fit.sum())))
active=np.arange(7)[:,None,None]<nv[None];extreme=count(active&ok[None]&((vn<-10000)|(vn>10000)))
bad_pixel=(active&ok[None]&((vn<-10000)|(vn>10000))).any(axis=0)
zero=ok&(cube[6]==0)
summary=dict(outside_range_pixels=int(bad_pixel.sum()),rmse_ee_zero_pixels=int(zero.sum()),rmse_ee_zero_emp_gt_001_pixels=int(count(zero&(emp>.01))),rmse_ee_zero_emp_median=float(np.median(emp[zero])) if zero.any() else None,rmse_ee_zero_emp_max=float(emp[zero].max()) if zero.any() else None,fitted_vertex_min=float(vn[active&ok[None]].min()/10000),fitted_vertex_max=float(vn[active&ok[None]].max()/10000),checks=len(checks),failed=sum(r['status']=='FAIL' for r in checks),support=int(support.sum()),fit=int(ok.sum()),eligible=int((eligible&support).sum()),fitted_vertex_values_outside_physical_nbr_range=int(extreme),total_active_vertices=int(count(active&ok[None])),reported_rmse_min=float(ee[ok].min()),reported_rmse_max=float(ee[ok].max()))
save('checks.csv',checks);save('tile_metrics.csv',tile_metrics);save('zone_metrics.csv',metrics);save('vertex_histogram.csv',hist)
(out/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
# Compact mosaic (Int32 original values), no resampling.
r=gdal.GetDriverByName('GTiff').Create(str(out/'landtrendr_q3_mosaic.tif'),w,h,21,gdal.GDT_Int32,options=['COMPRESS=DEFLATE','PREDICTOR=2','TILED=YES','INTERLEAVE=BAND'])
r.SetProjection(pd.GetProjection());r.SetGeoTransform(gt)
for i,n in enumerate(names,1):
 b=r.GetRasterBand(i);b.SetNoDataValue(ND);b.SetDescription(n);b.WriteArray(cube[i-1])
r=None

# Residual / QA raster for downstream candidate screening. No model values changed.
qa=gdal.GetDriverByName('GTiff').Create(str(out/'landtrendr_q3_fit_qa.tif'),w,h,3,gdal.GDT_Int32,options=['COMPRESS=DEFLATE','PREDICTOR=2','TILED=YES'])
qa.SetProjection(pd.GetProjection());qa.SetGeoTransform(gt)
for j,(name,val) in enumerate([('RMSE_RECONSTRUCTED_X10000',np.rint(emp*10000)),('FITTED_VERTEX_OUTSIDE_NBR_RANGE',bad_pixel),('EE_RMSE_ZERO',zero)],1):
 b=qa.GetRasterBand(j);b.SetDescription(name);b.SetNoDataValue(ND);b.WriteArray(np.where(ok,val,ND).astype(np.int32))
qa=None
