#!/usr/bin/env python3
"""Run with GDAL+NumPy: python audit_cube.py --cube DIR --pilot DIR --zones GEOJSON --season CSV CSV --out DIR."""
import argparse,csv,glob,os,json
from pathlib import Path
from osgeo import gdal,ogr,osr
import numpy as np
gdal.UseExceptions()
p=argparse.ArgumentParser()
p.add_argument('--cube',required=True);p.add_argument('--pilot',required=True);p.add_argument('--zones',required=True);p.add_argument('--season',nargs='+',required=True);p.add_argument('--out',required=True)
a=p.parse_args(); out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
def save(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
files=sorted(glob.glob(a.cube+'/M01_Phase13_Spectral_Cube_*.tif'))
assert len(files)==7
ds0=gdal.Open(files[0]); shape=(ds0.RasterYSize,ds0.RasterXSize); gt=ds0.GetGeoTransform(); crs=ds0.GetSpatialRef(); assert crs.GetAuthorityCode(None)=='32650'
zones={}; zd=ogr.Open(a.zones); zl=zd.GetLayer(); src=zl.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); tr=osr.CoordinateTransformation(src,crs)
for feat in zl:
    geom=feat.GetGeometryRef().Clone();geom.Transform(tr)
    vd=ogr.GetDriverByName('Memory').CreateDataSource('');vl=vd.CreateLayer('zone',crs,geom.GetGeometryType());f=ogr.Feature(vl.GetLayerDefn());f.SetGeometry(geom);vl.CreateFeature(f)
    r=gdal.GetDriverByName('MEM').Create('',shape[1],shape[0],1,gdal.GDT_Byte);r.SetGeoTransform(gt);r.SetProjection(crs.ExportToWkt());gdal.RasterizeLayer(r,[1],vl,burn_values=[1])
    zones[feat['zone_id']]=r.ReadAsArray().astype(bool)
dates={}
for s in a.season:
    with open(s) as f:
        for r in csv.DictReader(f):
            if r['window_id']=='Annual' and r['zone_id']=='Z00':dates[int(float(r['year']))]=int(float(r['available_dates']))
idx=['NBR','NDVI','NDMI','BSI','EVI']; names=idx+['NOBS_'+i for i in idx]+['NOBS_COMMON']
nd=-32768; checks=[]; manifest=[]; annual=[]; pilot=[]; transition=[]; stack=[]; prev=None; prevcount=None; prevyear=None; base=None
def check(label,errors):
    checks.append(dict(check=label,error_count=int(errors),status='PASS' if errors==0 else 'FAIL'))
for file in files:
    d=gdal.Open(file); start,end=map(int,Path(file).stem.split('_')[-2:]); check(Path(file).name+' grid',int((d.RasterYSize,d.RasterXSize)!=shape or d.GetGeoTransform()!=gt or not d.GetSpatialRef().IsSame(crs)));check(Path(file).name+' band count',int(d.RasterCount!=11*(end-start+1)))
    for y in range(start,end+1):
        arrays=[]
        for j,n in enumerate(names):
            k=(y-start)*11+j+1;b=d.GetRasterBand(k); check(f'{y} {n} schema',int(b.GetDescription()!=f'Y{y}_{n}' or b.GetNoDataValue()!=nd or b.DataType!=gdal.GDT_Int16)); arrays.append(b.ReadAsArray());manifest.append(dict(file=Path(file).name,band=k,year=y,variable=n,scale_factor=0.0001 if j<5 else 1,nodata=nd))
        ar=np.stack(arrays); common=ar[10]; support=common!=nd
        if base is None:base=support.copy()
        check(f'{y} support consistent',np.count_nonzero(support!=base))
        check(f'{y} Z00 pixel centers supported',np.count_nonzero(zones['Z00']&~support))
        for j,n in enumerate(idx):
            v,c=ar[j],ar[j+5]; hi=15000 if n=='EVI' else 10000
            check(f'{y} {n} spectral range',np.count_nonzero((v!=nd)&((v < -10000)|(v>hi))))
            check(f'{y} {n} count range',np.count_nonzero(support&((c<0)|(c>common)))+np.count_nonzero(~support&(c!=nd)))
            check(f'{y} {n} mask matches count',np.count_nonzero((v!=nd)!=(c>0)))
        check(f'{y} common count range',np.count_nonzero(support&((common<0)|(common>dates[y]))))
        for z,m in sorted(zones.items()):
            c=ar[5][m];row=dict(year=y,zone=z,pixels=int(m.sum()),available_dates=dates[y],mean_nbr_nobs=float(c.mean()))
            for threshold in [1,3,5,10]:row[f'coverage_ge{threshold}_pct']=float(100*np.mean(c>=threshold))
            for j,n in enumerate(idx):
                v=ar[j][m];v=v[v!=nd];row[n+'_median']=float(np.median(v)/10000) if v.size else ''
            annual.append(row)
            if prev is not None:
                mm=m&(ar[5]>=3)&(prevcount>=3); delta=(ar[0][mm].astype(np.int32)-prev[mm])/10000
                transition.append(dict(zone=z,year_from=prevyear,year_to=y,matched_pixels=int(mm.sum()),matched_pct=float(100*mm.sum()/m.sum()),median_nbr_delta=float(np.median(delta)) if delta.size else '',p10=float(np.quantile(delta,.1)) if delta.size else '',p90=float(np.quantile(delta,.9)) if delta.size else ''))
        stack.append(ar[5].copy());prev=ar[0].copy();prevcount=ar[5].copy();prevyear=y
        pf=Path(a.pilot)/f'M01_Landsat_Pilot_Cube_{y}.tif'
        if pf.exists():
            pd=gdal.Open(str(pf));check(f'{y} pilot grid',int(pd.GetGeoTransform()!=gt or (pd.RasterYSize,pd.RasterXSize)!=shape or not pd.GetSpatialRef().IsSame(crs)));pm={pd.GetRasterBand(i).GetDescription():i for i in range(1,pd.RasterCount+1)}
            for j,n in enumerate(names):
                v=pd.GetRasterBand(pm[n]).ReadAsArray();diff=ar[j]!=v;mask=(ar[j]!=nd)&(v!=nd);row=dict(year=y,variable=n,differing_pixels=int(diff.sum()),mask_mismatch=int(np.count_nonzero((ar[j]!=nd)!=(v!=nd))),max_abs_diff_encoded=int(np.max(np.abs(ar[j][mask].astype(np.int32)-v[mask]))) if np.any(mask) else 0);pilot.append(row);check(f'{y} pilot {n} exact',diff.sum())
        print(y,'done',flush=True)
assert [r['year'] for r in manifest[::11]]==list(range(2000,2026))
assert len(pilot)==44, 'Need all four pilot rasters'
elig=[];s=np.stack(stack)
for threshold in [1,3,5]:
    yes=s>=threshold; n= yes.sum(axis=0); gap=np.zeros(shape,np.uint8);run=gap.copy()
    for yy in yes:
        run=np.where(yy,0,run+1);gap=np.maximum(gap,run)
    for z,m in sorted(zones.items()):
        elig.append(dict(zone=z,threshold=threshold,pixels=int(m.sum()),median_valid_years=float(np.median(n[m])),at_least_6_pct=float(100*np.mean(n[m]>=6)),at_least_20_pct=float(100*np.mean(n[m]>=20)),all_26_pct=float(100*np.mean(n[m]==26)),max_gap_le3_pct=float(100*np.mean(gap[m]<=3)),early_and_late_ge3_years_pct=float(100*np.mean((yes[:14].sum(axis=0)[m]>=3)&(yes[14:].sum(axis=0)[m]>=3)))))
save('checks.csv',checks);save('band_manifest.csv',manifest);save('annual_zone_metrics.csv',annual);save('pilot_comparison.csv',pilot);save('annual_transition_matched_pixels.csv',transition);save('temporal_eligibility.csv',elig)
print(json.dumps(dict(checks=len(checks),failed=sum(r['status']=='FAIL' for r in checks),bands=len(manifest),support=int(base.sum()),zone_pixels={z:int(m.sum()) for z,m in zones.items()},support_outside_center_Z00=int((base&~zones['Z00']).sum())),indent=2))
