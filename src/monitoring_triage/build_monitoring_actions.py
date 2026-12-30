#!/usr/bin/env python3
"""Monitoring triage: transparent operational triage, native 30 m grid."""
from pathlib import Path
import argparse,csv,json,collections,warnings,math
import numpy as np
from osgeo import gdal,ogr,osr
gdal.UseExceptions()
NODATA=-9999
LABELS={1:"Recent dual-index decline — investigate",2:"Historical corroborated loss — inspect",3:"Evidence gap / disagreement — resolve",4:"Persistent rebound candidate — monitor",5:"Rebound candidate — track",6:"Other consistent baseline — routine scan"}
def save_csv(p,rows):
    with open(p,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--inputs',required=True,type=Path);p.add_argument('--screen',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    d=gdal.Open(str(a.inputs/'uncertainty_q1_q3_q5.tif'))
    W,H=d.RasterXSize,d.RasterYSize;gt=d.GetGeoTransform();pr=d.GetProjection()
    def bands(ds):return {ds.GetRasterBand(i).GetDescription():ds.GetRasterBand(i) for i in range(1,ds.RasterCount+1)}
    b=bands(d);read=lambda n:b[n].ReadAsArray()
    support=read('MODEL_COUNT')!=b['MODEL_COUNT'].GetNoDataValue()
    srs=osr.SpatialReference();srs.ImportFromWkt(pr);srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    zs=ogr.Open(str(a.inputs/'study_zones.geojson'));zl=zs.GetLayer()
    source=zl.GetSpatialRef();source.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    tx=osr.CoordinateTransformation(source,srs)
    mem=ogr.GetDriverByName('Memory').CreateDataSource(''); ml=mem.CreateLayer('zone',srs,ogr.wkbUnknown)
    ml.CreateField(ogr.FieldDefn('zone',ogr.OFTInteger)); geometries={}
    for f in zl:
        geom=f.GetGeometryRef().Clone();geom.Transform(tx);z=int(f['zone_id'][1:]);geometries[z]=geom
        if z:
            nf=ogr.Feature(ml.GetLayerDefn());nf.SetField('zone',z);nf.SetGeometry(geom);ml.CreateFeature(nf)
    def rasterize(layer,opts):
        r=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);r.SetGeoTransform(gt);r.SetProjection(pr);gdal.RasterizeLayer(r,[1],layer,options=opts);return r.ReadAsArray()
    zone=rasterize(ml,['ATTRIBUTE=zone'])
    ao=mem.CreateLayer('aoi',srs,ogr.wkbUnknown);f=ogr.Feature(ao.GetLayerDefn());f.SetGeometry(geometries[0]);ao.CreateFeature(f)
    r=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);r.SetGeoTransform(gt);r.SetProjection(pr);gdal.RasterizeLayer(r,[1],ao,burn_values=[1]);exact=r.ReadAsArray()==1
    mask=support&exact
    assert np.all(zone[mask]>0), 'Unassigned AOI pixels'
    idx={};valid={}
    for fp in sorted(a.inputs.glob('M01_Phase13_Spectral_Cube_*.tif')):
        ds=gdal.Open(str(fp));assert ds.GetGeoTransform()==gt and ds.RasterXSize==W and ds.RasterYSize==H
        cb=bands(ds)
        for y in [2019,2020,2021,2023,2024,2025]:
            if f'Y{y}_NBR' not in cb:continue
            xx=np.stack([cb[f'Y{y}_{n}'].ReadAsArray() for n in ['NDVI','NBR']]).astype(np.float32)
            nn=np.stack([cb[f'Y{y}_NOBS_{n}'].ReadAsArray() for n in ['NDVI','NBR']])
            ok=np.all((xx>=-10000)&(xx<=10000)&(nn>=3),axis=0)&mask
            idx[y]=np.where(ok[None],xx/10000,np.nan);valid[y]=ok
    assert len(idx)==6
    early=[2019,2020,2021];late=[2023,2024,2025]
    n0=sum(valid[y].astype(np.uint8) for y in early);n1=sum(valid[y].astype(np.uint8) for y in late)
    eligible=mask&(n0>=2)&(n1>=2)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        delta=np.nanmedian(np.stack([idx[y] for y in late]),axis=0)-np.nanmedian(np.stack([idx[y] for y in early]),axis=0)
    delta=np.where(eligible[None],delta,np.nan)
    q3=read('Q3_CLASS_MMU9');models=read('MODEL_COUNT');loss=read('LOSS_MODEL_COUNT');reb=read('MMU_REBOUND_MODEL_COUNT');per=read('PERSISTENT_MODEL_COUNT');agree=read('CLASS_MMU_AGREE_ALL3')
    def actions(th):
        # Small tolerance prevents float representation changing boundary equality.
        direction=np.where(delta<=-th+1e-7,-1,np.where(delta>=th-1e-7,1,0))
        decline=eligible&np.all(direction==-1,axis=0)
        discord=eligible&(direction[0]!=direction[1])
        uncertain=(models!=3)|(agree!=1)|np.isin(q3,[8,9])|~eligible|discord
        historical=(loss==3)&(reb==0)&np.isin(q3,[3,7])
        code=np.zeros((H,W),np.uint8);code[mask]=6
        code[mask&(reb==3)]=5;code[mask&(per==3)]=4
        code[mask&historical]=2;code[mask&uncertain]=3;code[decline]=1
        flags=(decline.astype(np.uint16)+2*historical.astype(np.uint16)+4*(~eligible).astype(np.uint16)+8*discord.astype(np.uint16)+16*(models!=3).astype(np.uint16)+32*(agree!=1).astype(np.uint16)+64*np.isin(q3,[8,9]).astype(np.uint16)+128*(per==3).astype(np.uint16)+256*(reb==3).astype(np.uint16))
        return code,flags
    code,flags=actions(.10); area=abs(gt[1]*gt[5])/10000
    fields={'ACTION_CODE':code,'DELTA_NDVI':delta[0],'DELTA_NBR':delta[1],'VALID_EARLY_YEARS':n0,'VALID_LATE_YEARS':n1,'Q3_CLASS_MMU9':q3,'MODEL_COUNT':models,'LOSS_MODEL_COUNT':loss,'MMU_REBOUND_MODEL_COUNT':reb,'PERSISTENT_MODEL_COUNT':per,'CLASS_MMU_AGREE_ALL3':agree,'REASON_FLAGS':flags,'ZONE_ID':zone}
    tif=gdal.GetDriverByName('GTiff').Create(str(a.out/'monitoring_actions.tif'),W,H,len(fields),gdal.GDT_Float32,options=['TILED=YES','COMPRESS=DEFLATE','PREDICTOR=3','INTERLEAVE=BAND'])
    tif.SetGeoTransform(gt);tif.SetProjection(pr)
    for i,(name,x) in enumerate(fields.items(),1):
        band=tif.GetRasterBand(i);band.SetDescription(name);band.SetNoDataValue(NODATA);band.WriteArray(np.where(mask&np.isfinite(x),np.asarray(x,dtype=np.float32),np.float32(NODATA)))
    tif=None
    rows=[];sens=[]
    for z in range(4):
        m=mask if z==0 else mask&(zone==z);den=int(m.sum())
        for k,label in LABELS.items():
            n=int((m&(code==k)).sum());rows.append(dict(zone=f'Z{z:02d}',action_code=k,action=label,pixels=n,hectares=round(n*area,2),percent_of_zone=round(n/den*100,4)))
    for th in [.05,.10,.15]:
        c,_=actions(th)
        for k in LABELS:
            n=int((c==k).sum());sens.append(dict(threshold=th,action_code=k,pixels=n,hectares=round(n*area,2),percent_of_aoi=round(n/mask.sum()*100,4)))
    save_csv(a.out/'action_by_zone.csv',rows);save_csv(a.out/'threshold_sensitivity.csv',sens)
    # Spatial queue: fixed 600 m planning cells, nominal rectangles, not mine boundaries.
    grids=[]
    for r0 in range(0,H,20):
        for c0 in range(0,W,20):
            s=code[r0:r0+20,c0:c0+20];n=int((s>0).sum())
            if not n:continue
            cnt=np.bincount(s.ravel(),minlength=7);z=zone[r0:r0+20,c0:c0+20][s>0];zc=np.bincount(z,minlength=4)
            rec=dict(cell_id=f'R{r0//20:03d}C{c0//20:03d}',row=r0,col=c0,coverage_ha=round(n*area,2),dominant_zone=f'Z{int(np.argmax(zc)):02d}')
            for k in LABELS:rec[f'a{k}_ha']=round(int(cnt[k])*area,2)
            rec['decline_pct']=round(100*cnt[1]/n,2);grids.append(rec)
    grids.sort(key=lambda r:(-r['a1_ha'],-r['a2_ha'],-r['a3_ha'],r['cell_id']))
    for i,r in enumerate(grids,1):r['queue_rank']=i
    save_csv(a.out/'planning_grid_queue.csv',grids)
    gp=a.out/'monitoring_grid.gpkg'
    if gp.exists():gp.unlink()
    gds=ogr.GetDriverByName('GPKG').CreateDataSource(str(gp));gl=gds.CreateLayer('planning_grid',srs,ogr.wkbPolygon)
    for k,v in grids[0].items():gl.CreateField(ogr.FieldDefn(k,ogr.OFTString if isinstance(v,str) else ogr.OFTInteger if isinstance(v,int) else ogr.OFTReal))
    gl.StartTransaction()
    for rec in grids:
        f=ogr.Feature(gl.GetLayerDefn())
        for k,v in rec.items():f.SetField(k,v)
        x0=gt[0]+rec['col']*gt[1];x1=gt[0]+min(rec['col']+20,W)*gt[1];y0=gt[3]+rec['row']*gt[5];y1=gt[3]+min(rec['row']+20,H)*gt[5]
        ring=ogr.Geometry(ogr.wkbLinearRing)
        for x,y in [(x0,y0),(x1,y0),(x1,y1),(x0,y1),(x0,y0)]:ring.AddPoint_2D(x,y)
        poly=ogr.Geometry(ogr.wkbPolygon);poly.AddGeometry(ring);f.SetGeometry(poly);gl.CreateFeature(f)
    gl.CommitTransaction();gds=None
    # Keep cross-sensor outcomes at sampled coordinates only; do not extrapolate.
    pts=[];features=[]
    with a.screen.open() as f:
        for rec in csv.DictReader(f):
            x=float(rec['easting']);y=float(rec['northing']);c=int(math.floor((x-gt[0])/gt[1]));r=int(math.floor((y-gt[3])/gt[5]));k=int(code[r,c]) if 0<=c<W and 0<=r<H else 0
            rec['map_action_code']=k;pts.append(rec)
            features.append({'type':'Feature','geometry':{'type':'Point','coordinates':[float(rec['longitude']),float(rec['latitude'])]},'properties':{key:rec[key] for key in ['sample_id','automated_screen','map_action_code']}})
    save_csv(a.out/'cross_sensor_sample_overlay.csv',pts)
    (a.out/'cross_sensor_sample_overlay.geojson').write_text(json.dumps({'type':'FeatureCollection','features':features}))
    ctr=collections.Counter((r['map_action_code'],r['automated_screen']) for r in pts)
    save_csv(a.out/'sample_action_crosstab.csv',[dict(action_code=k,automated_screen=s,sample_count=n) for (k,s),n in sorted(ctr.items())])
    checks={'aoi_supported_pixels':int(mask.sum()),'support_outside_exact_aoi_excluded':int((support&~exact).sum()),'zone_partition_ok':sum(r['pixels'] for r in rows if r['zone']!='Z00')==int(mask.sum()),'action_closure_ok':int((code>0).sum())==int(mask.sum()),'grid_closure_ok':abs(sum(r['coverage_ha'] for r in grids)-mask.sum()*area)<.01,'recent_eligible_pixels':int(eligible.sum()),'sample_count':len(pts),'samples_outside_aoi':sum(r['map_action_code']==0 for r in pts),'planning_cells':len(grids),'decline_cells':sum(r['a1_ha']>0 for r in grids),'threshold':.1}
    assert all(checks[k] for k in ['zone_partition_ok','action_closure_ok','grid_closure_ok'])
    assert np.all((code==1)==(eligible&np.all(delta<=-.10+1e-7,axis=0)))
    (a.out/'run_manifest.json').write_text(json.dumps(checks,indent=2,default=lambda v:v.item()))
    print(json.dumps(checks,indent=2,default=lambda v:v.item()))
if __name__=='__main__':main()
