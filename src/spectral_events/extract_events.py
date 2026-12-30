#!/usr/bin/env python3
"""Spectral event extraction: reproducible pixel-level spectral event extraction.
python extract_events.py --tiles DIR --cube DIR --pilot FILE --zones GEOJSON --out DIR
Dependencies: GDAL, NumPy. Inputs: original Phase 2.1 Q3 exports, raw Phase 1.3 cube, pilot support, audit zones."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from osgeo import gdal,ogr,osr
gdal.UseExceptions()
ND=-32768; GT=(538980.,30.,0.,84420.,0.,-30.); H,W=996,995
SCENARIOS={'permissive':(1000,500),'baseline':(1500,1000),'conservative':(2000,1500)}
def events(yy,nn,nv,ok,loss_threshold,gain_threshold):
    """All NBR values are encoded ×10000. Strict consecutive negative segments form one run.
    Largest qualifying run is primary (earliest tie); search for peak after trough until next qualifying loss starts."""
    shp=nv.shape
    active=(np.arange(6).reshape((6,)+(1,)*nv.ndim)+1)<nv[None]
    diff=nn[1:]-nn[:-1]; down=active&(diff<0)&ok
    # Start, last endpoint, magnitude for each possible qualifying decline run.
    mags=np.zeros_like(diff); ends=np.zeros_like(diff,dtype=np.int8)
    for j in range(6):
        start=down[j]&(~down[j-1] if j else True); cont=start.copy()
        for k in range(j,6):
            cont &= down[k]
            mags[j]+=np.where(cont,-diff[k],0)
            ends[j]=np.where(cont,k+1,ends[j])
    qual=(mags>=loss_threshold)&ok
    events_n=qual.sum(axis=0); has=events_n>0
    ix=np.argmax(np.where(qual,mags,-1),axis=0)
    def pick(ar,i):return np.take_along_axis(ar,np.clip(i,0,ar.shape[0]-1)[None],axis=0)[0]
    end=pick(ends,ix); start_year=pick(yy,ix); trough_year=pick(yy,end)
    pre=pick(nn,ix); trough=pick(nn,end); mag=pick(mags,ix)
    # Earliest qualifying loss strictly after this run; endpoint of recovery search is its start.
    next_i=np.full(shp,7,dtype=np.int8)
    prev_n=np.zeros(shp,np.int8); later_n=prev_n.copy()
    for j in range(6):
        prev_n+=qual[j]&(j<ix); later_n+=qual[j]&(j>end-1)
        next_i=np.where(qual[j]&(j>=end)&(j<next_i),j,next_i)
    limit=np.where(next_i<7,next_i,nv-1)
    follow=has&(limit>end)
    best=np.full(shp,-1000000,dtype=np.int32); peak_i=np.zeros(shp,np.int8)
    first_up=np.full(shp,7,dtype=np.int8)
    for j in range(7):
        candidate=has&(j>=end)&(j<=limit)&(j<nv)
        better=candidate&(nn[j]>best)
        best=np.where(better,nn[j],best);peak_i=np.where(better,j,peak_i)
        if j<6:
            up=has&(j>=end)&(j<limit)&active[j]&(diff[j]>0)
            first_up=np.where(up&(first_up==7),j,first_up)
    peak=pick(nn,peak_i); peak_year=pick(yy,peak_i); limit_year=pick(yy,limit)
    gain=np.maximum(0,peak-trough); paired=follow&(gain>=gain_threshold)
    recovery_start=pick(yy,first_up)
    ratio=np.divide(gain,mag,out=np.zeros(shp,float),where=has&(mag>0))
    dur=trough_year-start_year
    recdur=peak_year-trough_year
    loss_rate=np.divide(mag,dur,out=np.zeros(shp,float),where=has&(dur>0))/10000
    rec_rate=np.divide(gain,recdur,out=np.zeros(shp,float),where=paired&(recdur>0))/10000
    end_gain=pick(nn,limit)-trough
    endpoint_ratio=np.divide(end_gain,mag,out=np.zeros(shp,float),where=has&(mag>0))
    # 0 no qualifying loss; 1 loss + follow-up but gain below threshold; 2 paired gain; 3 no post-trough interval.
    status=np.where(has,np.where(paired,2,np.where(follow,1,3)),0)
    return locals()

def synthetic_tests():
    def run(y,n,loss=1500,gain=1000):
        k=len(y);yy=np.full((7,1),ND,np.int32);nn=yy.copy();yy[:k,0]=y;nn[:k,0]=n
        return events(yy,nn,np.array([k]),np.array([True]),loss,gain)
    a=run([2000,2002,2005,2010,2015,2020],[7000,6200,5000,7500,5500,6500])
    assert a['events_n'][0]==2 and a['start_year'][0]==2000 and a['trough_year'][0]==2005 and a['gain'][0]==2500 and a['limit_year'][0]==2010 and a['paired'][0] and a['later_n'][0]==1
    a=run([2000,2005,2010],[7000,5000,5500]);assert a['status'][0]==1
    a=run([2000,2005,2010],[7000,7500,4000]);assert a['status'][0]==3
    a=run([2000,2005,2010],[7000,6600,7200]);assert a['status'][0]==0
    a=run([2000,2005,2010,2015],[7000,5000,4800,5800]);assert a['mag'][0]==2200 and a['gain'][0]==1000 and a['paired'][0]
    a=run([2000,2005,2010,2015,2020],[7000,5000,5500,3500,4500]);assert a['start_year'][0]==2000 and a['limit_year'][0]==2010 and a['gain'][0]==500 and not a['paired'][0]
    return 6

def main():
    p=argparse.ArgumentParser()
    for k in ['tiles','cube','pilot','zones','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    checks=[]
    def check(name,n):checks.append({'check':name,'error_count':int(n),'status':'PASS' if n==0 else 'FAIL'})
    def count(x):return int(np.count_nonzero(x))
    def save(name,rows):
        with (out/name).open('w',newline='') as f:
            q=csv.DictWriter(f,fieldnames=list(rows[0]));q.writeheader();q.writerows(rows)
    check('synthetic edge cases (6)',0 if synthetic_tests()==6 else 1)
    mosaic=np.full((21,H,W),ND,np.int32)
    for t,(x,y,w,h) in {'NW':(0,0,498,498),'NE':(498,0,497,498),'SW':(0,498,498,498),'SE':(498,498,497,498)}.items():
        d=gdal.Open(str(Path(a.tiles)/f'M01_Phase21_LT_NBR_Q3_{t}.tif'))
        assert d.GetGeoTransform()==(GT[0]+30*x,30.,0.,GT[3]-30*y,0.,-30.) and (d.RasterXSize,d.RasterYSize,d.RasterCount)==(w,h,21)
        mosaic[:,y:y+h,x:x+w]=d.ReadAsArray()
    pd=gdal.Open(a.pilot);pb=next(pd.GetRasterBand(i) for i in range(1,pd.RasterCount+1) if pd.GetRasterBand(i).GetDescription()=='NOBS_COMMON')
    support=pb.ReadAsArray()!=ND;ok=mosaic[4]==1
    check('support agrees with pilot',count((mosaic[0]==1)!=support));check('model availability',count(ok!=support))
    yy=mosaic[7:14];nn=mosaic[14:21];nv=mosaic[5]
    raw=np.full((26,H,W),ND,np.int16);obs=raw.copy();seen=[]
    for f in sorted(Path(a.cube).glob('M01_Phase13_Spectral_Cube_*.tif')):
        d=gdal.Open(str(f));assert d.GetGeoTransform()==GT
        bm={d.GetRasterBand(i).GetDescription():i for i in range(1,d.RasterCount+1)}
        for y in range(2000,2026):
            if f'Y{y}_NBR' in bm:
                raw[y-2000]=d.GetRasterBand(bm[f'Y{y}_NBR']).ReadAsArray()
                obs[y-2000]=d.GetRasterBand(bm[f'Y{y}_NOBS_NBR']).ReadAsArray();seen.append(y)
    assert seen==list(range(2000,2026))
    valid=(raw>=-10000)&(raw<=10000)&support&(obs>=3)
    check('Q3 valid counts match source',count(ok&(valid.sum(axis=0)!=mosaic[2])))
    ss=np.zeros((H,W),float);nr=np.zeros((H,W),np.int16)
    for y in range(2000,2026):
        pred=np.full((H,W),np.nan,np.float64)
        for j in range(6):
            m=ok&(nv>j+1)&(yy[j]<=y)&(yy[j+1]>=y)
            pred[m]=nn[j][m]+(nn[j+1][m]-nn[j][m])*(y-yy[j][m])/(yy[j+1][m]-yy[j][m])
        m=valid[y-2000]&ok&np.isfinite(pred);ss[m]+=(pred[m]-raw[y-2000][m])**2;nr[m]+=1
    check('all Q3 observations reconstructed',count(ok&(nr!=valid.sum(axis=0))))
    rmse=np.sqrt(ss/np.maximum(nr,1))/10000
    active=(np.arange(7)[:,None,None]<nv[None])&ok
    physical=(active&((nn<-10000)|(nn>10000))).any(axis=0)
    # QA conditions are diagnostic, not validated confidence probabilities.
    poorfit=rmse>.15; short=mosaic[2]<20; ee_zero=mosaic[6]==0
    screen=ok&~physical&~poorfit&~short
    source=ogr.Open(a.zones);ly=source.GetLayer();src=ly.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    crs=pd.GetSpatialRef();crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    tr=osr.CoordinateTransformation(src,crs);zones={}
    for f in ly:
        geom=f.GetGeometryRef().Clone();geom.Transform(tr)
        vd=ogr.GetDriverByName('Memory').CreateDataSource('');vl=vd.CreateLayer('zone',crs,geom.GetGeometryType())
        feat=ogr.Feature(vl.GetLayerDefn());feat.SetGeometry(geom);vl.CreateFeature(feat)
        rr=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);rr.SetGeoTransform(GT);rr.SetProjection(crs.ExportToWkt());gdal.RasterizeLayer(rr,[1],vl,burn_values=[1])
        zones[f['zone_id']]=rr.ReadAsArray().astype(bool)
    zones['SUPPORT']=support
    scenario_rows=[];annual=[];baseline_rows=[];qa_rows=[];scenario_masks={}
    def med(a,m):return float(np.median(a[m])) if m.any() else None
    for scenario,(lt,gt) in SCENARIOS.items():
        e=events(yy,nn,nv,ok,lt,gt);has=e['has'];paired=e['paired'];scenario_masks[scenario]=(has.copy(),paired.copy())
        check(scenario+' event magnitude equals pre minus trough',count(has&(e['mag']!=e['pre']-e['trough'])))
        check(scenario+' loss duration positive',count(has&(e['dur']<=0)))
        check(scenario+' primary loss threshold',count(has&(e['mag']<lt)))
        check(scenario+' paired recovery chronology',count(paired&((e['peak_year']<=e['trough_year'])|(e['peak_year']>e['limit_year'])|(e['gain']<gt)|(e['recovery_start']<e['trough_year'])|(e['recovery_start']>=e['peak_year']))))
        check(scenario+' event count equals earlier + primary + later',count(has&(e['events_n']!=e['prev_n']+1+e['later_n'])))
        check(scenario+' no paired gain without loss',count(paired&~has))
        for z,m in zones.items():
            den=count(m);loss=m&has;rec=m&paired
            scenario_rows.append(dict(scenario=scenario,zone=z,loss_threshold=lt/10000,gain_threshold=gt/10000,zone_pixels=den,loss_pixels=count(loss),loss_area_ha=count(loss)*.09,loss_pct=100*count(loss)/den,pair_pixels=count(rec),pair_area_ha=count(rec)*.09,pair_pct_of_loss=100*count(rec)/max(count(loss),1),screened_loss_pixels=count(loss&screen),screened_loss_ha=count(loss&screen)*.09,screened_pair_pixels=count(rec&screen),screened_pair_ha=count(rec&screen)*.09,repeat_loss_pixels=count(loss&(e['events_n']>=2))))
        if scenario!='baseline':continue
        # Quality flag bits; crossing 2013 is a caution, not proof of sensor artefact.
        sensor=has&(e['start_year']<=2013)&(e['trough_year']>=2013)
        left=has&(e['ix']==0);right=has&(e['end']==nv-1)
        incomplete=has&(np.take_along_axis(yy,np.clip(nv-1,0,6)[None],axis=0)[0]<2025)
        weak=has&(((e['start_year']<=2003)&(e['trough_year']>=2003))|((e['start_year']<=2011)&(e['trough_year']>=2011)))
        flag=physical.astype(np.int32)+2*poorfit+4*short+8*ee_zero+16*sensor+32*left+64*right+128*incomplete+256*weak
        for z,m in zones.items():
            loss=m&has;rec=m&paired;fo=m&e['follow'];screenloss=loss&screen
            baseline_rows.append(dict(zone=z,loss_pixels=count(loss),paired_pixels=count(rec),no_followup_pixels=count(loss&~e['follow']),below_gain_pixels=count(fo&~paired),repeated_loss_pixels=count(loss&(e['events_n']>=2)),later_loss_pixels=count(loss&(e['later_n']>0)),median_loss_nbr=med(e['mag']/10000,loss),median_loss_duration_yr=med(e['dur'],loss),median_peak_gain_nbr=med(e['gain']/10000,rec),median_recovery_ratio=med(e['ratio'],rec),median_endpoint_ratio=med(e['endpoint_ratio'],rec),median_trough_to_peak_yr=med(e['recdur'],rec),median_recovery_rate_nbr_yr=med(e['rec_rate'],rec),ratio_ge1_pixels=count(rec&(e['ratio']>=1)),endpoint_ratio_ge1_pixels=count(rec&(e['endpoint_ratio']>=1)),screened_loss_pixels=count(screenloss),screened_paired_pixels=count(rec&screen)))
            qa_rows.append(dict(zone=z,physical_range_pixels=count(m&physical),rmse_gt015_pixels=count(m&poorfit),short_record_pixels=count(m&short),ee_rmse_zero_pixels=count(m&ee_zero),loss_crosses_2013_pixels=count(m&sensor),loss_crosses_weak_year_pixels=count(m&weak),loss_at_first_vertex_pixels=count(m&left),loss_trough_at_last_vertex_pixels=count(m&right),loss_last_year_lt2025_pixels=count(m&incomplete)))
            for y in range(2000,2026):
                annual.append(dict(zone=z,year=y,primary_loss_start_pixels=count(loss&(e['start_year']==y)),primary_loss_trough_pixels=count(loss&(e['trough_year']==y)),paired_recovery_start_pixels=count(rec&(e['recovery_start']==y)),paired_recovery_peak_pixels=count(rec&(e['peak_year']==y))))
        # Every metric has a specific mask; missing events are not zero-valued years.
        fields=[]
        def f(n,x,m=ok):fields.append((n,np.where(m,np.asarray(x,dtype=np.float32),np.float32(ND))))
        f('EVENT_STATUS',e['status']);f('QUALIFYING_LOSS_COUNT',e['events_n']);f('QA_FLAGS',flag);f('SCREEN_OK',screen);f('RMSE_RECONSTRUCTED',rmse)
        f('PRIMARY_LOSS_START',e['start_year'],has);f('PRIMARY_LOSS_TROUGH',e['trough_year'],has);f('LOSS_MAG_NBR',e['mag']/10000,has);f('LOSS_DURATION_YR',e['dur'],has);f('LOSS_RATE_NBR_YR',e['loss_rate'],has)
        f('PRE_LOSS_NBR',e['pre']/10000,has);f('TROUGH_NBR',e['trough']/10000,has);f('EARLIER_LOSS_COUNT',e['prev_n'],has);f('LATER_LOSS_COUNT',e['later_n'],has)
        f('RECOVERY_WINDOW_END',e['limit_year'],has);f('RECOVERY_PEAK_GAIN_NBR',e['gain']/10000,e['follow']);f('RECOVERY_PEAK_RATIO',e['ratio'],e['follow']);f('WINDOW_END_NET_GAIN_NBR',e['end_gain']/10000,e['follow']);f('WINDOW_END_RATIO',e['endpoint_ratio'],e['follow'])
        f('RECOVERY_START',e['recovery_start'],paired);f('RECOVERY_PEAK_YEAR',e['peak_year'],paired);f('TROUGH_TO_PEAK_YR',e['recdur'],paired);f('RECOVERY_RATE_NBR_YR',e['rec_rate'],paired)
        # Retain chronology of every qualifying run (max 3 among six segments).
        rank=np.cumsum(e['qual'],axis=0)
        for k in range(1,4):
            q=e['qual']&(rank==k);m=q.any(axis=0);ix=np.argmax(q,axis=0);en=e['pick'](e['ends'],ix)
            f(f'LOSS_EVENT_{k}_START',e['pick'](yy,ix),m);f(f'LOSS_EVENT_{k}_END',e['pick'](yy,en),m);f(f'LOSS_EVENT_{k}_MAG',e['pick'](e['mags'],ix)/10000,m)
        check('baseline event count <=3',count(e['events_n']>3))
        check('baseline status domain',count(ok&~np.isin(e['status'],[0,1,2,3])))
        r=gdal.GetDriverByName('GTiff').Create(str(out/'spectral_event_metrics.tif'),W,H,len(fields),gdal.GDT_Float32,options=['TILED=YES','COMPRESS=DEFLATE','PREDICTOR=3','INTERLEAVE=BAND'])
        r.SetGeoTransform(GT);r.SetProjection(pd.GetProjection())
        for j,(n,x) in enumerate(fields,1):
            b=r.GetRasterBand(j);b.SetDescription(n);b.SetNoDataValue(ND);b.WriteArray(x)
        r=None
        save('band_manifest.csv',[dict(band=j,name=n,nodata=ND) for j,(n,x) in enumerate(fields,1)])
        print('baseline raster saved',len(fields),'bands',flush=True)
    # Candidate stability across these thresholds only, not model sensitivity or probability.
    sensitivity=[]
    for z,m in zones.items():
        l=[scenario_masks[k][0] for k in SCENARIOS];r=[scenario_masks[k][1] for k in SCENARIOS]
        sensitivity.append(dict(zone=z,loss_all_three_pixels=count(m&l[0]&l[1]&l[2]),loss_any_pixels=count(m&(l[0]|l[1]|l[2])),paired_all_three_pixels=count(m&r[0]&r[1]&r[2]),paired_any_pixels=count(m&(r[0]|r[1]|r[2]))))
    check('loss masks nested by threshold',count((scenario_masks['conservative'][0]&~scenario_masks['baseline'][0])|(scenario_masks['baseline'][0]&~scenario_masks['permissive'][0])))
    save('checks.csv',checks);save('threshold_sensitivity.csv',scenario_rows);save('threshold_overlap.csv',sensitivity);save('baseline_summary.csv',baseline_rows);save('annual_primary_event_counts.csv',annual);save('quality_flags_by_zone.csv',qa_rows)
    print(json.dumps({'checks':len(checks),'failures':sum(c['status']=='FAIL' for c in checks),'support':count(support)},indent=2))
if __name__=='__main__':main()
