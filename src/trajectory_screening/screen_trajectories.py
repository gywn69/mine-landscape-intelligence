#!/usr/bin/env python3
"""M01 Phase 2.3 multi-index corroboration, deterministic screening (not supervised classification).
python screen_trajectories.py --events FILE --cube DIR --zones GEOJSON --out DIR
Requires GDAL, NumPy, SciPy."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from osgeo import gdal,ogr,osr
from scipy.ndimage import label
gdal.UseExceptions()
ND=-32768; GT=(538980.,30.,0.,84420.,0.,-30.); H,W=996,995
IDX=['NBR','NDVI','NDMI','BSI','EVI']; SUPPORT_IDX=IDX[1:]
THRESH=np.array([.10,.08,.08,.08],np.float32)
RANGE=np.array([.25,.25,.20,.20,.25],np.float32)
CLASSES={0:'No qualifying NBR loss; variable or unresolved',1:'Low observed variability; no qualifying NBR loss',2:'Loss not corroborated by supporting indices',3:'Corroborated loss; no qualifying NBR rebound',4:'Corroborated loss; rebound not corroborated',5:'Corroborated rebound candidate',6:'Persistent rebound candidate',7:'Later qualifying NBR loss after corroborated primary',8:'Insufficient evidence / technical review',9:'Small event-class patch; review'}
def save(p,rows):
    with open(p,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def estimate(ar,valid,center,lo,hi):
    """Median of up to 3 quality-screened annual values near vertex within disjoint bounds."""
    rows=[]
    for k in [-1,0,1]:
        y=center+k; ix=np.clip(y-2000,0,25)
        v=np.take_along_axis(ar,ix[None],axis=0)[0]
        good=np.take_along_axis(valid,ix[None],axis=0)[0]&(y>=lo)&(y<=hi)&(y>=2000)&(y<=2025)&(center>=2000)&(center<=2025)
        rows.append(np.where(good,v,np.inf))
    arr=np.sort(np.stack(rows),axis=0);n=np.isfinite(arr).sum(axis=0)
    # Avoid inf arithmetic on none. Median of 1, 2, 3 finite observations.
    out=np.full(center.shape,np.nan,np.float32)
    for j in [1,2,3]:
        m=n==j
        out[m]=(arr[(j-1)//2][m]+arr[j//2][m])/2
    return out,n.astype(np.uint8)
def compare(ar,valid,start,end):
    """Disjoint annual endpoint windows, split by midpoint; no reuse of annual observations."""
    mid=(start+end)//2
    v0,n0=estimate(ar,valid,start,np.full(start.shape,2000),mid)
    v1,n1=estimate(ar,valid,end,mid+1,np.full(start.shape,2025))
    good=(start>=2000)&(end>start)&(end<=2025)&(n0>0)&(n1>0)
    return np.where(good,v1-v0,np.nan),np.where(good,np.minimum(n0,n1),0).astype(np.uint8)
def votes(delta,t,minimum):
    finite=np.isfinite(delta)
    p=finite&(delta>=t[:,None,None])
    n=p.sum(axis=0);avail=finite.sum(axis=0)
    both=(p[0]|p[3])&(p[1]|p[2]) # vegetation + moisture/bare families
    return n,avail,(n>=minimum)&both&(avail>=max(3,minimum))
def assign(ok,screen,has,pair,later,stable,loss_av,loss_yes,rec_av,rec_yes,persistent):
    c=np.full(ok.shape,ND,np.int16)
    c[ok]=0;c[ok&stable&~has]=1
    c[ok&has]=2;c[ok&has&loss_yes&~pair]=3
    c[ok&has&loss_yes&pair]=4
    c[ok&has&loss_yes&pair&rec_yes]=5
    c[ok&has&loss_yes&pair&rec_yes&persistent]=6
    # Later NBR loss is an unresolved recurrence cue, not independent corroboration.
    c[ok&has&loss_yes&later]=7
    uncertain=ok&(~screen|(has&(loss_av<3))|(has&loss_yes&pair&~later&(rec_av<3)))
    c[uncertain]=8
    return c
def main():
    p=argparse.ArgumentParser()
    for k in ['events','cube','zones','out']:p.add_argument('--'+k,required=True)
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    d=gdal.Open(a.events);assert d.GetGeoTransform()==GT and d.GetSpatialRef().GetAuthorityCode(None)=='32650' and (d.RasterXSize,d.RasterYSize,d.RasterCount)==(W,H,32)
    en={d.GetRasterBand(i).GetDescription():i for i in range(1,d.RasterCount+1)}
    def read(n):return d.GetRasterBand(en[n]).ReadAsArray()
    st=read('EVENT_STATUS');ok=st!=ND;has=np.isin(st,[1,2,3]);pair=st==2;screen=read('SCREEN_OK')==1;later=read('LATER_LOSS_COUNT')>=1
    start=read('PRIMARY_LOSS_START').astype(np.int32);trough=read('PRIMARY_LOSS_TROUGH').astype(np.int32);peak=read('RECOVERY_PEAK_YEAR').astype(np.int32)
    mag=read('LOSS_MAG_NBR');fittrough=read('TROUGH_NBR');ratio=read('WINDOW_END_RATIO');qa=read('QA_FLAGS')
    assert ok.sum()==773806 and has.sum()==472406 and pair.sum()==318525
    # Read all 5 science and count bands, keeping true NBR units.
    files=sorted(Path(a.cube).glob('M01_Phase13_Spectral_Cube_*.tif'));assert len(files)==7
    raw=np.full((5,26,H,W),ND,np.int16);observ=raw.copy();seen=[]
    for file in files:
        ds=gdal.Open(str(file));assert ds.GetGeoTransform()==GT and ds.GetSpatialRef().GetAuthorityCode(None)=='32650'
        bm={ds.GetRasterBand(j).GetDescription():j for j in range(1,ds.RasterCount+1)}
        for y in range(2000,2026):
            if f'Y{y}_NBR' not in bm:continue
            seen.append(y)
            for j,n in enumerate(IDX):
                raw[j,y-2000]=ds.GetRasterBand(bm[f'Y{y}_{n}']).ReadAsArray();observ[j,y-2000]=ds.GetRasterBand(bm[f'Y{y}_NOBS_{n}']).ReadAsArray()
    assert seen==list(range(2000,2026))
    lossd=[];recd=[];recentd=[];lossn=[];recn=[];recentn=[]
    stable=ok&~has; last_nbr=None;last_nbr_valid=None
    for j,n in enumerate(IDX):
        valid=(observ[j]>=3)&(raw[j]>=-10000)&(raw[j]<=(15000 if n=='EVI' else 10000))&ok
        ar=raw[j].astype(np.float32)/10000
        mn=np.min(np.where(valid,ar,np.inf),axis=0);mx=np.max(np.where(valid,ar,-np.inf),axis=0)
        stable &= (valid.sum(axis=0)>=20)&((mx-mn)<=RANGE[j])
        if n=='NBR':
            last_nbr=ar[-3:];last_nbr_valid=valid[-3:]
            continue
        sign=1 if n=='BSI' else -1
        delta,ns=compare(ar,valid,start,trough);lossd.append(sign*delta);lossn.append(ns)
        delta,ns=compare(ar,valid,trough,peak);recd.append(-sign*delta);recn.append(ns)
        delta,ns=compare(ar,valid,trough,np.full((H,W),2024,np.int32));recentd.append(-sign*delta);recentn.append(ns)
    lossd=np.stack(lossd);recd=np.stack(recd);recentd=np.stack(recentd)
    lossn=np.stack(lossn);recn=np.stack(recn);recentn=np.stack(recentn)
    # Endpoint persistence: all three years 2023-25 are Q3 valid NBR and >=50% of primary fitted loss regained.
    # Endpoint fitted ratio >=0.75; no later qualifying loss. Recent supporting evidence remains a separate gate.
    persist_nbr=pair&~later&(trough<=2022)&(ratio>=.75)&np.all(last_nbr_valid&(last_nbr>=fittrough+.5*mag),axis=0)
    del raw,observ
    checks=[]
    def check(n,error):checks.append(dict(check=n,error_count=int(error),status='PASS' if error==0 else 'FAIL'))
    def count(m):return int(np.count_nonzero(m))
    check('baseline input counts',0)
    check('loss delta absent outside loss candidates',count(np.isfinite(lossd)&~has))
    check('peak recovery delta absent outside paired candidates',count(np.isfinite(recd)&~pair))
    check('non-overlapping endpoint chronology',count(has&(trough<=start))+count(pair&(peak<=trough)))
    # Recent comparisons are only used for loss candidates; no reuse across disjoint temporal windows.
    scen={};vs={}
    for name,scale,minv in [('permissive',.75,2),('baseline',1.,3),('conservative',1.25,4)]:
        th=THRESH*scale
        lv,la,ly=votes(lossd,th,minv);rv,ra,ry=votes(recd,th,minv);cv,ca,cy=votes(recentd,th,minv)
        persist=persist_nbr&cy
        c=assign(ok,screen,has,pair,later,stable,la,ly,ra,ry,persist)
        # Conservative scenario explicitly marks missing fourth index as insufficient for its 4-vote criterion.
        if minv==4:c[ok&has&((la<4)|(ly&pair&~later&(ra<4)))]=8
        scen[name]=c;vs[name]=(lv,la,ly,rv,ra,ry,cv,ca,cy,persist)
        check(name+' complete class partition',count(ok&~np.isin(c,list(range(9))))+count(~ok&(c!=ND)))
        check(name+' corroborated classes imply NBR event and loss consensus',count(np.isin(c,[3,4,5,6,7])&~(has&ly&screen)))
        check(name+' rebound requires paired and gain consensus',count(np.isin(c,[5,6])&~(pair&ry&~later)))
        check(name+' persistent requires recent support',count((c==6)&~(persist&ry&ly)))
        check(name+' later loss class needs later NBR event',count((c==7)&~later))
    c=scen['baseline'];lv,la,ly,rv,ra,ry,cv,ca,cy,persist=vs['baseline']
    stable_class=(c==1);check('low variability class no qualifying loss',count(stable_class&has))
    same=(scen['permissive']==c)&(scen['conservative']==c)&ok
    # 8-neighbor connected patches per event class. <9 pixels flagged, not reassigned to stable.
    patch=np.zeros((H,W),np.int32);small=np.zeros((H,W),bool)
    for k in range(2,8):
        lab,n=label(c==k,structure=np.ones((3,3),int));sizes=np.bincount(lab.ravel());ix=c==k
        patch[ix]=sizes[lab[ix]];small|=ix&(patch<9)
    mmu=c.copy();mmu[small]=9
    check('MMU changes only small event patches',count((mmu!=c)!=small))
    check('MMU retained pixels >=9',count(np.isin(mmu,range(2,8))&(patch<9)))
    # Rasterize zones identical to previous phases.
    zds=ogr.Open(a.zones);lyr=zds.GetLayer();src=lyr.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    crs=d.GetSpatialRef();crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);tr=osr.CoordinateTransformation(src,crs);zones={}
    for z in lyr:
        geom=z.GetGeometryRef().Clone();geom.Transform(tr);vd=ogr.GetDriverByName('Memory').CreateDataSource('');vl=vd.CreateLayer('zone',crs,geom.GetGeometryType());f=ogr.Feature(vl.GetLayerDefn());f.SetGeometry(geom);vl.CreateFeature(f)
        rr=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);rr.SetGeoTransform(GT);rr.SetProjection(d.GetProjection());gdal.RasterizeLayer(rr,[1],vl,burn_values=[1]);zones[z['zone_id']]=rr.ReadAsArray().astype(bool)
    zones['SUPPORT']=ok
    rows=[];summary=[];cross=[];scens=[]
    for z,m in zones.items():
        den=count(m);h=m&has;pp=m&pair
        for mode,x in [('raw',c),('MMU9',mmu)]:
            for k,lab in CLASSES.items():
                q=count(m&(x==k));rows.append(dict(zone=z,mode=mode,code=k,class_name=lab,pixels=q,area_ha=q*.09,pct_zone=100*q/den))
            check(z+' '+mode+' class area closure',den-sum(count(m&(x==k)) for k in CLASSES))
        for name,cc in scen.items():
            for k in range(9):scens.append(dict(zone=z,scenario=name,code=k,class_name=CLASSES[k],pixels=count(m&(cc==k)),area_ha=count(m&(cc==k))*.09))
        for stage,dd,nn,mask in [('loss',lossd,lossn,h),('peak_rebound',recd,recn,pp),('recent_rebound',recentd,recentn,pp&(trough<=2022))]:
            for j,n in enumerate(SUPPORT_IDX):
                valid=mask&np.isfinite(dd[j]);cross.append(dict(zone=z,stage=stage,index=n,n_candidates=count(mask),n_available=count(valid),n_agree=count(valid&(dd[j]>=THRESH[j])),n_two_years_each_endpoint=count(valid&(nn[j]>=2)),median_oriented_change=float(np.median(dd[j][valid])) if valid.any() else None))
        summary.append(dict(zone=z,pixels=den,raw_loss_pixels=count(h),loss_consensus_pixels=count(h&ly&screen),loss_consensus_pct_of_loss=100*count(h&ly&screen)/max(count(h),1),raw_paired_pixels=count(pp),paired_consensus_pixels=count(m&np.isin(c,[5,6])),persistent_pixels=count(m&(c==6)),later_loss_pixels=count(m&(c==7)),insufficient_pixels=count(m&(c==8)),small_patch_pixels=count(m&small),same_class_all_scenarios_pixels=count(m&same),same_class_pct=100*count(m&same)/den,mmu_rebound_pixels=count(m&np.isin(mmu,[5,6])),mmu_persistent_pixels=count(m&(mmu==6))))
    # Raster: integer categorical fields are stored as integer-valued float32, deltas in NBR units.
    fields=[]
    def f(n,v,m=ok):fields.append((n,np.where(m,np.asarray(v,np.float32),np.float32(ND))))
    f('CLASS_RAW',c);f('CLASS_MMU9',mmu);f('CLASS_PERMISSIVE',scen['permissive']);f('CLASS_CONSERVATIVE',scen['conservative']);f('CLASS_AGREEMENT_ALL3',same);f('PATCH_SIZE_PIXELS',patch,np.isin(c,range(2,8)));f('SMALL_PATCH_FLAG',small);f('PHASE22_QA_FLAGS',qa);f('SCREEN_OK',screen)
    f('LOSS_VOTES',lv,has);f('LOSS_AVAILABLE',la,has);f('REBOUND_VOTES',rv,pair);f('REBOUND_AVAILABLE',ra,pair);f('RECENT_VOTES',cv,pair&(trough<=2022));f('RECENT_AVAILABLE',ca,pair&(trough<=2022));f('PERSIST_NBR_GATE',persist_nbr,pair)
    for stage,delta,nobs,mask in [('LOSS',lossd,lossn,has),('PEAK',recd,recn,pair),('RECENT',recentd,recentn,pair&(trough<=2022))]:
        for j,n in enumerate(SUPPORT_IDX):
            f(stage+'_ORIENTED_DELTA_'+n,delta[j],mask&np.isfinite(delta[j]))
            f(stage+'_MIN_VALID_YEARS_'+n,nobs[j],mask)
    fp=out/'multi_index_trajectories.tif';r=gdal.GetDriverByName('GTiff').Create(str(fp),W,H,len(fields),gdal.GDT_Float32,options=['TILED=YES','COMPRESS=DEFLATE','PREDICTOR=3','INTERLEAVE=BAND']);r.SetGeoTransform(GT);r.SetProjection(d.GetProjection())
    for j,(n,x) in enumerate(fields,1):
        b=r.GetRasterBand(j);b.SetDescription(n);b.SetNoDataValue(ND);b.WriteArray(x)
    r=None
    # Separate compact categorical map, with color table.
    rb=gdal.GetDriverByName('GTiff').Create(str(out/'trajectory_classes_mmu9.tif'),W,H,1,gdal.GDT_Byte,options=['TILED=YES','COMPRESS=DEFLATE']);rb.SetProjection(d.GetProjection());rb.SetGeoTransform(GT)
    b=rb.GetRasterBand(1);b.SetNoDataValue(255);b.SetDescription('CLASS_MMU9')
    colors=['#b8b3a9','#427b66','#dfb469','#bf654c','#e3a04e','#65a9aa','#227c80','#835f80','#687282','#c3a9d2'];ct=gdal.ColorTable()
    for k,col in enumerate(colors):ct.SetColorEntry(k,tuple(int(col[i:i+2],16) for i in [1,3,5])+(255,))
    ct.SetColorEntry(255,(0,0,0,0));b.SetRasterColorTable(ct);b.SetRasterColorInterpretation(gdal.GCI_PaletteIndex);b.WriteArray(np.where(ok,mmu,255).astype(np.uint8));rb=None
    save(out/'class_dictionary.csv',[dict(code=k,class_name=v,color=colors[k]) for k,v in CLASSES.items()]);save(out/'band_manifest.csv',[dict(band=i,name=n,nodata=ND) for i,(n,x) in enumerate(fields,1)])
    save(out/'class_area_by_zone.csv',rows);save(out/'scenario_class_area.csv',scens);save(out/'index_corroboration.csv',cross);save(out/'zone_summary.csv',summary)
    # Reopen all output bands and check outside support and exact categorical map.
    r=gdal.Open(str(fp));check('output grid and band count',int(r.GetGeoTransform()!=GT or r.RasterCount!=len(fields)))
    for i,(n,x) in enumerate(fields,1):
        b=r.GetRasterBand(i);v=b.ReadAsArray();check('raster roundtrip '+n,count(v!=x)+count(v[~ok]!=ND))
    rr=gdal.Open(str(out/'trajectory_classes_mmu9.tif'));check('categorical raster exact',count(rr.ReadAsArray()!=np.where(ok,mmu,255)))
    save(out/'checks.csv',checks);print(json.dumps(dict(checks=len(checks),failures=sum(i['status']=='FAIL' for i in checks),bands=len(fields),support=count(ok)),indent=2))
if __name__=='__main__':main()
