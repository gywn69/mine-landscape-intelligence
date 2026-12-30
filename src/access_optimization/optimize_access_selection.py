#!/usr/bin/env python3
"""Access-aware monitoring: historic terrain/road proximity screening; NOT field safety or routing."""
from pathlib import Path
import argparse,csv,json,math
import numpy as np
from scipy.ndimage import correlate,distance_transform_edt
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csr_matrix,hstack,vstack,eye
from osgeo import gdal,ogr,osr
gdal.UseExceptions()
ND=-9999.
SCENARIOS={'strict':(10.,500.),'central':(15.,1000.),'broad':(25.,2000.)}
def write(p,rows):
    with p.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def main(a):
    out=a.out;out.mkdir(parents=True,exist_ok=True)
    d=gdal.Open(str(a.phase4/'monitoring_actions.tif'));gt=d.GetGeoTransform();W,H=d.RasterXSize,d.RasterYSize
    srs=osr.SpatialReference(wkt=d.GetProjection())
    t=gdal.Open(str(a.terrain));tgt=t.GetGeoTransform();tsrs=osr.SpatialReference(wkt=t.GetProjection())
    assert srs.IsSame(tsrs) and srs.GetAuthorityCode(None)=='32650'
    assert t.RasterCount==6 and np.allclose(tgt[1:3],gt[1:3]) and np.allclose(tgt[4:],gt[4:])
    offx=int(round((gt[0]-tgt[0])/gt[1]));offy=int(round((gt[3]-tgt[3])/gt[5]))
    assert np.allclose([tgt[0]+offx*gt[1],tgt[3]+offy*gt[5]],[gt[0],gt[3]])
    assert offx>=200 and offy>=200 and t.RasterXSize-offx-W>=200 and t.RasterYSize-offy-H>=200
    names=['ELEVATION_M','HEIGHT_ERROR_M','EDIT_MASK','FILL_MASK','WATER_MASK','ROAD_MASK']
    assert [t.GetRasterBand(i).GetDescription() for i in range(1,7)]==names
    arr={n:t.GetRasterBand(i).ReadAsArray().astype(np.float32) for i,n in enumerate(names,1)}
    for i,n in enumerate(names,1):
        nd=t.GetRasterBand(i).GetNoDataValue()
        arr[n]=np.where(np.isfinite(arr[n])&(arr[n]!=nd),arr[n],np.nan)
    elevation=arr['ELEVATION_M'];road=arr['ROAD_MASK'];wb=arr['WATER_MASK']
    assert np.isfinite(road).all() and set(np.unique(road))=={0,1}
    assert np.isfinite(wb).all() and set(np.unique(wb)).issubset({0,1,2,3})
    # Horn 3x3 gradient in x and y, slope in degrees, no interpolation between grids.
    v=np.isfinite(elevation);e=np.where(v,elevation,0.)
    gx=correlate(e,np.array([[-1,0,1],[-2,0,2],[-1,0,1]],dtype=np.float32),mode='constant',cval=0)/240
    gy=correlate(e,np.array([[-1,-2,-1],[0,0,0],[1,2,1]],dtype=np.float32),mode='constant',cval=0)/240
    slope=np.where(correlate(v.astype(np.int16),np.ones((3,3),np.int16),mode='constant',cval=0)==9,np.degrees(np.arctan(np.hypot(gx,gy))),np.nan)
    # Nearest rasterized mapped road, center-to-center, cap >6 km due to finite buffer.
    dist=np.minimum(distance_transform_edt(road!=1,sampling=(30,30)),6000).astype(np.float32)
    win=np.s_[offy:offy+H,offx:offx+W]
    elev=elevation[win];sl=slope[win];rd=dist[win];water=wb[win];hem=arr['HEIGHT_ERROR_M'][win];edit=arr['EDIT_MASK'][win]
    code=d.GetRasterBand(1).ReadAsArray();mask=(code>=1)&(code<=6);decline=code==1;area=.09
    hds=gdal.Open(str(a.phase42/'decline_hotspots.tif'))
    assert (hds.RasterXSize,hds.RasterYSize)==(W,H) and hds.GetGeoTransform()==gt
    hot=hds.GetRasterBand(1).ReadAsArray();m=int(hot.max());assert m==179 and np.all(decline[hot>0])
    grids=read(a.phase42/'grid_selection_matrix.csv');grids.sort(key=lambda r:r['cell_id']);n=len(grids)
    ix=np.full((H,W),-1,np.int32)
    for i,g in enumerate(grids):
        r,c=int(g['row']),int(g['col']);ix[r:r+20,c:c+20]=i
    assert np.all(ix[mask]>=0)
    full=np.bincount(ix[decline],minlength=n);assert full.sum()==93347
    valid=mask&np.isfinite(sl)&np.isfinite(rd)&np.isfinite(water)
    accessible={key:valid&(water==0)&(sl<=sv)&(rd<=dv) for key,(sv,dv) in SCENARIOS.items()}
    assert np.all(~accessible['strict']|accessible['central']) and np.all(~accessible['central']|accessible['broad'])
    a_count={};h_inc={};sens=[];cap=[];solv=[];selections=[];gridout=[]
    for key,(sv,dv) in SCENARIOS.items():
        eligible=decline&accessible[key]
        av=np.bincount(ix[eligible],minlength=n).astype(int);a_count[key]=av
        hs=eligible&(hot>0)
        pairs=np.bincount(ix[hs]*m+hot[hs]-1,minlength=n*m).reshape(n,m)
        inc=(pairs>=9).astype(int);h_inc[key]=inc
        reachable=inc.any(axis=0)
        cand=np.flatnonzero(av>0);P=len(cand)
        sens.append(dict(scenario=key,max_slope_deg=sv,max_road_distance_m=dv,aoi_proxy_ha=round(accessible[key].sum()*area,2),decline_proxy_ha=round(av.sum()*area,2),decline_proxy_pct=round(100*av.sum()/full.sum(),4),candidate_cells=P,reachable_hotspots=int(reachable.sum())))
        if not P:continue
        ranked=np.array(sorted(cand,key=lambda i:(-av[i],-full[i],grids[i]['cell_id'])),dtype=int)
        C=csr_matrix(inc[cand].T);cover=hstack([-C,eye(m,format='csr')],format='csr')
        row_choice=csr_matrix(np.r_[np.ones(P),np.zeros(m)][None,:])
        row_area=csr_matrix(np.r_[av[cand],np.zeros(m)][None,:])
        row_repr=csr_matrix(np.r_[np.zeros(P),np.ones(m)][None,:])
        bounds=Bounds(np.zeros(P+m),np.ones(P+m));integrality=np.ones(P+m)
        for K in [25,50,100]:
            k=min(K,P);areaids=ranked[:k];opt=int(av[areaids].sum());floor=math.ceil(.9*opt)
            A=vstack([row_choice,row_area,cover],format='csr');lo=np.r_[k,floor,np.full(m,-np.inf)];hi=np.r_[k,np.inf,np.zeros(m)]
            res=milp(np.r_[np.zeros(P),-np.ones(m)],integrality=integrality,bounds=bounds,constraints=LinearConstraint(A,lo,hi),options={'time_limit':20,'mip_rel_gap':0})
            assert res.x is not None
            sel=cand[res.x[:P]>.5];count=int(inc[sel].any(axis=0).sum())
            res2=milp(np.r_[-av[cand],np.zeros(m)],integrality=integrality,bounds=bounds,constraints=LinearConstraint(vstack([A,row_repr],format='csr'),np.r_[lo,count],np.r_[hi,np.inf]),options={'time_limit':20,'mip_rel_gap':0})
            if res2.x is not None:
                ss=cand[res2.x[:P]>.5]
                if len(ss)==k and av[ss].sum()>=floor and inc[ss].any(axis=0).sum()>=count:sel=ss
            assert len(sel)==k and av[sel].sum()>=floor and inc[sel].any(axis=0).sum()>=count
            solv.append(dict(scenario=key,capacity=K,actual_capacity=k,stage1_status=int(res.status),stage1_gap=res.mip_gap,stage2_status=int(res2.status),stage2_gap=getattr(res2,'mip_gap',None),required_proxy_pixels=floor,selected_proxy_pixels=int(av[sel].sum()),hotspots=int(inc[sel].any(axis=0).sum())))
            priorarea=np.array([i for i,g in enumerate(grids) if int(g[f'k{K}_area_only'])])
            priordiverse=np.array([i for i,g in enumerate(grids) if int(g[f'k{K}_diversified'])])
            for strategy,ids in [('phase42_area',priorarea),('phase42_diversified',priordiverse),('access_area',areaids),('access_diversified',sel)]:
                vals=av[ids];rep=int(inc[ids].any(axis=0).sum())
                cap.append(dict(scenario=key,capacity=K,strategy=strategy,selected_cells=len(ids),cells_with_proxy_decline=int((vals>0).sum()),full_decline_ha=round(full[ids].sum()*area,2),proxy_decline_ha=round(vals.sum()*area,2),proxy_area_retained_pct=round(100*vals.sum()/opt,4),represented_hotspots=rep,reachable_hotspots=int(reachable.sum())))
                for i in ids:selections.append(dict(scenario=key,capacity=K,strategy=strategy,cell_id=grids[i]['cell_id'],proxy_decline_ha=round(av[i]*area,2),full_decline_ha=round(full[i]*area,2),qualified_hotspots=int(inc[i].sum())))
    write(out/'access_sensitivity.csv',sens);write(out/'capacity_comparison.csv',cap);write(out/'solver_audit.csv',solv);write(out/'selected_cells.csv',selections)
    chosen={(r['scenario'],r['capacity'],r['strategy'],r['cell_id']) for r in selections}
    for i,g in enumerate(grids):
        row=dict(cell_id=g['cell_id'],row=int(g['row']),col=int(g['col']),dominant_zone=g['dominant_zone'],coverage_ha=float(g['coverage_ha']),decline_ha=round(full[i]*area,2))
        for key in SCENARIOS:row[f'{key}_proxy_ha']=round(a_count[key][i]*area,2)
        for k in [25,50,100]:
            for st in ['access_area','access_diversified','phase42_area','phase42_diversified']:
                row[f'k{k}_{st}']=int(('central',k,st,g['cell_id']) in chosen)
        gridout.append(row)
    write(out/'grid_access_matrix.csv',gridout)
    fields={'ELEVATION_M':elev,'SLOPE_DEG':sl,'ROAD_DISTANCE_CAPPED_M':rd,'WATER_MASK':water,'HEIGHT_ERROR_M':hem,'EDIT_MASK':edit,'ROAD_MASK':road[win],'STRICT_PROXY':accessible['strict'],'CENTRAL_PROXY':accessible['central'],'BROAD_PROXY':accessible['broad'],'RECENT_DECLINE':decline,'HOTSPOT_ID':hot}
    tif=out/'access_proxy.tif'
    dst=gdal.GetDriverByName('GTiff').Create(str(tif),W,H,len(fields),gdal.GDT_Float32,options=['TILED=YES','COMPRESS=DEFLATE','PREDICTOR=3'])
    dst.SetGeoTransform(gt);dst.SetProjection(d.GetProjection())
    for i,(name,val) in enumerate(fields.items(),1):
        b=dst.GetRasterBand(i);b.SetNoDataValue(ND);b.SetDescription(name);b.WriteArray(np.where(mask&np.isfinite(val),np.asarray(val,np.float32),np.float32(ND)))
    dst=None
    # Vector output mirrors existing nominal planning rectangles.
    gp=out/'access_selection.gpkg'
    if gp.exists():gp.unlink()
    vds=ogr.GetDriverByName('GPKG').CreateDataSource(str(gp));ly=vds.CreateLayer('monitoring_grid',srs,ogr.wkbPolygon)
    for k,val in gridout[0].items():ly.CreateField(ogr.FieldDefn(k,ogr.OFTString if isinstance(val,str) else ogr.OFTInteger if isinstance(val,int) else ogr.OFTReal))
    ly.StartTransaction()
    for g in gridout:
        feature=ogr.Feature(ly.GetLayerDefn())
        for k,val in g.items():feature.SetField(k,val)
        r,c=g['row'],g['col'];x0=gt[0]+c*30;x1=gt[0]+min(c+20,W)*30;y0=gt[3]-r*30;y1=gt[3]-min(r+20,H)*30
        ring=ogr.Geometry(ogr.wkbLinearRing)
        for x,y in [(x0,y0),(x1,y0),(x1,y1),(x0,y1),(x0,y0)]:ring.AddPoint_2D(x,y)
        poly=ogr.Geometry(ogr.wkbPolygon);poly.AddGeometry(ring);assert poly.IsValid();feature.SetGeometry(poly);ly.CreateFeature(feature)
    ly.CommitTransaction();assert ly.GetFeatureCount()==n;vds=None
    d2=gdal.Open(str(tif));nodata_ok=all(np.all(d2.GetRasterBand(i).ReadAsArray()[~mask]==ND) for i in range(1,len(fields)+1));assert nodata_ok
    qa={'alignment_exact':True,'input_width':t.RasterXSize,'input_height':t.RasterYSize,'input_road_pixels':int((road==1).sum()),'aoi_pixels':int(mask.sum()),'aoi_road_pixels':int((mask&(road[win]==1)).sum()),'decline_pixels':int(decline.sum()),'valid_terrain_proxy_pixels':int(valid.sum()),'decline_historical_water_pixels':int((decline&(water>0)).sum()),'decline_missing_height_error_pixels':int((decline&~np.isfinite(hem)).sum()),'decline_edited_pixels':int((decline&(edit!=1)).sum()),'grid_count':n,'hotspot_count':m,'slope_min_max_deg':[float(np.nanmin(sl[mask])),float(np.nanmax(sl[mask]))],'road_dist_capped_pct':float(100*(mask&(rd>=6000)).sum()/mask.sum()),'scenario_nested':True,'raster_nodata_roundtrip':bool(nodata_ok),'all_stage1_optimal':all(r['stage1_status']==0 for r in solv),'all_stage2_optimal':all(r['stage2_status']==0 for r in solv),'all_retention_constraints':all(r['selected_proxy_pixels']>=r['required_proxy_pixels'] for r in solv)}
    (out/'run_manifest.json').write_text(json.dumps(qa,indent=2));print(json.dumps(qa,indent=2));print(sens)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--terrain',required=True,type=Path);p.add_argument('--monitoring','--phase4',dest='phase4',required=True,type=Path);p.add_argument('--spatial','--phase42',dest='phase42',required=True,type=Path);p.add_argument('--out',required=True,type=Path);main(p.parse_args())
