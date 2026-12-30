#!/usr/bin/env python3
"""Spatially diverse monitoring-cell allocation with explicit capacity and evidence constraints."""
import argparse,csv,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.ndimage import label
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csr_matrix, hstack, vstack, eye
from osgeo import gdal,ogr,osr
gdal.UseExceptions()
def write_csv(p,rows):
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def run(args):
    src=args.input;out=args.out;out.mkdir(exist_ok=True,parents=True)
    ds=gdal.Open(str(src/'monitoring_actions.tif'))
    gt=ds.GetGeoTransform();W,H=ds.RasterXSize,ds.RasterYSize
    b={ds.GetRasterBand(i).GetDescription():ds.GetRasterBand(i).ReadAsArray() for i in range(1,ds.RasterCount+1)}
    code=b['ACTION_CODE']; mask=(code>=1)&(code<=6); area=abs(gt[1]*gt[5])/10000
    assert np.all(code[~mask]==-9999)
    eligible=mask&(b['VALID_EARLY_YEARS']>=2)&(b['VALID_LATE_YEARS']>=2)
    d={t:eligible&(b['DELTA_NDVI']<=-t+1e-7)&(b['DELTA_NBR']<=-t+1e-7) for t in [.05,.10,.15]}
    assert np.array_equal(d[.1],code==1)
    with (src/'planning_grid_queue.csv').open() as f: grids=list(csv.DictReader(f))
    grids.sort(key=lambda x:x['cell_id']);n=len(grids)
    ix=np.full((H,W),-1,dtype=np.int32)
    for i,g in enumerate(grids):
        r,c=int(g['row']),int(g['col']);ix[r:r+20,c:c+20]=i
    assert np.all(ix[mask]>=0)
    counts={t:np.bincount(ix[v],minlength=n).astype(int) for t,v in d.items()}
    base=counts[.1];assert int(base.sum())==int((code==1).sum())
    assert np.allclose(base*area,[float(g['a1_ha']) for g in grids])
    raw,nraw=label(d[.1],structure=np.ones((3,3),np.uint8))
    sizes=np.bincount(raw.ravel());sizes[0]=0
    kept=np.flatnonzero(sizes>=args.min_pixels);kept=kept[np.lexsort((kept,-sizes[kept]))]
    m=len(kept);lookup=np.zeros(nraw+1,np.int32);lookup[kept]=np.arange(1,m+1)
    hot=lookup[raw];selected_pixels=hot>0
    pairs=np.bincount(ix[selected_pixels]*m+hot[selected_pixels]-1,minlength=n*m).reshape(n,m)
    incidence=(pairs>=args.min_overlap).astype(int)
    reachable=incidence.any(axis=0)
    assert np.array_equal(pairs.sum(axis=0),sizes[kept])
    candidate=np.flatnonzero(base>0);P=len(candidate)
    C=csr_matrix(incidence[candidate].T)
    row_choice=csr_matrix(np.r_[np.ones(P),np.zeros(m)][None,:])
    row_area=csr_matrix(np.r_[base[candidate],np.zeros(m)][None,:])
    row_repr=csr_matrix(np.r_[np.zeros(P),np.ones(m)][None,:])
    cover=hstack([-C,eye(m,format='csr')],format='csr')
    lim=Bounds(np.zeros(P+m),np.ones(P+m));integrality=np.ones(P+m)
    def ordered(t):
        return np.array(sorted(np.flatnonzero(counts[t]>0),key=lambda i:(-counts[t][i],-float(grids[i]['a2_ha']),-float(grids[i]['a3_ha']),grids[i]['cell_id'])),dtype=int)
    ranks={t:ordered(t) for t in d}
    def represented(ids):return incidence[ids].any(axis=0)
    def metrics(ids,K,strategy,detail=''):
        r=represented(ids);return dict(capacity=K,strategy=strategy,selected_cells=len(ids),decline_ha=round(base[ids].sum()*area,2),decline_pct_of_aoi_signal=round(100*base[ids].sum()/base.sum(),4),hotspots_represented=int(r.sum()),hotspots_represented_pct=round(100*r.sum()/m,4),historical_loss_ha=round(sum(float(grids[i]['a2_ha']) for i in ids),2),evidence_gap_ha=round(sum(float(grids[i]['a3_ha']) for i in ids),2),detail=detail)
    scenarios=[];solvers=[];sels={};stability=[];detailrows=[]
    for K in args.budgets:
        assert K<=P
        primary=ranks[.1][:K];sels[(K,'area_only')]=primary;maxpix=int(base[primary].sum());floor=math.ceil(args.retention*maxpix)
        A=vstack([row_choice,row_area,cover],format='csr')
        lo=np.r_[K,floor,np.full(m,-np.inf)];hi=np.r_[K,np.inf,np.zeros(m)]
        res=milp(np.r_[np.zeros(P),-np.ones(m)],integrality=integrality,bounds=lim,constraints=LinearConstraint(A,lo,hi),options={'time_limit':args.time_limit,'mip_rel_gap':0})
        if res.x is None: raise RuntimeError(f'No feasible solution for K={K}: {res.message}')
        cand=candidate[np.flatnonzero(res.x[:P]>.5)];best=int(represented(cand).sum())
        # With coverage fixed to first solve's incumbent, maximize decline hectares. 
        A2=vstack([A,row_repr],format='csr')
        res2=milp(np.r_[-base[candidate],np.zeros(m)],integrality=integrality,bounds=lim,constraints=LinearConstraint(A2,np.r_[lo,best],np.r_[hi,np.inf]),options={'time_limit':args.time_limit,'mip_rel_gap':0})
        if res2.x is not None:
            cand2=candidate[np.flatnonzero(res2.x[:P]>.5)]
            if len(cand2)==K and represented(cand2).sum()>=best and base[cand2].sum()>=floor:cand=cand2
        assert len(cand)==K and base[cand].sum()>=floor and represented(cand).sum()>=best
        sels[(K,'diversified')]=cand
        for strategy,ss in [('area_only',primary),('diversified',cand)]:
            row=metrics(ss,K,strategy,'Equal cell effort; not a routing model');row['area_retained_pct']=round(100*base[ss].sum()/maxpix,4);scenarios.append(row)
            for i in ss:
                detailrows.append(dict(capacity=K,strategy=strategy,cell_id=grids[i]['cell_id'],decline_ha=round(base[i]*area,2),decline_005_ha=round(counts[.05][i]*area,2),decline_015_ha=round(counts[.15][i]*area,2),hotspots_intersected=int(incidence[i].sum()),dominant_zone=grids[i]['dominant_zone']))
        solvers.append(dict(capacity=K,minimum_retention=args.retention,required_decline_pixels=floor,area_only_max_pixels=maxpix,stage1_status=int(res.status),stage1_message=res.message,stage1_gap=getattr(res,'mip_gap',None),stage1_hotspots=best,stage2_status=int(res2.status),stage2_message=res2.message,stage2_gap=getattr(res2,'mip_gap',None),final_hotspots=int(represented(cand).sum()),final_pixels=int(base[cand].sum())))
        for t in [.05,.15]:
            alt=ranks[t][:K];a,bset=set(primary),set(alt);inter=len(a&bset);base_alt=counts[t][primary].sum();best_alt=counts[t][alt].sum()
            stability.append(dict(capacity=K,threshold=t,baseline_overlap_cells=inter,jaccard=round(inter/len(a|bset),6),baseline_area_under_alt_ha=round(base_alt*area,2),alt_optimal_area_ha=round(best_alt*area,2),baseline_retained_alt_pct=round(100*base_alt/best_alt,4),diversified_area_under_alt_ha=round(counts[t][cand].sum()*area,2),diversified_pct_of_alt_optimal=round(100*counts[t][cand].sum()/best_alt,4)))
        print('K',K,'base',metrics(primary,K,'area_only'),'balanced',metrics(cand,K,'diversified'),'solver',res.status,res2.status,flush=True)
    hrows=[]
    for j,orig in enumerate(kept):
        row=dict(hotspot_id=j+1,pixels=int(sizes[orig]),area_ha=round(sizes[orig]*area,2),overlap_qualified_cells=int(incidence[:,j].sum()),reachable=bool(reachable[j]))
        for (K,st),sel in sels.items():row[f'k{K}_{st}']=bool(represented(sel)[j])
        hrows.append(row)
    write_csv(out/'hotspot_inventory.csv',hrows);write_csv(out/'capacity_scenarios.csv',scenarios);write_csv(out/'scenario_selected_cells.csv',detailrows);write_csv(out/'solver_audit.csv',solvers);write_csv(out/'threshold_rank_stability.csv',stability)
    g_rows=[]
    for i,g in enumerate(grids):
        row=dict(cell_id=g['cell_id'],row=int(g['row']),col=int(g['col']),coverage_ha=float(g['coverage_ha']),dominant_zone=g['dominant_zone'],decline_005_ha=round(counts[.05][i]*area,2),decline_010_ha=round(base[i]*area,2),decline_015_ha=round(counts[.15][i]*area,2),hotspots_intersected=int(incidence[i].sum()))
        for (K,st),sel in sels.items():row[f'k{K}_{st}']=int(i in sel)
        g_rows.append(row)
    write_csv(out/'grid_selection_matrix.csv',g_rows)
    tif=gdal.GetDriverByName('GTiff').Create(str(out/'decline_hotspots.tif'),W,H,1,gdal.GDT_Int32,options=['TILED=YES','COMPRESS=DEFLATE']);tif.SetGeoTransform(gt);tif.SetProjection(ds.GetProjection());tb=tif.GetRasterBand(1);tb.SetNoDataValue(-9999);tb.SetDescription('HOTSPOT_ID');tb.WriteArray(np.where(mask,hot,-9999));tif.FlushCache();tif=None
    # Raster-derived polygons and selection grid, both in the original CRS.
    gp=out/'spatial_selection.gpkg'
    if gp.exists():gp.unlink()
    srs=osr.SpatialReference();srs.ImportFromWkt(ds.GetProjection())
    gds=ogr.GetDriverByName('GPKG').CreateDataSource(str(gp))
    gl=gds.CreateLayer('monitoring_grid',srs,ogr.wkbPolygon)
    for k,v in g_rows[0].items():gl.CreateField(ogr.FieldDefn(k,ogr.OFTString if isinstance(v,str) else ogr.OFTInteger if isinstance(v,int) else ogr.OFTReal))
    gl.StartTransaction()
    for rec in g_rows:
        f=ogr.Feature(gl.GetLayerDefn())
        for k,v in rec.items():f.SetField(k,v)
        c,r=rec['col'],rec['row'];x0=gt[0]+c*gt[1];x1=gt[0]+min(c+20,W)*gt[1];y0=gt[3]+r*gt[5];y1=gt[3]+min(r+20,H)*gt[5]
        ring=ogr.Geometry(ogr.wkbLinearRing)
        for x,y in [(x0,y0),(x1,y0),(x1,y1),(x0,y1),(x0,y0)]:ring.AddPoint_2D(x,y)
        poly=ogr.Geometry(ogr.wkbPolygon);poly.AddGeometry(ring);f.SetGeometry(poly);gl.CreateFeature(f)
    gl.CommitTransaction()
    hl=gds.CreateLayer('decline_hotspots',srs,ogr.wkbMultiPolygon)
    hl.CreateField(ogr.FieldDefn('hotspot_id',ogr.OFTInteger))
    hl.CreateField(ogr.FieldDefn('area_ha',ogr.OFTReal))
    mr=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);mr.SetGeoTransform(gt);mr.SetProjection(ds.GetProjection());mr.GetRasterBand(1).WriteArray(selected_pixels.astype(np.uint8))
    hd=gdal.Open(str(out/'decline_hotspots.tif'))
    # Polygonize 4-connected subparts then group by the original 8-connected ID.
    # This avoids invalid self-touching polygon rings while keeping the raster definition.
    tmp=ogr.GetDriverByName('Memory').CreateDataSource('');tl=tmp.CreateLayer('parts',srs,ogr.wkbPolygon)
    tl.CreateField(ogr.FieldDefn('hotspot_id',ogr.OFTInteger))
    gdal.Polygonize(hd.GetRasterBand(1),mr.GetRasterBand(1),tl,0,[])
    multis={i:ogr.Geometry(ogr.wkbMultiPolygon) for i in range(1,m+1)}
    def add_polys(dst,g):
        if g.GetGeometryName()=='POLYGON':dst.AddGeometry(g)
        elif g.GetGeometryName() in ['MULTIPOLYGON','GEOMETRYCOLLECTION']:
            for part in g:add_polys(dst,part)
    for f in tl:
        geom=f.GetGeometryRef();add_polys(multis[f['hotspot_id']],geom.MakeValid())
    hl.StartTransaction()
    for j,g in multis.items():
        if not g.IsValid():
            repaired=ogr.Geometry(ogr.wkbMultiPolygon);add_polys(repaired,g.MakeValid());g=repaired
        assert g.IsValid()
        assert abs(g.GetArea()/10000-hrows[j-1]['area_ha'])<.001
        f=ogr.Feature(hl.GetLayerDefn());f.SetField('hotspot_id',j);f.SetField('area_ha',hrows[j-1]['area_ha']);f.SetGeometry(g);hl.CreateFeature(f)
    hl.CommitTransaction();assert hl.GetFeatureCount()==m
    gds=None
    manifest=dict(grid_cells=n,candidate_cells=P,decline_pixels=int(base.sum()),raw_components=nraw,hotspot_minimum_pixels=args.min_pixels,hotspot_count=m,retained_hotspot_area_ha=round(sizes[kept].sum()*area,2),reachable_hotspots=int(reachable.sum()),overlap_minimum_pixels=args.min_overlap,capacity_budgets=args.budgets,area_retention=args.retention,vector_geometry_valid=True,vector_raster_area_closure=True,all_stage1_optimal=all(s['stage1_status']==0 for s in solvers),all_stage2_optimal=all(s['stage2_status']==0 for s in solvers),hotspot_sensitivity=[dict(min_pixels=k,hotspot_count=int((sizes>=k).sum()),ha=round(sizes[sizes>=k].sum()*area,2)) for k in [4,9,25,40,100]])
    (out/'run_manifest.json').write_text(json.dumps(manifest,indent=2));print(json.dumps(manifest,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--min-pixels',type=int,default=25);p.add_argument('--min-overlap',type=int,default=9);p.add_argument('--retention',type=float,default=.9);p.add_argument('--budgets',nargs='+',type=int,default=[25,50,100]);p.add_argument('--time-limit',type=float,default=20);run(p.parse_args())
