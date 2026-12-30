#!/usr/bin/env python3
"""Audit Q1/Q3/Q5 LandTrendr tiles and propagate observation threshold sensitivity.
Usage: python assess_uncertainty.py --q3 DIR --alternatives DIR --cube DIR --pilot FILE --zones GEOJSON --out DIR
Requires GDAL, NumPy, SciPy. Common Q3 corroboration and comparable screen across fits."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from osgeo import gdal,ogr,osr
from scipy.ndimage import label
gdal.UseExceptions()
ND=-32768; H,W=996,995; GT=(538980.,30.,0.,84420.,0.,-30.)
IDS=['NBR','NDVI','NDMI','BSI','EVI']; TH=np.array([.10,.08,.08,.08],np.float32); RANGE=[.25,.25,.20,.20,.25]
NAMES=['AOI_SUPPORT','VALID_YEARS_GE1','VALID_YEARS_GE3','VALID_YEARS_GE5','FIT_OK','N_VERT','RMSE_X10000']+[f'VYEAR_{j}' for j in range(1,8)]+[f'VNBR_{j}' for j in range(1,8)]
def count(x):return int(np.count_nonzero(x))
def save(p,rows):
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def pick(a,i):return np.take_along_axis(a,np.clip(i,0,a.shape[0]-1)[None],axis=0)[0]
def event(yy,nn,nv,ok):
 diff=nn[1:]-nn[:-1];active=np.arange(1,7)[:,None,None]<nv[None];down=active&(diff<0)&ok
 mags=np.zeros_like(diff);ends=np.zeros_like(diff,dtype=np.int8)
 for j in range(6):
  cont=down[j]&(~down[j-1] if j else True)
  for k in range(j,6):
   cont &= down[k];mags[j]+=np.where(cont,-diff[k],0);ends[j]=np.where(cont,k+1,ends[j])
 qual=(mags>=1500)&ok;has=qual.any(axis=0);ix=np.argmax(np.where(qual,mags,-1),axis=0)
 end=pick(ends,ix);start=pick(yy,ix);trough=pick(yy,end);mag=pick(mags,ix);trough_val=pick(nn,end)
 nex=np.full((H,W),7,np.int8);later=np.zeros((H,W),bool)
 for j in range(6):
  later|=qual[j]&(j>=end);nex=np.where(qual[j]&(j>=end)&(j<nex),j,nex)
 limit=np.where(nex<7,nex,nv-1);follow=has&(limit>end);best=np.full((H,W),-1000000,np.int32);peak_i=np.zeros((H,W),np.int8)
 for j in range(7):
  better=has&(j>=end)&(j<=limit)&(j<nv)&(nn[j]>best);best=np.where(better,nn[j],best);peak_i=np.where(better,j,peak_i)
 gain=np.maximum(0,pick(nn,peak_i)-trough_val);peak=pick(yy,peak_i);pair=follow&(gain>=1000)
 ratio=np.divide(pick(nn,limit)-trough_val,mag,out=np.zeros((H,W),float),where=has&(mag>0))
 return dict(has=has,start=start,trough=trough,mag=mag,pair=pair,peak=peak,gain=gain,later=later,ratio=ratio,trough_val=trough_val)
def estimate(ar,valid,center,lo,hi):
 rows=[]
 for k in [-1,0,1]:
  y=center+k;ix=np.clip(y-2000,0,25);good=pick(valid,ix)&(y>=lo)&(y<=hi)&(y>=2000)&(y<=2025)&(center>=2000)&(center<=2025)
  rows.append(np.where(good,pick(ar,ix),np.inf))
 arr=np.sort(np.stack(rows),axis=0);n=np.isfinite(arr).sum(axis=0);out=np.full(center.shape,np.nan,np.float32)
 for j in [1,2,3]:
  m=n==j;out[m]=(arr[(j-1)//2][m]+arr[j//2][m])/2
 return out,n
def compare(ar,valid,start,end):
 mid=(start+end)//2;v0,n0=estimate(ar,valid,start,2000,mid);v1,n1=estimate(ar,valid,end,mid+1,2025)
 good=(start>=2000)&(end>start)&(end<=2025)&(n0>0)&(n1>0)
 return np.where(good,v1-v0,np.nan)
def votes(d):
 available=np.isfinite(d).sum(axis=0);p=np.isfinite(d)&(d>=TH[:,None,None])
 return available,(p.sum(axis=0)>=3)&(p[0]|p[3])&(p[1]|p[2])&(available>=3)
def classify(e,raw,v3,screen,ok,stable):
 has=e['has'];pair=e['pair'];later=e['later'];start=np.where(has,e['start'],ND);trough=np.where(has,e['trough'],ND);peak=np.where(pair,e['peak'],ND)
 ld=[];rd=[];cd=[]
 for j,n in enumerate(IDS[1:],1):
  ar=raw[j].astype(np.float32)/10000;valid=v3[j];sign=1 if n=='BSI' else -1
  ld.append(sign*compare(ar,valid,start,trough));rd.append(-sign*compare(ar,valid,trough,peak));cd.append(-sign*compare(ar,valid,trough,np.full((H,W),2024,np.int32)))
 la,ly=votes(np.stack(ld));ra,ry=votes(np.stack(rd));ca,cy=votes(np.stack(cd))
 # Match Phase 2.3 baseline precision (float32 event metrics).
 tr=e['trough_val'].astype(np.float32)/10000;mag=e['mag'].astype(np.float32)/10000
 pn=pair&~later&(trough<=2022)&(e['ratio'].astype(np.float32)>=.75)&np.all(v3[0,-3:]&(raw[0,-3:].astype(np.float32)/10000>=tr+.5*mag),axis=0)
 persistent=pn&cy
 c=np.full((H,W),ND,np.int16);c[ok]=0;c[ok&stable&~has]=1;c[ok&has]=2;c[ok&has&ly&~pair]=3;c[ok&has&ly&pair]=4;c[ok&has&ly&pair&ry]=5;c[ok&has&ly&pair&ry&persistent]=6;c[ok&has&ly&later]=7
 uncertain=ok&(~screen|(has&(la<3))|(has&ly&pair&~later&(ra<3)));c[uncertain]=8
 small=np.zeros((H,W),bool)
 for k in range(2,8):
  lab,n=label(c==k,structure=np.ones((3,3),int));sz=np.bincount(lab.ravel());small|=(c==k)&(sz[lab]<9)
 mmu=c.copy();mmu[small]=9
 return c,mmu

def main():
 p=argparse.ArgumentParser()
 for k in ['q3','alternatives','cube','pilot','zones','out']:p.add_argument('--'+k,required=True)
 a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True);checks=[]
 def check(n,v):checks.append(dict(check=n,error_count=int(v),status='PASS' if v==0 else 'FAIL'))
 pd=gdal.Open(a.pilot);pb=next(pd.GetRasterBand(i) for i in range(1,pd.RasterCount+1) if pd.GetRasterBand(i).GetDescription()=='NOBS_COMMON');support=pb.ReadAsArray()!=ND
 raw=np.full((5,26,H,W),ND,np.int16);obs=raw.copy();seen=[]
 for f in sorted(Path(a.cube).glob('M01_Phase13_Spectral_Cube_*.tif')):
  d=gdal.Open(str(f));assert d.GetGeoTransform()==GT;bm={d.GetRasterBand(i).GetDescription():i for i in range(1,d.RasterCount+1)}
  for y in range(2000,2026):
   if f'Y{y}_NBR' not in bm:continue
   seen.append(y)
   for j,n in enumerate(IDS):raw[j,y-2000]=d.GetRasterBand(bm[f'Y{y}_{n}']).ReadAsArray();obs[j,y-2000]=d.GetRasterBand(bm[f'Y{y}_NOBS_{n}']).ReadAsArray()
 assert seen==list(range(2000,2026))
 valid=(raw>=-10000)&(raw<=np.array([10000,10000,10000,10000,15000])[:,None,None,None])&support
 v3=valid&(obs>=3);stable=support.copy()
 for j in range(5):
  ar=raw[j].astype(np.float32)/10000;v=v3[j]
  stable&=(v.sum(axis=0)>=20)&((np.max(np.where(v,ar,-np.inf),axis=0)-np.min(np.where(v,ar,np.inf),axis=0))<=RANGE[j])
 vcounts={q:(valid[0]&(obs[0]>=q)).sum(axis=0) for q in [1,3,5]}
 # Center-in-polygon masks independent from model support.
 zds=ogr.Open(a.zones);zl=zds.GetLayer();src=zl.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);crs=pd.GetSpatialRef();crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);tr=osr.CoordinateTransformation(src,crs);zones={}
 for f in zl:
  geom=f.GetGeometryRef().Clone();geom.Transform(tr);vd=ogr.GetDriverByName('Memory').CreateDataSource('');vl=vd.CreateLayer('zone',crs,geom.GetGeometryType());ft=ogr.Feature(vl.GetLayerDefn());ft.SetGeometry(geom);vl.CreateFeature(ft)
  rr=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);rr.SetGeoTransform(GT);rr.SetProjection(pd.GetProjection());gdal.RasterizeLayer(rr,[1],vl,burn_values=[1]);zones[f['zone_id']]=rr.ReadAsArray().astype(bool)
 zones['SUPPORT']=support
 results={};tile_rows=[];summary=[];class_rows=[]
 for q in [1,3,5]:
  cube=np.full((21,H,W),ND,np.int32);occ=np.zeros((H,W),np.uint8)
  for t,(x,y,w,h) in {'NW':(0,0,498,498),'NE':(498,0,497,498),'SW':(0,498,498,498),'SE':(498,498,497,498)}.items():
   f=Path(a.q3 if q==3 else a.alternatives)/f'M01_Phase{21 if q==3 else 31}_LT_NBR_Q{q}_{t}.tif';d=gdal.Open(str(f))
   check(f'Q{q} {t} dimensions and grid',int((d.RasterXSize,d.RasterYSize,d.RasterCount)!=(w,h,21) or d.GetGeoTransform()!=(GT[0]+30*x,30.,0.,GT[3]-30*y,0.,-30.) or d.GetSpatialRef().GetAuthorityCode(None)!='32650'))
   for i,n in enumerate(NAMES,1):
    b=d.GetRasterBand(i);check(f'Q{q} {t} {n} schema',int(b.GetDescription()!=n or b.GetNoDataValue()!=ND or b.DataType!=gdal.GDT_Int32))
   c=d.ReadAsArray();cube[:,y:y+h,x:x+w]=c;occ[y:y+h,x:x+w]+=1;tile_rows.append(dict(q=q,tile=t,support_pixels=count(c[0]==1),fit_pixels=count(c[4]==1)))
  ok=cube[4]==1;nv=cube[5];yy=cube[7:14];nn=cube[14:21];v=valid[0]&(obs[0]>=q)
  check(f'Q{q} occupancy',count(occ!=1));check(f'Q{q} support',count((cube[0]==1)!=support));check(f'Q{q} fit domain',count(ok&~support)+count(support&~np.isin(cube[4],[0,1])))
  check(f'Q{q} exterior nodata',count(cube[:,~support]!=ND))
  for j,t in enumerate([1,3,5],1):check(f'Q{q} valid year count GE{t}',count(support&(cube[j]!=vcounts[t])))
  check(f'Q{q} fit eligibility',count(ok&(vcounts[q]<6)));check(f'Q{q} vertex count domain',count(ok&((nv<2)|(nv>7))))
  check(f'Q{q} first vertex',count(ok&(yy[0]!=(2000+np.argmax(v,axis=0)))));check(f'Q{q} last vertex',count(ok&(pick(yy,nv-1)!=(2025-np.argmax(v[::-1],axis=0)))))
  check(f'Q{q} RMSE valid',count(ok&(cube[6]<0)))
  active=(np.arange(7)[:,None,None]<nv[None])&ok;phys=(active&((nn<-10000)|(nn>10000))).any(axis=0)
  for j in range(7):
   m=active[j];check(f'Q{q} vertex {j+1} active validity',count(m&((yy[j]<2000)|(yy[j]>2025)|(nn[j]==ND)|~pick(v,yy[j]-2000))))
   check(f'Q{q} vertex {j+1} padded nodata',count(~m&((yy[j]!=ND)|(nn[j]!=ND))))
   if j:check(f'Q{q} vertex {j+1} chronological',count(m&(yy[j]<=yy[j-1])))
  # Compare all models using Q3 observed dates inside each fit's temporal span.
  # Own-training residual additionally reported. Store fit predictions for exact common-year audit.
  ss=np.zeros((H,W),float);n=np.zeros((H,W),np.int16);ownss=ss.copy();ownn=n.copy();preds=np.full((26,H,W),np.nan,np.float32)
  for y in range(2000,2026):
   pred=preds[y-2000]
   for j in range(6):
    m=ok&(nv>j+1)&(yy[j]<=y)&(yy[j+1]>=y);pred[m]=nn[j][m]+(nn[j+1][m]-nn[j][m])*(y-yy[j][m])/(yy[j+1][m]-yy[j][m])
   m=ok&v3[0,y-2000]&np.isfinite(pred);ss[m]+=(pred[m]-raw[0,y-2000][m])**2;n[m]+=1
   m=ok&v[y-2000]&np.isfinite(pred);ownss[m]+=(pred[m]-raw[0,y-2000][m])**2;ownn[m]+=1
  check(f'Q{q} own observations reconstructed',count(ok&(ownn!=vcounts[q])))
  emp=np.sqrt(ss/np.maximum(n,1))/10000;own=np.sqrt(ownss/np.maximum(ownn,1))/10000
  # Anchored to Q3 evaluation years within each modeled span, not Q5's lower count alone.
  # Float32 cast preserves previous Phase 2.2/2.3 baseline screen semantics.
  screen=ok&~phys&(emp<=.15)&(n>=20)
  e=event(yy,nn,nv,ok);c,mmu=classify(e,raw,v3,screen,ok,stable)
  check(f'Q{q} class closure',count(ok&~np.isin(c,range(9)))+count(~ok&(c!=ND)))
  check(f'Q{q} no rebound without paired event',count(np.isin(c,[5,6])&~e['pair']))
  results[q]=dict(ok=ok,nv=nv,phys=phys,rmse=emp,own=own,n=n,screen=screen,e=e,c=c,mmu=mmu,preds=preds)
  for z,m in zones.items():
   f=m&ok;h=m&e['has'];paired=m&e['pair']
   summary.append(dict(q=q,zone=z,zone_pixels=count(m),fit_pixels=count(f),valid_years_median=float(np.median(vcounts[q][f])),vertices_median=float(np.median(nv[f])),own_rmse_median=float(np.median(own[f])),q3_eval_rmse_median=float(np.median(emp[f])),q3_eval_count_median=float(np.median(n[f])),physical_flag_pixels=count(f&phys),screen_pixels=count(m&screen),loss_pixels=count(h),loss_ha=count(h)*.09,paired_pixels=count(paired),paired_ha=count(paired)*.09,mmu_rebound_pixels=count(m&np.isin(mmu,[5,6])),mmu_rebound_ha=count(m&np.isin(mmu,[5,6]))*.09,mmu_persistent_pixels=count(m&(mmu==6)),mmu_persistent_ha=count(m&(mmu==6))*.09))
   for k in range(10):
    for mode,x in [('raw',c),('MMU9',mmu)]:
     ct=count(m&(x==k));class_rows.append(dict(q=q,zone=z,mode=mode,class_code=k,pixels=ct,area_ha=ct*.09))
  print('Q'+str(q),'complete',flush=True)
 # Reproduce published Q3 counts before using comparisons.
 q3=results[3];check('Q3 event loss reproducibility',abs(count(q3['e']['has'])-472406));check('Q3 event pair reproducibility',abs(count(q3['e']['pair'])-318525))
 check('Q3 MMU rebound reproducibility',abs(count(np.isin(q3['mmu'],[5,6]))-165906));check('Q3 MMU persistent reproducibility',abs(count(q3['mmu']==6)-120219))
 allfit=results[1]['ok']&results[3]['ok']&results[5]['ok'];allloss=allfit&results[1]['e']['has']&results[3]['e']['has']&results[5]['e']['has'];allpair=allloss&results[1]['e']['pair']&results[3]['e']['pair']&results[5]['e']['pair']
 c1,c3,c5=[results[q]['mmu'] for q in [1,3,5]];same=allfit&(c1==c3)&(c3==c5);rawsame=allfit&(results[1]['c']==results[3]['c'])&(results[3]['c']==results[5]['c'])
 lossn=sum(results[q]['e']['has'].astype(np.uint8) for q in [1,3,5]);pairn=sum(results[q]['e']['pair'].astype(np.uint8) for q in [1,3,5]);rebn=sum(np.isin(results[q]['mmu'],[5,6]).astype(np.uint8) for q in [1,3,5]);persn=sum((results[q]['mmu']==6).astype(np.uint8) for q in [1,3,5])
 def spread(n):return np.ptp(np.stack([results[q]['e'][n] for q in [1,3,5]]),axis=0)
 startspread=spread('start');troughspread=spread('trough');magspread=spread('mag')/10000;peakspread=spread('peak');gainspread=spread('gain')/10000
 # Exactly shared Q3 observations: compare residual on identical support for all fits.
 common=v3[0]&np.isfinite(results[1]['preds'])&np.isfinite(results[3]['preds'])&np.isfinite(results[5]['preds']);cn=common.sum(axis=0)
 for q in [1,3,5]:
  diff=results[q]['preds']-raw[0];results[q]['common_rmse']=np.sqrt(np.sum(np.where(common,diff**2,0),axis=0)/np.maximum(cn,1))/10000
 # Agreement count, not confidence probability. Core timing conditional on all having the event.
 agreements=[];pairwise=[];transition=[]
 def med(x,m):return float(np.median(x[m])) if m.any() else None
 for z,m in zones.items():
  f=m&allfit;l=m&allloss;pp=m&allpair;den=count(m)
  agreements.append(dict(zone=z,zone_pixels=den,all_models_pixels=count(f),same_raw_class_pixels=count(m&rawsame),same_MMU_class_pixels=count(m&same),same_MMU_pct=100*count(m&same)/den,all3_loss_pixels=count(l),any_loss_pixels=count(m&(lossn>0)),all3_paired_pixels=count(pp),all3_MMU_rebound_pixels=count(m&(rebn==3)),all3_MMU_rebound_ha=count(m&(rebn==3))*.09,any_MMU_rebound_pixels=count(m&(rebn>0)),all3_persistent_pixels=count(m&(persn==3)),all3_persistent_ha=count(m&(persn==3))*.09,median_loss_start_range_year=med(startspread,l),median_loss_trough_range_year=med(troughspread,l),loss_trough_range_le2_pct=100*count(l&(troughspread<=2))/max(count(l),1),median_loss_magnitude_range=med(magspread,l),median_rebound_peak_range_year=med(peakspread,pp),median_gain_range=med(gainspread,pp),common_q3_years_median=med(cn,f),Q1_common_rmse_median=med(results[1]['common_rmse'],f),Q3_common_rmse_median=med(results[3]['common_rmse'],f),Q5_common_rmse_median=med(results[5]['common_rmse'],f)))
  for q in [1,5]:
   f=m&q3['ok']&results[q]['ok'];b=q3['mmu'];d=results[q]['mmu'];rb=np.isin(b,[5,6]);rd=np.isin(d,[5,6]);inter=count(f&rb&rd);union=count(f&(rb|rd))
   pairwise.append(dict(zone=z,comparison=f'Q{q}_vs_Q3',matched_pixels=count(f),same_raw_class=count(f&(q3['c']==results[q]['c'])),same_MMU_class=count(f&(b==d)),same_MMU_pct=100*count(f&(b==d))/max(count(f),1),rebound_jaccard=inter/max(union,1)))
   for i in range(10):
    for j in range(10):
     n=count(f&(b==i)&(d==j))
     if n:transition.append(dict(zone=z,comparison=f'Q{q}_vs_Q3',Q3_class=i,alternative_class=j,pixels=n))
 fields=[]
 def field(name,x,m=support):fields.append((name,np.where(m,np.asarray(x,np.float32),np.float32(ND))))
 for q in [1,3,5]:
  r=results[q];field(f'Q{q}_CLASS_RAW',r['c']);field(f'Q{q}_CLASS_MMU9',r['mmu']);field(f'Q{q}_COMMON_RMSE',r['common_rmse'],allfit&(cn>0));field(f'Q{q}_EVAL_YEARS',r['n'])
 field('MODEL_COUNT',sum(results[q]['ok'].astype(np.uint8) for q in [1,3,5]));field('LOSS_MODEL_COUNT',lossn);field('PAIRED_MODEL_COUNT',pairn);field('MMU_REBOUND_MODEL_COUNT',rebn);field('PERSISTENT_MODEL_COUNT',persn);field('CLASS_RAW_AGREE_ALL3',rawsame);field('CLASS_MMU_AGREE_ALL3',same);field('COMMON_Q3_YEARS',cn)
 field('LOSS_START_RANGE_YR',startspread,allloss);field('LOSS_TROUGH_RANGE_YR',troughspread,allloss);field('LOSS_MAG_RANGE_NBR',magspread,allloss);field('REBOUND_PEAK_RANGE_YR',peakspread,allpair);field('REBOUND_GAIN_RANGE_NBR',gainspread,allpair)
 fp=out/'uncertainty_q1_q3_q5.tif';r=gdal.GetDriverByName('GTiff').Create(str(fp),W,H,len(fields),gdal.GDT_Float32,options=['TILED=YES','COMPRESS=DEFLATE','PREDICTOR=3','INTERLEAVE=BAND']);r.SetGeoTransform(GT);r.SetProjection(pd.GetProjection())
 for i,(name,x) in enumerate(fields,1):
  b=r.GetRasterBand(i);b.SetNoDataValue(ND);b.SetDescription(name);b.WriteArray(x)
 r=None;r=gdal.Open(str(fp))
 for i,(name,x) in enumerate(fields,1):
  v=r.GetRasterBand(i).ReadAsArray();check(f'output roundtrip {name}',count(v!=x)+count(v[~support]!=ND))
 save(out/'band_manifest.csv',[dict(band=i,name=n,nodata=ND) for i,(n,x) in enumerate(fields,1)])
 save(out/'checks.csv',checks);save(out/'tile_audit.csv',tile_rows);save(out/'scenario_summary.csv',summary);save(out/'class_area.csv',class_rows);save(out/'agreement_by_zone.csv',agreements);save(out/'pairwise_agreement.csv',pairwise);save(out/'class_transition.csv',transition)
 print(json.dumps(dict(checks=len(checks),failures=sum(r['status']=='FAIL' for r in checks),bands=len(fields),support=count(support)),indent=2))
if __name__=='__main__':main()
