"""Automated recent cross-sensor agreement. NOT ground-truth map accuracy."""
import argparse,zipfile,hashlib,json
from pathlib import Path
import pandas as pd,numpy as np
ap=argparse.ArgumentParser();ap.add_argument('s2_zip',type=Path);ap.add_argument('landsat_csv',type=Path);ap.add_argument('locked_csv',type=Path);ap.add_argument('weights_csv',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
a.output.mkdir(parents=True,exist_ok=True)
p=pd.read_csv(a.locked_csv);L=pd.read_csv(a.landsat_csv);W=pd.read_csv(a.weights_csv)
assert len(p)==480 and p.sample_id.is_unique and len(W)==480 and W.sample_id.is_unique and set(W.sample_id)==set(p.sample_id)
assert W.design_weight.gt(0).all() and np.isfinite(W.design_weight).all()
with zipfile.ZipFile(a.s2_zip) as z:
 d=pd.concat([pd.read_csv(z.open(n)) for n in z.namelist() if n.endswith('.csv')],ignore_index=True)
key=['sample_id','year']
assert set(d.sample_id)==set(p.sample_id) and set(d.year)==set(range(2019,2026))
assert len(d)==480*7*9 and not d.duplicated(key+['col','row']).any()
assert (d.groupby(key).size()==9).all() and len(d.groupby(key))==480*7
coords=d[['sample_id','center_e','center_n']].drop_duplicates().set_index('sample_id').sort_index()
assert np.array_equal(coords.values,p.set_index('sample_id').sort_index()[['easting','northing']].values)
assert (d.col*10-d.center_e).isin([-10,0,10]).all() and (-d.row*10-d.center_n).isin([-10,0,10]).all()
assert (d.groupby(key).col.nunique()==3).all() and (d.groupby(key).row.nunique()==3).all()
for m in ['NDVI','NBR']:
 v=d[m];n=d['NOBS_'+m]
 assert n.ge(0).all() and n.mod(1).eq(0).all() and (v.eq(-32768)==n.eq(0)).all()
 assert (v.eq(-32768)|v.between(-10000,10000)).all()
 d[m+'_qualified']=np.where(n.ge(3)&v.ne(-32768),v/10000,np.nan)
assert len(L)==3360 and not L.duplicated(key).any() and len(L.merge(p,on='sample_id'))==3360 and set(L.year)==set(range(2019,2026))
q=d.groupby(key).agg(s2_ndvi=('NDVI_qualified','median'),s2_ndvi_core=('NDVI_qualified','count'),s2_nbr=('NBR_qualified','median'),s2_nbr_core=('NBR_qualified','count')).reset_index().merge(L,on=key,validate='one_to_one').merge(W,on='sample_id',validate='many_to_one')
assert len(q)==3360
metrics=[];trends=[];sensitivity=[]
def stats(g,m,period):
 eligible=g[m+'_eligible'];x=g[eligible];w=x.design_weight.to_numpy();l=x['landsat_'+m].to_numpy();s=x['s2_'+m].to_numpy();e=s-l
 if len(x)>1:
  ml=np.average(l,weights=w);ms=np.average(s,weights=w);v1=np.average((l-ml)**2,weights=w);v2=np.average((s-ms)**2,weights=w)
  r=np.average((l-ml)*(s-ms),weights=w)/np.sqrt(v1*v2) if v1*v2>0 else np.nan
 else:r=np.nan
 return dict(metric=m,period=period,eligible_pairs=len(x),expected_pairs=len(g),sample_weight_coverage=w.sum()/g.design_weight.sum(),unweighted_pearson=pd.Series(l).corr(pd.Series(s)) if len(x)>1 else np.nan,
   weight_adjusted_pearson=r,weight_adjusted_bias=np.average(e,weights=w) if len(x) else np.nan,weight_adjusted_mae=np.average(abs(e),weights=w) if len(x) else np.nan,weight_adjusted_rmse=np.sqrt(np.average(e**2,weights=w)) if len(x) else np.nan)
def classify(v,threshold):return 'INCREASE' if v>=threshold else 'DECREASE' if v<=-threshold else 'STABLE'
for m in ['ndvi','nbr']:
 q[m+'_eligible']=q['s2_'+m+'_core'].ge(7)&q['landsat_'+m+'_nobs'].ge(3)&q['landsat_'+m].notna()&q['s2_'+m].notna()
 metrics.append(stats(q,m,'2019-2025'))
 for y,g in q.groupby('year'):metrics.append(stats(g,m,str(y)))
 for sid,g in q.groupby('sample_id'):
  e=g[g[m+'_eligible']&g.year.between(2019,2021)];l=g[g[m+'_eligible']&g.year.between(2023,2025)]
  ok=len(e)>=2 and len(l)>=2
  dl=l['landsat_'+m].median()-e['landsat_'+m].median() if ok else np.nan
  ds=l['s2_'+m].median()-e['s2_'+m].median() if ok else np.nan
  trends.append(dict(sample_id=sid,metric=m,early_paired_years=len(e),late_paired_years=len(l),landsat_delta=dl,s2_delta=ds,eligible=ok,design_weight=g.design_weight.iloc[0]))
t=pd.DataFrame(trends)
for m,x in t.groupby('metric'):
 for threshold in [.05,.10,.15]:
  z=x[x.eligible].copy();z['lhs']=z.landsat_delta.map(lambda v:classify(v,threshold));z['rhs']=z.s2_delta.map(lambda v:classify(v,threshold));z['agree']=z.lhs.eq(z.rhs)
  sensitivity.append(dict(metric=m,threshold=threshold,eligible_samples=len(z),expected_samples=len(x),weight_coverage=z.design_weight.sum()/x.design_weight.sum(),agreement_count=int(z.agree.sum()),unweighted_agreement=z.agree.mean(),weight_adjusted_agreement=np.average(z.agree,weights=z.design_weight) if len(z) else np.nan))
  z.groupby(['lhs','rhs']).agg(n=('sample_id','size'),weight=('design_weight','sum')).reset_index().to_csv(a.output/f'{m}_agreement_matrix_{threshold:.2f}.csv',index=False)
q.to_csv(a.output/'annual_pairs.csv',index=False);pd.DataFrame(metrics).to_csv(a.output/'annual_agreement_metrics.csv',index=False);t.to_csv(a.output/'sample_change_pairs.csv',index=False);pd.DataFrame(sensitivity).to_csv(a.output/'change_threshold_sensitivity.csv',index=False)
(a.output/'run_manifest.json').write_text(json.dumps({'scope':'2019–2025 cross-sensor agreement; not ground-truth accuracy','input_sha256':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [a.s2_zip,a.landsat_csv,a.locked_csv,a.weights_csv]},'qa':'480 IDs, 3360 sample-years, 30240 grid records, no duplicates','minimum_valid_scenes':3,'minimum_qualified_core_samples':7,'minimum_paired_years_each_window':2,'thresholds':[.05,.10,.15],'weights':'conditional descriptive estimates; unresolved coverage separately reported'},indent=2)+'\n')
print(pd.DataFrame(metrics).query("period=='2019-2025'").to_string(index=False));print(pd.DataFrame(sensitivity).to_string(index=False))
