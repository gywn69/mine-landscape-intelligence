from pathlib import Path
import sys,json
import pandas as pd,numpy as np
from sklearn.model_selection import GroupKFold
p=Path(sys.argv[1]);o=Path(sys.argv[2]);o.mkdir(parents=True,exist_ok=True)
B=['BLUE','GREEN','RED','NIR','SWIR1','SWIR2']
A=['A_'+v for v in B];T=['B_'+v for v in B]
d=pd.concat([pd.read_csv(f) for f in sorted(p.glob('M01_Harmonization_*.csv'))],ignore_index=True)
s=d[d.record_type=='sample'].copy();pairs=d[d.record_type=='pair'].copy();summary=d[d.record_type=='summary'].copy()
assert len(summary)==6 and not pairs.pair_id.duplicated().any()
assert not s.duplicated(['pair_id','pixel_x','pixel_y']).any()
assert not s[A+T+['zone','block_x','block_y','scene_A','scene_B','date_A','date_B','pair_id','A_WATER','B_WATER']].isna().any().any()
assert s.pair_id.isin(pairs.pair_id).all()
assert ((s[A+T]>=-.05001)&(s[A+T]<=1.20001)).all().all()
assert (pairs.abs_delta_days<=9.00001).all() and (pairs.overlap_km2>=20).all()
assert (pairs.loc[pairs.match_tier=='SAME_WRS','path_A']==pairs.loc[pairs.match_tier=='SAME_WRS','path_B']).all()
assert (pairs.loc[pairs.match_tier=='SAME_WRS','row_A']==pairs.loc[pairs.match_tier=='SAME_WRS','row_B']).all()
assert (pd.crosstab(s.pair_id,s.zone)<=80).all().all()
assert (np.floor(s.pixel_x/100)==s.block_x).all() and (np.floor(s.pixel_y/100)==s.block_y).all()
for b,g in summary.groupby('batch'):
 assert int(g.matched_pair_count.iloc[0])==(pairs.batch==b).sum()
pairs['n_samples']=pairs.pair_id.map(s.pair_id.value_counts()).fillna(0).astype(int)
summary=summary[['batch','sensor_A','sensor_B','source_scene_count','target_scene_count','matched_pair_count']].copy()
for k,v in [('usable_pairs',pairs[pairs.n_samples>0].groupby('batch').size()),('n_samples',s.groupby('batch').size()),('near_pairs',pairs[pairs.match_tier=='NEAR'].groupby('batch').size())]:summary[k]=summary.batch.map(v).fillna(0).astype(int)
summary.to_csv(o/'batch_audit.csv',index=False)
pairs[['batch','pair_id','scene_A','scene_B','date_A','date_B','abs_delta_days','match_tier','n_samples']].to_csv(o/'pair_audit.csv',index=False)
def grp_weights(ids):
 _,inv,ct=np.unique(ids,return_inverse=True,return_counts=True)
 return 1/ct[inv]
def fit(x,y,w,kind):
 if kind=='M0':return np.ones(x.shape[1]),np.zeros(x.shape[1])
 if kind=='M1':return np.ones(x.shape[1]),np.average(y-x,axis=0,weights=w)
 def affine(weights):
  a=np.sum(weights*x,axis=0)/np.sum(weights,axis=0);b=np.sum(weights*y,axis=0)/np.sum(weights,axis=0)
  sl=np.sum(weights*(x-a)*(y-b),axis=0)/np.maximum(np.sum(weights*(x-a)**2,axis=0),1e-12)
  return sl,b-sl*a
 W=np.broadcast_to(w[:,None],x.shape)
 sl,off=affine(W)
 if kind=='M3':
  for _ in range(15):
   res=y-(x*sl+off)
   med=np.median(res,axis=0);sc=np.maximum(np.median(abs(res-med),axis=0)*1.4826,1e-6)
   hub=np.minimum(1,1.345*sc/np.maximum(abs(res),1e-12))
   sn,on=affine(W*hub)
   if np.max(abs(sn-sl))+np.max(abs(on-off))<1e-6:sl,off=sn,on;break
   sl,off=sn,on
 return sl,off
def indices(x):
 bl,gr,re,ni,s1,s2=x.T
 def ratio(num,den,ok,low=-1,high=1):
  v=np.divide(num,den,out=np.full_like(num,np.nan),where=ok&(den>.02))
  return np.where((v>=low)&(v<=high),v,np.nan)
 return np.column_stack([ratio(ni-re,ni+re,(ni>=0)&(re>=0)),ratio(ni-s2,ni+s2,(ni>=0)&(s2>=0)),ratio(ni-s1,ni+s1,(ni>=0)&(s1>=0))])
def metrics(y,pred,w):
 e=pred-y;z=np.isfinite(e)
 if not z.any():return [np.nan]*3
 return [float(np.average(e[z],weights=w[z])),float(np.average(abs(e[z]),weights=w[z])),float(np.sqrt(np.average(e[z]**2,weights=w[z])))]
kinds=['M0','M1','M2','M3'];res=[];coeff=[];counts=[];fold_details=[];sub=[] 
for (sa,sb),g0 in s.groupby(['sensor_A','sensor_B']):
 link=f'L{int(sa)}_L{int(sb)}'
 # Exclude water in BOTH scenes; water transition is outside current target domain.
 g=g0[(g0.A_WATER==0)&(g0.B_WATER==0)].reset_index(drop=True)
 x=g[A].to_numpy();y=g[T].to_numpy();ids=g.pair_id.to_numpy()
 # Components in bipartite graph of acquisition dates prevent reuse of scene/date across splits.
 par={}
 def find(t):
  par.setdefault(t,t)
  while par[t]!=t:par[t]=par[par[t]];t=par[t]
  return t
 def union(a,b):par[find(a)]=find(b)
 for a,b in g[['date_A','date_B']].drop_duplicates().itertuples(index=False):union('A_'+a,'B_'+b)
 scene=np.array([find('A_'+a) for a in g.date_A]);block=(g.block_x.astype(int).astype(str)+'_'+g.block_y.astype(int).astype(str)).to_numpy()
 def folds(groups):
  z=np.zeros(len(groups),int)
  for i,(_,val) in enumerate(GroupKFold(5).split(x,groups=groups)):z[val]=i
  return z
 sf,bf=folds(scene),folds(block)
 pred={k:np.full_like(x,np.nan) for k in kinds}
 for i in range(5):
  for j in range(5):
   train=(sf!=i)&(bf!=j);test=(sf==i)&(bf==j)
   if not test.any():continue
   assert not set(scene[train])&set(scene[test]) and not set(block[train])&set(block[test])
   w=grp_weights(ids[train])
   for k in kinds:
    sl,off=fit(x[train],y[train],w,k);pred[k][test]=x[test]*sl+off
   fold_details.append({'link':link,'scene_fold':i,'spatial_fold':j,'train_n':int(train.sum()),'test_n':int(test.sum()),'train_date_components':len(set(scene[train])),'test_date_components':len(set(scene[test])),'train_blocks':len(set(block[train])),'test_blocks':len(set(block[test]))})
 assert all(np.isfinite(v).all() for v in pred.values())
 it=indices(y);ip={k:indices(v) for k,v in pred.items()}
 common=np.isfinite(it).all(axis=1)&np.logical_and.reduce([np.isfinite(v).all(axis=1) for v in ip.values()])
 counts.append({'link':link,'all_samples':len(g0),'nonwater_samples':len(g),'pairs':g.pair_id.nunique(),'date_components':len(set(scene)),'spatial_blocks':len(set(block)),'index_common_samples':int(common.sum()),'near_pairs':int((g.abs_delta_days<=2).sum())})
 for zname,mask in [('all',np.ones(len(g),bool)),('Z01',g.zone.to_numpy()==1),('Z02',g.zone.to_numpy()==2),('Z03',g.zone.to_numpy()==3)]:
  for model in kinds:
   for j,name in enumerate(B):
    w=grp_weights(ids[mask]);bi,ma,rm=metrics(y[mask,j],pred[model][mask,j],w);res.append(dict(link=link,zone=zname,model=model,variable=name,n=int(mask.sum()),bias=bi,mae=ma,rmse=rm))
   ok=mask&common
   for j,name in enumerate(['NDVI','NBR','NDMI']):
    w=grp_weights(ids[ok]);bi,ma,rm=metrics(it[ok,j],ip[model][ok,j],w);res.append(dict(link=link,zone=zname,model=model,variable=name,n=int(ok.sum()),bias=bi,mae=ma,rmse=rm))
 for k in kinds:
  sl,off=fit(x,y,grp_weights(ids),k)
  for b,a,c in zip(B,sl,off):coeff.append(dict(link=link,model=k,band=b,slope=a,intercept=c,status='candidate_only'))
 print(link,'n',len(g),'pairs',g.pair_id.nunique(),'components',len(set(scene)),'blocks',len(set(block)),'common indices',common.sum())
pd.DataFrame(res).to_csv(o/'cv_metrics.csv',index=False);pd.DataFrame(coeff).to_csv(o/'candidate_coefficients.csv',index=False);pd.DataFrame(counts).to_csv(o/'model_sample_counts.csv',index=False);pd.DataFrame(fold_details).to_csv(o/'cv_fold_audit.csv',index=False)
r=pd.DataFrame(res);print(r[(r.zone=='all')&r.variable.isin(['NDVI','NBR','NDMI'])].pivot(index=['link','variable'],columns='model',values='rmse').round(5).to_string())
print('zone core NBR');print(r[(r.zone=='Z01')&(r.variable=='NBR')].pivot(index='link',columns='model',values='rmse').round(5).to_string())
print('band RMSE all');print(r[(r.zone=='all')&r.variable.isin(B)].pivot(index=['link','variable'],columns='model',values='rmse').round(5).to_string())
