import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('results',type=Path);p.add_argument('points',type=Path);a=p.parse_args()
r=a.results
q=pd.read_csv(r/'annual_pairs.csv');m=pd.read_csv(r/'annual_agreement_metrics.csv');t=pd.read_csv(r/'sample_change_pairs.csv');s=pd.read_csv(r/'change_threshold_sensitivity.csv')
def direction(x): return np.select([x>=.10,x<=-.10],['INCREASE','DECREASE'],default='STABLE')
summary=[]
for metric,g in t.groupby('metric'):
 z=g[g.eligible].copy();z['landsat_direction']=direction(z.landsat_delta);z['s2_direction']=direction(z.s2_delta)
 z['agree']=z.landsat_direction.eq(z.s2_direction)
 active=z[~(z.landsat_direction.eq('STABLE')&z.s2_direction.eq('STABLE'))]
 both=z[z.landsat_direction.ne('STABLE')&z.s2_direction.ne('STABLE')]
 summary.append({'metric':metric,'threshold':.10,'eligible':len(z),'agreement':int(z.agree.sum()),
 'both_stable':int((z.landsat_direction.eq('STABLE')&z.s2_direction.eq('STABLE')).sum()),
 'either_active_n':len(active),'either_active_agree_n':int(active.agree.sum()),'either_active_agreement':active.agree.mean(),
 'either_active_weighted_agreement':np.average(active.agree,weights=active.design_weight),
 'both_active_n':len(both),'both_active_agree_n':int(both.agree.sum()),'both_active_agreement':both.agree.mean()})
t['landsat_direction']=np.where(t.eligible,direction(t.landsat_delta),'UNRESOLVED')
t['s2_direction']=np.where(t.eligible,direction(t.s2_delta),'UNRESOLVED')
wide=t.pivot(index='sample_id',columns='metric',values=['landsat_direction','s2_direction','landsat_delta','s2_delta','eligible'])
wide.columns=['_'.join(x) for x in wide.columns];wide=wide.reset_index().merge(pd.read_csv(a.points),on='sample_id')
cols=['landsat_direction_ndvi','s2_direction_ndvi','landsat_direction_nbr','s2_direction_nbr']
def screen(row):
 v=[row[c] for c in cols]
 if 'UNRESOLVED' in v:return 'INSUFFICIENT_PAIRED_COVERAGE'
 if len(set(v))==1:return 'CONSENSUS_'+v[0]
 if row.landsat_direction_ndvi!=row.s2_direction_ndvi or row.landsat_direction_nbr!=row.s2_direction_nbr:return 'CROSS_SENSOR_DISAGREEMENT'
 return 'CROSS_INDEX_DISAGREEMENT'
wide['automated_screen']=wide.apply(screen,axis=1);wide.to_csv(r/'automated_recent_change_screen.csv',index=False)
pd.DataFrame(summary).to_csv(r/'active_change_agreement_0.10.csv',index=False)
print(pd.DataFrame(summary).to_string(index=False));print(wide.automated_screen.value_counts())
(r/'screen_summary.json').write_text(json.dumps({'threshold':.10,'counts':{k:int(v) for k,v in wide.automated_screen.value_counts().items()},'meaning':'Recent change evidence screening only, no mine attribution or historic reclamation labels.'},indent=2))
# Publication-ready diagnostics
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#173a48','xtick.color':'#47616c','ytick.color':'#47616c','axes.titlecolor':'#173a48'})
c={'ndvi':'#147c72','nbr':'#426eae'}
fig,axs=plt.subplots(1,2,figsize=(11.5,5),layout='constrained')
for ax,index in zip(axs,['ndvi','nbr']):
 x=q[q[index+'_eligible']];row=m[(m.metric==index)&(m.period=='2019-2025')].iloc[0]
 ax.scatter(x['landsat_'+index],x['s2_'+index],s=9,alpha=.2,color=c[index],edgecolors='none')
 ax.plot([-1,1],[-1,1],color='#657780',ls='--',lw=1);ax.set(xlim=(-1,1),ylim=(-1,1),xlabel='Landsat annual '+index.upper(),ylabel='Sentinel-2 annual '+index.upper(),title=index.upper()+' · '+f'{len(x):,} QA-paired observations',aspect='equal')
 ax.text(.03,.96,f'Weighted r = {row.weight_adjusted_pearson:.3f}\nWeighted MAE = {row.weight_adjusted_mae:.3f}\nBias (S2 − LS) = {row.weight_adjusted_bias:.3f}',transform=ax.transAxes,va='top',bbox={'facecolor':'white','alpha':.9,'edgecolor':'#d6e0e4'})
fig.suptitle('Cross-sensor annual index agreement | 2019–2025',fontsize=17,fontweight='bold',color='#173a48')
fig.savefig(r/'fig_annual_cross_sensor_agreement.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(9,5.3),layout='constrained')
for idx,z in s.groupby('metric'):
 ax.plot(z.threshold,z.weight_adjusted_agreement*100,marker='o',lw=2.5,label=idx.upper(),color=c[idx])
 for row in z.itertuples():ax.annotate(f'{row.weight_adjusted_agreement*100:.1f}%',(row.threshold,row.weight_adjusted_agreement*100),xytext=(0,(9 if idx=='ndvi' else -18) if row.threshold==.15 else (9 if idx=='nbr' else -18)),textcoords='offset points',ha='center',color=c[idx],fontsize=10)
ax.set(xticks=[.05,.10,.15],ylim=(75,96),xlabel='Absolute change threshold (index units)\n2019–2021 vs 2023–2025 medians; paired coverage only',ylabel='Weighted directional agreement (%)')
ax.grid(axis='y',alpha=.2);ax.legend(loc='lower right');ax.set_title('Change-direction agreement sensitivity',fontsize=16,fontweight='bold',loc='left')

fig.savefig(r/'fig_change_threshold_sensitivity.png',dpi=180);plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(11,5),layout='constrained')
classes=['DECREASE','STABLE','INCREASE']
for ax,idx in zip(axs,['ndvi','nbr']):
 z=pd.read_csv(r/f'{idx}_agreement_matrix_0.10.csv').pivot(index='lhs',columns='rhs',values='n').reindex(index=classes,columns=classes).fillna(0).astype(int)
 im=ax.imshow(z.values,cmap='Blues',vmin=0,vmax=300)
 for i in range(3):
  for j in range(3):ax.text(j,i,f'{z.iloc[i,j]}',ha='center',va='center',fontsize=15,color='white' if z.iloc[i,j]>150 else '#173a48')
 ax.set_xticks(range(3),classes,rotation=15);ax.set_yticks(range(3),classes);ax.set(xlabel='Sentinel-2 direction',ylabel='Landsat direction',title=idx.upper()+' (n='+str(z.values.sum())+')')
fig.suptitle('Directional agreement matrices | threshold ±0.10',fontsize=16,fontweight='bold',color='#173a48')
fig.savefig(r/'fig_direction_matrices.png',dpi=180);plt.close(fig)
