from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
p=Path(__file__).parent
a=pd.read_csv(p/'class_area_by_zone.csv');s=pd.read_csv(p/'scenario_class_area.csv');dic=pd.read_csv(p/'class_dictionary.csv')
z=['Z01','Z02','Z03'];labs=['Historical mining core','Mining context','Reference candidate']
colors={r.code:r.color for r in dic.itertuples()}
names=['No qualifying loss','Low variability','Uncorroborated loss','Corroborated loss, no rebound','Uncorroborated rebound','Corroborated rebound','Persistent rebound','Later NBR loss','Insufficient evidence','Small patch review']
fig,ax=plt.subplots(1,2,figsize=(14,5.7),layout='constrained')
a=a[(a['mode']=='MMU9')]
bottom=np.zeros(3)
for k in range(10):
    v=a[a.code==k].set_index('zone').loc[z,'pct_zone'].to_numpy()
    ax[0].bar(labs,v,bottom=bottom,color=colors[k],label=names[k]);bottom+=v
ax[0].set(title='MMU-screened class distribution',ylabel='% of zone',ylim=(0,100));ax[0].tick_params(axis='x',rotation=16)
ord=['permissive','baseline','conservative']
for zz,ll,col in zip(z,labs,['#227c80','#658ba9','#d19d55']):
    b=s[s.zone==zz]
    vals=b[b.code.isin([5,6])].groupby('scenario').pixels.sum().reindex(ord)/b.groupby('scenario').pixels.sum().reindex(ord)*100
    ax[1].plot(ord,vals,marker='o',lw=2,label=ll,color=col)
ax[1].set(title='Corroborated rebound (raw classes 5 and 6)',ylabel='% of zone',ylim=(0,None));ax[1].legend(frameon=False,fontsize=9)
for x in ax:x.spines[['top','right']].set_visible(False);x.grid(axis='y',alpha=.2);x.set_axisbelow(True)
ax[0].legend(loc='upper center',bbox_to_anchor=(.5,-.19),ncol=2,fontsize=8,frameon=False)
fig.suptitle('Multi-index screening, not verified reclamation',fontsize=14,fontweight='bold')
fig.savefig(p/'trajectory_diagnostics.png',dpi=180)
