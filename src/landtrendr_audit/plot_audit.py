from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
p=Path(__file__).parent
a=pd.read_csv(p/'zone_metrics.csv').set_index('zone').loc[['Z01','Z02','Z03']]
h=pd.read_csv(p/'vertex_histogram.csv');h=h[h.zone=='SUPPORT']
fig,ax=plt.subplots(1,3,figsize=(13,4.5),layout='constrained')
ax[0].bar(h.vertices,h.pct,color='#1c7779');ax[0].set(title='Model complexity',xlabel='Vertices per pixel',ylabel='Support pixels (%)')
x=list(range(3));labs=['Historical core','Mining context','Reference candidate']
ax[1].bar([i-.17 for i in x],a.rmse_ee_median,width=.34,label='GEE reported',color='#9cabb2')
ax[1].bar([i+.17 for i in x],a.rmse_reconstructed_median,width=.34,label='Reconstructed',color='#1c7779')
ax[1].set(title='Median residual RMSE',xticks=x,xticklabels=labs,ylabel='NBR units');ax[1].legend(frameon=False,fontsize=8)
ax[2].bar([i-.17 for i in x],a.median_largest_decline,width=.34,label='Largest decline',color='#c86c54')
ax[2].bar([i+.17 for i in x],a.median_largest_increase,width=.34,label='Largest increase',color='#1c7779')
ax[2].set(title='Median largest segment magnitude',xticks=x,xticklabels=labs,ylabel='Absolute NBR change');ax[2].legend(frameon=False,fontsize=8)
for i in ax:
 i.spines[['top','right']].set_visible(False);i.grid(axis='y',alpha=.15);i.set_axisbelow(True)
for i in ax[1:]:
 i.tick_params(axis='x',labelrotation=20)
fig.suptitle('Q3 LandTrendr technical diagnostics',fontsize=14,fontweight='bold')
fig.savefig(p/'landtrendr_diagnostics.png',dpi=180)
