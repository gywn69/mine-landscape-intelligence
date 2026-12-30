from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
p=Path(__file__).parent
a=pd.read_csv(p/'normalized_audit/annual_zone_metrics.csv')
a=a[a.zone=='Z01']
fig,ax=plt.subplots(2,1,figsize=(11,6.6),sharex=True,layout='constrained')
for th,c in [(1,'#8a9ca6'),(3,'#008a88'),(5,'#264c69')]:
 ax[0].plot(a.year,a[f'coverage_ge{th}_pct'],label=f'≥{th} dates',color=c,lw=2)
ax[0].set(ylabel='Core coverage (%)',ylim=(0,105),title='Annual NBR support — historical mining core (Z01)')
ax[0].legend(ncol=3,loc='lower right',frameon=False)
ax[1].plot(a.year,a.NBR_median,color='#264c69',marker='o',ms=4,lw=2)
ax[1].set(ylabel='Median NBR',xlabel='Year',title='Annual median NBR (descriptive, not reclamation attribution)')
for x in ax:
 x.axvspan(2012.5,2013.5,color='#e9b949',alpha=.16)
 x.grid(axis='y',alpha=.2);x.spines[['top','right']].set_visible(False)
ax[1].set_xticks(range(2000,2026,2))
fig.savefig(p/'Z01_temporal_audit.png',dpi=180)
