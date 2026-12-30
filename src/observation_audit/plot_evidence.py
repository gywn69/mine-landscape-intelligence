from pathlib import Path
import sys
import pandas as pd,numpy as np,matplotlib.pyplot as plt
p=Path(sys.argv[1]);o=Path(sys.argv[2])
l=pd.read_csv(o/'landsat_seasonal_2000_2025.csv');s=pd.read_csv(o/'sentinel_stats.csv')
r=pd.read_csv(p/'M01_CHIRPS_Monthly_2000_2025.csv')
r.groupby('month').rainfall_mm.agg(['mean','std','count']).to_csv(o/'rainfall_climatology_2000_2025.csv')
fig,ax=plt.subplots(figsize=(11,5))
a=l[(l.window_id=='Annual')&(l.zone_id=='Z01')];b=s[(s.type=='annual')&(s.zone_id=='Z01')]
ax.plot(a.year,a.coverage_5_pct,'o-',label='Landsat ≥5',color='#176B70',ms=3);ax.plot(a.year,a.coverage_3_pct,'o--',label='Landsat ≥3',color='#58A68C',ms=3)
ax.plot(b.year,b.coverage_5_pct,'s-',label='Sentinel-2 ≥5',color='#C48742',ms=3)
ax.axvspan(1999.5,2013.5,color='#D89642',alpha=.08,label='Historical reconstruction')
ax.axhline(70,color='#777',ls=':',lw=.9);ax.set(xlim=(1999.5,2025.5),ylim=(0,105),ylabel='Coverage (%)',xlabel='Year')
ax.set_title('Annual observation coverage | Historical mining core Z01',loc='left',weight='bold')
ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False);ax.legend(frameon=False,loc='lower right',ncol=2);fig.tight_layout();fig.savefig(o/'annual_core_coverage.png',dpi=180);plt.close(fig)

a=pd.read_csv(o/'landsat_overlap_seasonal_ranking.csv').sort_values('window_id');b=pd.read_csv(o/'sentinel_overlap_seasonal_ranking.csv').sort_values('window_id')
labels=['Jan–Apr','Feb–May','Mar–Jun','Apr–Jul','May–Aug','Jun–Sep','Jul–Oct','Aug–Nov','Sep–Dec']
fig,ax=plt.subplots(2,1,figsize=(11,7),sharex=True);x=np.arange(9);w=.34
for axis,k,title in [(ax[0],'mean3','Mean coverage'),(ax[1],'min3','Worst zone-year coverage')]:
 axis.bar(x-w/2,a[k],w,label='Landsat',color='#176B70');axis.bar(x+w/2,b[k],w,label='Sentinel-2',color='#CC8A40')
 axis.set_ylim(0,105);axis.set_ylabel('Coverage (%)');axis.set_title(title,loc='left',fontsize=12,weight='bold');axis.grid(axis='y',alpha=.2);axis.set_axisbelow(True);axis.spines[['top','right']].set_visible(False)
ax[0].legend(frameon=False,loc='lower right');ax[1].set_xticks(x,labels,rotation=25,ha='right')
fig.suptitle('Seasonal observation coverage | common period 2019–2025',weight='bold',fontsize=15)
fig.text(.5,.01,'Coverage ≥3 valid unique dates; equal weighting across three disjoint zones and years.',ha='center',fontsize=9)
fig.tight_layout(rect=[0,.04,1,.95]);fig.savefig(o/'seasonal_comparison_2019_2025.png',dpi=180);plt.close(fig)
m=pd.read_csv(o/'landsat_monthly_2000_2025.csv')
lmat=m[m.zone_id=='Z01'].pivot(index='year',columns='month',values='observations')
smat=s[(s.type=='month')&(s.zone_id=='Z01')].pivot(index='year',columns='start_month',values='observations')
fig,ax=plt.subplots(1,2,figsize=(11,8),gridspec_kw={'width_ratios':[1,1]})
vmax=max(lmat.max().max(),smat.max().max())
for axis,mat,label in [(ax[0],lmat,'Landsat 2000–2025'),(ax[1],smat,'Sentinel-2 2019–2025')]:
 im=axis.imshow(mat.values,aspect='auto',cmap='viridis',vmin=0,vmax=vmax)
 axis.set_xticks(range(12),['J','F','M','A','M','J','J','A','S','O','N','D']);axis.set_yticks(range(len(mat.index)),mat.index.astype(int));axis.set_title(label,weight='bold');axis.set_xlabel('Month')
fig.colorbar(im,ax=ax,label='Mean valid unique dates per pixel',shrink=.75);fig.suptitle('Historical mining core | Monthly observation availability',fontsize=15,weight='bold');fig.subplots_adjust(top=.90,wspace=.28,right=.85);fig.savefig(o/'monthly_core_heatmap.png',dpi=180,bbox_inches='tight');plt.close(fig)
