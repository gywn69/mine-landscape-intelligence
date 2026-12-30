import sys
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
p=Path(sys.argv[1]);o=Path(sys.argv[2])
q=pd.read_csv(o/'pilot_zonal_quality.csv')
l=pd.read_csv(p/'landsat_seasonal_2000_2025.csv') if (p/'landsat_seasonal_2000_2025.csv').exists() else pd.concat([pd.read_csv(p/'phase02_historical.csv'),pd.read_csv(p/'phase02_modern.csv')])
z=l[(l.window_id=='Annual')&l.year.isin([2002,2011,2013,2025])][['year','zone_id','coverage_3_pct','coverage_5_pct']]
x=q.merge(z,on=['year','zone_id']);x['d5_NBR']=x.NOBS_NBR_ge5_pct-x.coverage_5_pct;x['d5_COMMON']=x.NOBS_COMMON_ge5_pct-x.coverage_5_pct
x.to_csv(o/'observation_support_comparison.csv',index=False)
a=np.load(o/'preview_arrays.npz');years=[2002,2011,2013,2025]
colors=['#BDC5CE','#C96D57','#E1B656','#208578'];qm=ListedColormap(colors);qm.set_bad('#FFFFFF')
nb=plt.get_cmap('BrBG').copy();nb.set_bad('#FFFFFF')
fig,axes=plt.subplots(4,3,figsize=(10.8,13.7))
for i,y in enumerate(years):
 rgb=np.dstack([a[f'{y}_{b}'] for b in ['RED','GREEN','BLUE']]);mask=np.isfinite(rgb).all(axis=-1)
 rgb=np.clip((rgb-.02)/(.30-.02),0,1)**.85;rgb=np.nan_to_num(rgb,nan=1.0)
 axes[i,0].imshow(np.dstack([rgb,mask.astype(float)]),extent=[0,29.85,0,29.88])
 im=axes[i,1].imshow(a[f'{y}_NBR'],cmap=nb,vmin=-.4,vmax=.8,extent=[0,29.85,0,29.88])
 axes[i,2].imshow(a[f'{y}_QUALITY_NBR'],cmap=qm,norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],4),extent=[0,29.85,0,29.88])
 axes[i,0].set_ylabel(str(y),fontsize=12,weight='bold')
 for ax in axes[i]: ax.set_xticks([]);ax.set_yticks([]);ax.spines[:].set_visible(False);ax.set_aspect('equal')
axes[0,0].set_title('True-color composite',weight='bold');axes[0,1].set_title('NBR',weight='bold');axes[0,2].set_title('NBR observation quality',weight='bold')
axes[-1,0].plot([2,7],[2,2],color='#161616',lw=3);axes[-1,0].text(4.5,2.55,'5 km',fontsize=9,ha='center')
fig.suptitle('Landsat pilot annual composites',fontsize=18,weight='bold',y=.975)
fig.text(.5,.949,'Sangatta study area · EPSG:32650 · North up · uncorrected cross-sensor baseline',ha='center',fontsize=10)
fig.subplots_adjust(top=.92,bottom=.075,wspace=.04,hspace=.04)
cax=fig.add_axes([.385,.045,.23,.012]);fig.colorbar(im,cax=cax,orientation='horizontal',label='NBR')
fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,['0: none','1: 1–2','2: 3–4','3: ≥5'])],loc='lower center',bbox_to_anchor=(.5,.001),ncol=4,frameon=False,fontsize=9)
fig.savefig(o/'pilot_annual_map_panel.png',dpi=160,bbox_inches='tight');plt.close(fig)
core=q[q.zone_id=='Z01'].sort_values('year');fig,ax=plt.subplots(figsize=(9,4.5));xx=np.arange(4);bottom=np.zeros(4)
for j,c in enumerate(colors):
 val=core[f'quality_{j}_pct'].values;ax.bar(xx,val,bottom=bottom,color=c,label=['No observation','1–2 valid dates','3–4 valid dates','≥5 valid dates'][j]);bottom+=val
ax.set_xticks(xx,core.year.astype(int));ax.set_ylim(0,100);ax.set_ylabel('Mining core area (%)');ax.set_title('Observation quality in historical mining core',loc='left',weight='bold');ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.13),ncol=4,fontsize=8);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False);fig.tight_layout();fig.savefig(o/'pilot_core_quality.png',dpi=180,bbox_inches='tight');plt.close(fig)
