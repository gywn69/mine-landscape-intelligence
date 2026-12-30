from pathlib import Path
import csv,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from osgeo import gdal
out=Path(sys.argv[1])
d=gdal.Open(str(out/'monitoring_actions.tif'))
a=d.GetRasterBand(1).ReadAsArray();z=d.GetRasterBand(13).ReadAsArray();gt=d.GetGeoTransform()
extent=[gt[0]/1000,(gt[0]+d.RasterXSize*gt[1])/1000,(gt[3]+d.RasterYSize*gt[5])/1000,gt[3]/1000]
colors=['#c63c37','#e3a22b','#8c92a0','#267b58','#6eb795','#d6e4df'];names=['Recent decline — investigate','Historical loss — inspect','Evidence gap — resolve','Persistent rebound — monitor','Rebound — track','Other baseline — routine']
rows=[r for r in csv.DictReader(open(out/'action_by_zone.csv')) if r['zone']=='Z00']
fig=plt.figure(figsize=(13.6,7.5),facecolor='white')
gs=fig.add_gridspec(1,2,width_ratios=[1.1,1],left=.07,right=.97,top=.82,bottom=.13,wspace=.17)
ax=fig.add_subplot(gs[0,0]);cmap=ListedColormap(['#f5f5f4']+colors)
ax.imshow(np.where(a<1,0,a),extent=extent,cmap=cmap,norm=BoundaryNorm(np.arange(-.5,7.5),7),interpolation='nearest')
for k in [1,2,3]:
 ax.contour((z==k).astype(int),levels=[.5],extent=extent,origin='upper',colors='#243c45',linewidths=.45,alpha=.7)
ax.set_xlabel('Easting (km)');ax.set_ylabel('Northing (km)');ax.tick_params(labelsize=9)
ax.set_title('Spatial action categories • 30 m',loc='left',fontsize=12,fontweight='bold',pad=10)
ax.annotate('N',xy=(.94,.96),xytext=(.94,.87),xycoords='axes fraction',ha='center',arrowprops={'arrowstyle':'-|>','color':'#1b333b'},color='#1b333b',fontweight='bold')
ax.plot([extent[0]+1,extent[0]+6],[extent[2]+1.1]*2,color='#1b333b',lw=3);ax.text(extent[0]+3.5,extent[2]+1.7,'5 km',ha='center',fontsize=8,color='#1b333b')
bx=fig.add_subplot(gs[0,1]); y=np.arange(6)
pct=[float(r['percent_of_zone']) for r in rows];hect=[float(r['hectares']) for r in rows]
bx.barh(y+.15,pct,color=colors,height=.42);bx.set_ylim(5.55,-.65);bx.set_xlim(0,49);bx.set_yticks([]);bx.set_xlabel('Share of supported AOI (%)');bx.set_title('Operational workload distribution',loc='left',fontsize=12,fontweight='bold',pad=10)
for i,(v,h) in enumerate(zip(pct,hect)):
 bx.text(0,i-.18,names[i],fontsize=10,color='#1b333b',va='bottom',fontweight='medium')
 bx.text(v+.55,i+.15,f'{v:.1f}%  |  {h:,.0f} ha',va='center',fontsize=9,color='#1b333b')
for s in ['top','right','left']:bx.spines[s].set_visible(False)
bx.xaxis.grid(True,alpha=.17);bx.set_axisbelow(True)
fig.text(.07,.935,'SANGATTA MINE LANDSCAPE',fontsize=11,color='#39776e',weight='bold');fig.text(.07,.875,'From spectral trajectories to operational triage',fontsize=21,weight='bold',color='#17313b')
fig.text(.07,.055,'Screening only: Landsat 2019–21 vs 2023–25 • Q1/Q3/Q5 scenario consensus • UTM 50N. Area is landscape extent, not mine ownership or certified reclamation.',fontsize=9,color='#53646b')
fig.savefig(out/'monitoring_actions.png',dpi=180,bbox_inches='tight',pad_inches=.2)
