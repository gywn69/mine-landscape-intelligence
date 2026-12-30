from pathlib import Path
import sys,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Rectangle
from osgeo import gdal
p=Path(sys.argv[1]);src=Path(sys.argv[2])
d=gdal.Open(str(src/'monitoring_actions.tif'));a=d.GetRasterBand(1).ReadAsArray();gt=d.GetGeoTransform()
extent=[gt[0]/1000,(gt[0]+d.RasterXSize*gt[1])/1000,(gt[3]+d.RasterYSize*gt[5])/1000,gt[3]/1000]
grid=list(csv.DictReader(open(p/'grid_selection_matrix.csv')))
rows=list(csv.DictReader(open(p/'capacity_scenarios.csv')))
colors=['#B14B38','#237D78']
fig=plt.figure(figsize=(15.8,8),facecolor='white')
gs=fig.add_gridspec(2,3,width_ratios=[1,1,.95],height_ratios=[1,.3],left=.075,right=.97,top=.78,bottom=.12,wspace=.25,hspace=.24)
for i,st in enumerate(['area_only','diversified']):
 ax=fig.add_subplot(gs[0,i]);image=np.where(a<1,0,np.where(a==1,2,1))
 ax.imshow(image,extent=extent,cmap=ListedColormap(['white','#edf1ef','#bdc7c4']),norm=BoundaryNorm(np.arange(-.5,3.5),3),interpolation='nearest')
 for r in grid:
  if int(r[f'k50_{st}']):
   x=(gt[0]+int(r['col'])*gt[1])/1000;y=(gt[3]+min(int(r['row'])+20,d.RasterYSize)*gt[5])/1000
   ax.add_patch(Rectangle((x,y),min(20,d.RasterXSize-int(r['col']))*.03,min(20,d.RasterYSize-int(r['row']))*.03,facecolor=colors[i],edgecolor=colors[i],linewidth=.25,alpha=.84))
 ax.set_title(['Area maximization','Spatial diversification'][i],loc='left',fontweight='bold',fontsize=13,pad=13)
 ax.set_xticks([540,550,560]);ax.set_yticks([60,70,80]);ax.tick_params(labelsize=9);ax.set_xlabel('Easting (km)',fontsize=9)
 if i==0:ax.set_ylabel('Northing (km)',fontsize=9)
 else:ax.set_yticklabels([])
 ax.set_xlim(extent[:2]);ax.set_ylim(extent[2:])
 sub=[r for r in rows if int(r['capacity'])==50 and r['strategy']==st][0]
 tx=fig.add_subplot(gs[1,i]);tx.axis('off')
 tx.text(0,.8,f"{int(sub['hotspots_represented'])} hotspots represented",fontsize=14,weight='bold',color=colors[i])
 tx.text(0,.42,f"{float(sub['decline_ha']):,.0f} ha decline signal enclosed",fontsize=11,color='#253b44')
 tx.text(0,.1,'50 selected cells  •  equal unit effort',fontsize=10,color='#56686b')
ax=fig.add_subplot(gs[:,2])
budgets=[25,50,100];x=np.arange(3);wid=.32
for i,st in enumerate(['area_only','diversified']):
 vals=[int(next(r['hotspots_represented'] for r in rows if int(r['capacity'])==k and r['strategy']==st)) for k in budgets]
 bars=ax.bar(x+(i-.5)*wid,vals,width=wid,color=colors[i],label=['Area-only','Diversified'][i])
 ax.bar_label(bars,padding=3,fontsize=10)
ax.set_xticks(x,budgets);ax.set_ylim(0,54);ax.set_ylabel('Distinct hotspots represented');ax.set_xlabel('Monitoring capacity (cells)')
ax.set_title('Diversification benefit',loc='left',weight='bold',fontsize=13,pad=13);ax.legend(loc='upper left',frameon=False)
ax.set_axisbelow(True);ax.yaxis.grid(True,alpha=.2);ax.spines[['top','right']].set_visible(False)
fig.text(.075,.93,'SANGATTA MINE LANDSCAPE',fontsize=11,weight='bold',color='#237D78')
fig.text(.075,.867,'More distinct hotspots within the same monitoring capacity',fontsize=22,weight='bold',color='#17313b')
fig.text(.075,.035,'Gray: recent dual-index decline footprint. Colored cells: selected monitoring units. Hotspot ≥ 25 connected pixels; representation ≥ 9 overlapping pixels. Screening, not verified mine impact or a field route.',fontsize=9,color='#54686c')
fig.savefig(p/'spatial_optimization.png',dpi=180,bbox_inches='tight',pad_inches=.18)
