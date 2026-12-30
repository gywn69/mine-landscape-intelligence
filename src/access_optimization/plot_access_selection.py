from pathlib import Path
import csv,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Rectangle,Patch
from osgeo import gdal
out=Path(sys.argv[1])
d=gdal.Open(str(out/'access_proxy.tif'));b={d.GetRasterBand(i).GetDescription():d.GetRasterBand(i).ReadAsArray() for i in range(1,d.RasterCount+1)}
gt=d.GetGeoTransform();W,H=d.RasterXSize,d.RasterYSize;ext=[gt[0]/1000,(gt[0]+W*30)/1000,(gt[3]-H*30)/1000,gt[3]/1000]
mask=b['RECENT_DECLINE']>=0;decl=b['RECENT_DECLINE']==1;acc=b['CENTRAL_PROXY']==1
img=np.zeros((H,W),np.uint8);img[mask]=1;img[decl]=2;img[decl&acc]=3
rows=list(csv.DictReader(open(out/'grid_access_matrix.csv')));cmp=[r for r in csv.DictReader(open(out/'capacity_comparison.csv')) if r['scenario']=='central' and r['capacity']=='50']
fig=plt.figure(figsize=(15.5,8.0),facecolor='white')
gs=fig.add_gridspec(2,3,width_ratios=[1,1,1.0],height_ratios=[1,.25],left=.055,right=.97,top=.73,bottom=.13,wspace=.22,hspace=.18)
colors=['#BA5D42','#166C71']
for i,st in enumerate(['phase42_diversified','access_diversified']):
 ax=fig.add_subplot(gs[0,i]);ax.imshow(img,extent=ext,cmap=ListedColormap(['white','#eef1ee','#b6b7b8','#79b7a6']),norm=BoundaryNorm(np.arange(-.5,4.5),4),interpolation='nearest')
 for r in rows:
  if int(r[f'k50_{st}']):
   c=int(r['col']);rr=int(r['row']);x=(gt[0]+c*30)/1000;y=(gt[3]-min(rr+20,H)*30)/1000
   ax.add_patch(Rectangle((x,y),min(20,W-c)*.03,min(20,H-rr)*.03,facecolor='none',edgecolor=colors[i],linewidth=1.05))
 ax.set_title(['Spatial-only selection','Access-aware selection'][i],loc='left',weight='bold',fontsize=13,pad=10)
 ax.set_xticks([540,550,560]);ax.set_yticks([60,70,80]);ax.tick_params(labelsize=9)
 ax.set_xlabel('Easting (km)',fontsize=9)
 if i==0:ax.set_ylabel('Northing (km)',fontsize=9)
 else:ax.set_yticklabels([])
 tx=fig.add_subplot(gs[1,i]);tx.axis('off')
 r=next(r for r in cmp if r['strategy']==st)
 tx.text(0,.84,f"{float(r['proxy_decline_ha']):,.0f} ha",fontsize=18,weight='bold',color=colors[i])
 tx.text(0,.48,f"{r['represented_hotspots']} qualified hotspots represented",fontsize=11,color='#253d46')
 tx.text(0,.12,f"{r['cells_with_proxy_decline']} of 50 cells contain proxy decline",fontsize=10,color='#56686b')
bx=fig.add_subplot(gs[:,2]);st=['phase42_area','phase42_diversified','access_area','access_diversified'];labels=['Spatial area','Spatial diversified','Access area','Access diversified'];vals=[float(next(r['proxy_decline_ha'] for r in cmp if r['strategy']==s)) for s in st];hot=[int(next(r['represented_hotspots'] for r in cmp if r['strategy']==s)) for s in st]
bx.barh(np.arange(4),vals,color=['#c5c8c8',colors[0],'#98c7bc',colors[1]],height=.45)
bx.set_yticks([]);bx.set_xlim(0,1850);bx.set_ylim(3.6,-.7);bx.xaxis.grid(True,alpha=.18);bx.set_axisbelow(True);bx.spines[['top','right','left']].set_visible(False);bx.set_xlabel('Proxy-qualified decline inside selected cells (ha)',fontsize=9);bx.set_title('Same workload: 50 cells',loc='left',weight='bold',fontsize=13,pad=10)
for j,(l,v,n) in enumerate(zip(labels,vals,hot)):
 bx.text(0,j-.29,l,va='bottom',fontsize=10,weight='medium',color='#253d46')
 bx.text(v+20,j,f'{v:,.0f} ha',va='center',fontsize=9,color='#253d46')
 bx.text(0,j+.32,f'{n} qualified hotspots',fontsize=9,color='#56686b')
fig.text(.055,.94,'SANGATTA MINE LANDSCAPE',fontsize=11,weight='bold',color='#166C71')
fig.text(.055,.875,'Access-aware screening changes the monitoring allocation',fontsize=22,weight='bold',color='#17313b')
fig.legend(handles=[Patch(facecolor='#79b7a6',label='Proxy-qualified decline'),Patch(facecolor='#b6b7b8',label='Other decline'),Patch(facecolor='none',edgecolor=colors[0],label='Spatial-only selected'),Patch(facecolor='none',edgecolor=colors[1],label='Access-aware selected')],loc='upper left',bbox_to_anchor=(.052,.83),frameon=False,ncol=4,fontsize=9)
fig.text(.055,.045,'Central proxy: slope ≤15°, mapped-road distance ≤1,000 m, historical water excluded. Equal cell effort; not actual access, travel time, safety approval, or mine attribution.',fontsize=9,color='#52686b')
fig.savefig(out/'access_aware_optimization.png',dpi=180,bbox_inches='tight',pad_inches=.18)
