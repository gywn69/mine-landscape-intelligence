from pathlib import Path
import csv
import numpy as np
from osgeo import gdal,ogr,osr
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
p=Path(__file__).parent
d=gdal.Open(str(p/'trajectory_classes_mmu9.tif'));a=d.ReadAsArray();gt=d.GetGeoTransform();ex=[gt[0],gt[0]+d.RasterXSize*gt[1],gt[3]+d.RasterYSize*gt[5],gt[3]]
dic=list(csv.DictReader(open(p/'class_dictionary.csv')))
names=['No qualifying loss / variable','Low observed variability','Uncorroborated loss','Corroborated loss / no NBR rebound','Uncorroborated rebound','Corroborated rebound','Persistent rebound','Later NBR loss','Insufficient evidence','Small patch review']
c=[r['color'] for r in dic];cm=ListedColormap(c);cm.set_bad('#ffffff');norm=BoundaryNorm(np.arange(-.5,10.5),len(c))
fig,ax=plt.subplots(figsize=(12,8.6),layout='constrained');ax.imshow(np.ma.masked_equal(a,255),extent=ex,origin='upper',cmap=cm,norm=norm,interpolation='nearest')
z=ogr.Open(str(p/'study_zones.geojson'));layer=z.GetLayer();src=layer.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);dst=d.GetSpatialRef();dst.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);tr=osr.CoordinateTransformation(src,dst)
def rings(g):
 if g.GetGeometryName() in ['POLYGON','MULTIPOLYGON','GEOMETRYCOLLECTION']:
  for i in range(g.GetGeometryCount()):yield from rings(g.GetGeometryRef(i))
 else:
  if g.GetPointCount():yield np.array(g.GetPoints())[:,:2]
for f in layer:
 if f['zone_id'] not in ['Z00','Z01']:continue
 g=f.GetGeometryRef().Clone();g.Transform(tr)
 for xy in rings(g):ax.plot(xy[:,0],xy[:,1],color='#263542',linewidth=.8 if f['zone_id']=='Z01' else 1.1,ls='--' if f['zone_id']=='Z01' else '-',alpha=.8)
ax.annotate('N',xy=(ex[1]-1900,ex[3]-1200),xytext=(ex[1]-1900,ex[3]-3800),arrowprops=dict(arrowstyle='-|>',lw=1.4,color='#263542'),ha='center',fontsize=12,fontweight='bold')
xx=ex[0]+1400;yy=ex[2]+1800;ax.plot([xx,xx+5000],[yy,yy],color='#263542',lw=3);ax.text(xx+2500,yy+450,'5 km',ha='center',fontsize=9,color='#263542')
ax.set(xlabel='Easting (m) — UTM 50N\nSpectral candidates only — not validated reclamation or mine boundaries.',ylabel='Northing (m)',xlim=ex[:2],ylim=ex[2:]);ax.ticklabel_format(style='plain',axis='both');ax.set_aspect('equal')
handles=[Patch(facecolor=col,label=n) for col,n in zip(c,names)]
from matplotlib.lines import Line2D
handles.extend([Line2D([0],[0],color='#263542',ls='-',label='AOI'),Line2D([0],[0],color='#263542',ls='--',label='Historical mining core')])
ax.legend(handles=handles,bbox_to_anchor=(1.03,1),loc='upper left',frameon=False,fontsize=9,title='Trajectory candidate class')
ax.set_title('Multi-index trajectory screening\nSangatta · Landsat 2000–2025 · Q3 baseline · MMU 0.81 ha',loc='left',fontsize=15,fontweight='bold')

fig.savefig(p/'trajectory_map.png',dpi=180)
