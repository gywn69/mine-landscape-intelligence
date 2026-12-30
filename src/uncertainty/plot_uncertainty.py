from pathlib import Path
import csv
import numpy as np
from osgeo import gdal
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
p=Path(__file__).parent
d=gdal.Open(str(p/'uncertainty_q1_q3_q5.tif'));bm={d.GetRasterBand(i).GetDescription():i for i in range(1,d.RasterCount+1)}
g=d.GetGeoTransform();ex=[g[0],g[0]+d.RasterXSize*g[1],g[3]+d.RasterYSize*g[5],g[3]]
fig,ax=plt.subplots(1,2,figsize=(13,7.3),layout='constrained')
for i,(name,title,colors,labs) in enumerate([
 ('MMU_REBOUND_MODEL_COUNT','Rebound candidate agreement',['#e9e7df','#e3bb71','#5ba5a3','#155b62'],['0 models','1 model','2 models','3 models']),
 ('PERSISTENT_MODEL_COUNT','Persistent rebound agreement',['#e9e7df','#e3bb71','#5ba5a3','#155b62'],['0 models','1 model','2 models','3 models'])]):
    x=d.GetRasterBand(bm[name]).ReadAsArray();cm=ListedColormap(colors);cm.set_bad('white');ax[i].imshow(np.ma.masked_equal(x,-32768),extent=ex,cmap=cm,norm=BoundaryNorm(np.arange(-.5,4.5),4),interpolation='nearest')
    ax[i].set(title=title,xlabel='UTM 50N Easting (m)',ylabel='Northing (m)');ax[i].ticklabel_format(style='plain');ax[i].tick_params(axis='both',labelsize=8)
    ax[i].legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(colors,labs)],loc='lower right',framealpha=.95,fontsize=9)
    x0=ex[0]+1500;y0=ex[2]+2000;ax[i].plot([x0,x0+5000],[y0,y0],color='#253b44',lw=2.5);ax[i].text(x0+2500,y0+450,'5 km',ha='center',fontsize=8)
fig.suptitle('Agreement across Q1, Q3 and Q5 — not validation probability',fontsize=15,fontweight='bold');fig.savefig(p/'uncertainty_map.png',dpi=180)
