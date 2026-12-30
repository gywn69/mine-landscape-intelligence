from pathlib import Path
import sys,pandas as pd,numpy as np,matplotlib.pyplot as plt
o=Path(sys.argv[1]);r=pd.read_csv(o/'cv_metrics.csv')
links=['L5_L7','L7_L8','L9_L8'];labels=['L5 → L7','L7 → L8','L9 → L8'];models=['M0','M1','M2','M3'];colors=['#176B70','#74A99D','#D89642','#B65B51']
fig,ax=plt.subplots(1,2,figsize=(12,4.8),sharey=True)
for axis,zone,title in zip(ax,['all','Z01'],['All audited zones','Historical mining core (Z01)']):
 p=r[(r.zone==zone)&(r.variable=='NBR')].pivot(index='link',columns='model',values='rmse').reindex(links)
 for i,model in enumerate(models):axis.bar(np.arange(3)+(i-1.5)*.18,p[model],.17,label=model,color=colors[i])
 axis.set_xticks(range(3),labels);axis.set_title(title,loc='left',weight='bold');axis.grid(axis='y',alpha=.2);axis.set_axisbelow(True);axis.spines[['top','right']].set_visible(False)
ax[0].set_ylabel('Out-of-fold NBR RMSE');ax[0].set_ylim(0,.19);fig.legend(handles=ax[0].containers,labels=['M0 Identity','M1 Offset','M2 Linear','M3 Robust linear'],loc='lower center',ncol=4,frameon=False)
fig.suptitle('Cross-sensor corrections do not improve NBR consistently',weight='bold',fontsize=15);fig.tight_layout(rect=[0,.10,1,.93]);fig.savefig(o/'nbr_cv_comparison.png',dpi=180);plt.close(fig)
r2=r[(r.zone=='all')&r.variable.isin(['BLUE','GREEN','RED','NIR','SWIR1','SWIR2','NDVI','NBR','NDMI'])]
p=r2.pivot(index=['link','variable'],columns='model',values='rmse');p['change_pct']=(p.M2/p.M0-1)*100
mat=p.change_pct.unstack().reindex(index=links,columns=['BLUE','GREEN','RED','NIR','SWIR1','SWIR2','NDVI','NBR','NDMI'])
fig,ax=plt.subplots(figsize=(10,3.4));im=ax.imshow(mat.values,cmap='RdBu_r',vmin=-40,vmax=40)
for i in range(3):
 for j in range(9):ax.text(j,i,f'{mat.iloc[i,j]:+.1f}%',ha='center',va='center',fontsize=9)
ax.set_xticks(range(9),mat.columns);ax.set_yticks(range(3),labels);ax.axvline(5.5,color='white',lw=3);ax.set_title('Linear correction: reflectance improves, index error may increase',loc='left',weight='bold');fig.colorbar(im,ax=ax,label='RMSE change relative to identity (%)');fig.tight_layout();fig.savefig(o/'linear_rmse_tradeoff.png',dpi=180);plt.close(fig)
