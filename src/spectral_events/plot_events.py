from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
p=Path(__file__).parent
s=pd.read_csv(p/'threshold_sensitivity.csv'); a=pd.read_csv(p/'annual_primary_event_counts.csv')
labels={'Z01':'Historical mining core','Z02':'Mining context','Z03':'Reference candidate'}
colors={'Z01':'#1b777a','Z02':'#658ba9','Z03':'#d19d55'}
fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
order=['permissive','baseline','conservative']
for z,name in labels.items():
 q=s[s.zone==z].set_index('scenario').loc[order]
 ax[0,0].plot(order,q.loss_pct,marker='o',label=name,color=colors[z],lw=2)
 ax[0,1].plot(order,100*q.pair_pixels/q.zone_pixels,marker='o',label=name,color=colors[z],lw=2)
ax[0,0].set(title='Qualifying spectral loss',ylabel='% of zone',ylim=(0,100));ax[0,1].set(title='Chronologically paired rebound',ylabel='% of zone',ylim=(0,100))
ax[0,0].legend(frameon=False,fontsize=8)
t=a[a.zone=='Z01']
ax[1,0].bar(t.year,t.primary_loss_trough_pixels*.09,color='#ba6b51',label='Primary loss trough')
ax[1,0].set(title='Mining core: primary loss trough',xlabel='Vertex year',ylabel='Candidate pixel area (ha)')
ax[1,1].bar(t.year,t.paired_recovery_start_pixels*.09,color='#1b777a',label='Paired rebound start')
ax[1,1].set(title='Mining core: paired rebound start',xlabel='Vertex year',ylabel='Candidate pixel area (ha)')
for x in ax.ravel():x.spines[['top','right']].set_visible(False);x.grid(axis='y',alpha=.18);x.set_axisbelow(True)
fig.suptitle('Q3 spectral event screening (not validated reclamation)',fontweight='bold')
fig.savefig(p/'event_diagnostics.png',dpi=180)
