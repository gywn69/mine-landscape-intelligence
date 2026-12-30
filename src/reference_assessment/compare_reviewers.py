#!/usr/bin/env python3
"""Compare independent blind interpretations; identify disagreements, never auto-adjudicate."""
import argparse,csv
from pathlib import Path
p=argparse.ArgumentParser()
for k in ['a','b','out']:p.add_argument('--'+k,required=True)
x=p.parse_args()
def read(f):
 with open(f,newline='') as z:
  rows=list(csv.DictReader(z));d={r['sample_id']:r for r in rows};assert len(d)==len(rows);return d
a,b=read(x.a),read(x.b);assert set(a)==set(b)
fields=['ref_trajectory','ref_rebound','ref_persistent','mine_attribution']
rows=[]
for k in sorted(a):
 row={'sample_id':k}
 for f in fields:
  row[f+'_A']=a[k][f];row[f+'_B']=b[k][f];row[f+'_agree']=int(bool(a[k][f].strip()) and a[k][f].strip().upper()==b[k][f].strip().upper() and a[k][f].strip().upper()!='UNKNOWN')
 row['needs_adjudication']=int(not all(row[f+'_agree'] for f in fields));rows.append(row)
with open(x.out,'w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('Review required:',sum(r['needs_adjudication'] for r in rows),'of',len(rows))
