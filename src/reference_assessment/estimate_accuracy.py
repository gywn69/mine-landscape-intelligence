#!/usr/bin/env python3
"""Area-adjusted validation with stratified SRS without replacement.
python estimate_accuracy.py --master MASTER.csv --labels adjudicated_labels.csv --out DIR
No third-party dependencies. Input labels YES/NO/UNKNOWN. No accuracy published with unresolved targets.
"""
import argparse,csv,collections,math,json
from pathlib import Path
def read(p):
 with open(p,newline='') as f:return list(csv.DictReader(f))
def save(p,rows):
 with open(p,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 p=argparse.ArgumentParser()
 for k in ['master','labels','out']:p.add_argument('--'+k,required=True)
 a=p.parse_args();o=Path(a.out);o.mkdir(parents=True,exist_ok=True)
 master=read(a.master);labels=read(a.labels);ld={r['sample_id']:r for r in labels};md={r['sample_id']:r for r in master}
 assert len(md)==len(master) and len(ld)==len(labels) and set(ld)==set(md),'Missing/duplicate/unknown sample IDs'
 strata=collections.defaultdict(list)
 for m in master:
  r=ld[m['sample_id']];rb=(r['ref_rebound'] or 'UNKNOWN').strip().upper();rp=(r['ref_persistent'] or 'UNKNOWN').strip().upper()
  assert rb in ['YES','NO','UNKNOWN'] and rp in ['YES','NO','UNKNOWN'],f"Invalid label {m['sample_id']}"
  assert not (rp=='YES' and rb!='YES'),f"Persistent YES requires rebound YES: {m['sample_id']}"
  assert not (rb=='NO' and rp=='YES'),f"Inconsistent label: {m['sample_id']}"
  if rb!='UNKNOWN' or rp!='UNKNOWN':
   assert r['reviewer_id'].strip() and r['reference_quality'].strip().upper() in ['HIGH','MEDIUM'],f"Missing reviewer or suitable evidence quality: {m['sample_id']}"
   assert r['reference_source_early'].strip() and r['reference_date_early'].strip() and r['reference_source_late'].strip() and r['reference_date_late'].strip(),f"Missing historical/later reference provenance: {m['sample_id']}"
  strata[m['stratum']].append(dict(m,ref_rebound=rb,ref_persistent=rp))
 for h,rows in strata.items():
  assert len(rows)==int(rows[0]['n_h']) and all(r['N_h']==rows[0]['N_h'] and r['n_h']==rows[0]['n_h'] for r in rows),f'Broken design {h}'
 def run(zone,group,target):
  N=sum(int(rows[0]['N_h']) for rows in group.values());A=N*.09
  def est(fn):
   mean=var=0.
   for rows in group.values():
    Nh=int(rows[0]['N_h']);nh=len(rows);w=Nh/N;x=[float(fn(r)) for r in rows];avg=sum(x)/nh
    mean+=w*avg
    if nh>1:
     s2=sum((v-avg)**2 for v in x)/(nh-1);var+=w*w*(1-nh/Nh)*s2/nh
   return mean,math.sqrt(max(0,var))
  ref='ref_'+target;mp='map_'+target
  yes,se=est(lambda r:r[ref]=='YES');unk,use=est(lambda r:r[ref]=='UNKNOWN');upper,upper_se=est(lambda r:r[ref]!='NO')
  un=sum(r[ref]=='UNKNOWN' for rows in group.values() for r in rows)
  area.append(dict(zone=zone,target=target,frame_pixels=N,frame_area_ha=A,sample_n=sum(map(len,group.values())),unknown_samples=un,weighted_unknown_pct=100*unk,lower_area_ha=A*yes,upper_area_ha=A*upper,lower_bound_sampling_se_ha=A*se,upper_bound_sampling_se_ha=A*upper_se,adjusted_area_ha=A*yes if un==0 else '',adjusted_area_sampling_se_ha=A*se if un==0 else '',ci95_low_ha=max(0,A*(yes-1.96*se)) if un==0 else '',ci95_high_ha=min(A,A*(yes+1.96*se)) if un==0 else '',status='COMPLETE' if un==0 else 'UNRESOLVED_LABELS_NO_FINAL_ESTIMATE'))
  for m in ['POS','NEG','REVIEW']:
   for r in ['YES','NO','UNKNOWN']:
    v,err=est(lambda x:x[mp]==m and x[ref]==r)
    matrix.append(dict(zone=zone,target=target,map_decision=m,reference=r,area_proportion=v,area_ha=A*v,area_sampling_se_ha=A*err))
  coverage,_=est(lambda r:r[mp]!='REVIEW')
  def ratio(nfun,dfun):
   num,_=est(nfun);den,_=est(dfun)
   if den<=0:return ('','','')
   value=num/den;_,res_se=est(lambda r:float(nfun(r))-value*float(dfun(r)));s=res_se/den
   return value,max(0,value-1.96*s),min(1,value+1.96*s)
  specs=[
   ('UA_positive',lambda r:r[mp]=='POS' and r[ref]=='YES',lambda r:r[mp]=='POS'),
   ('UA_negative',lambda r:r[mp]=='NEG' and r[ref]=='NO',lambda r:r[mp]=='NEG'),
   ('PA_positive_full_domain',lambda r:r[mp]=='POS' and r[ref]=='YES',lambda r:r[ref]=='YES'),
   ('PA_negative_full_domain',lambda r:r[mp]=='NEG' and r[ref]=='NO',lambda r:r[ref]=='NO'),
   ('OA_classified_subset',lambda r:(r[mp]=='POS' and r[ref]=='YES') or (r[mp]=='NEG' and r[ref]=='NO'),lambda r:r[mp]!='REVIEW'),
   ('correct_fraction_full_domain',lambda r:(r[mp]=='POS' and r[ref]=='YES') or (r[mp]=='NEG' and r[ref]=='NO'),lambda r:True)]
  for metric,nfun,dfun in specs:
   v,l,h=ratio(nfun,dfun) if un==0 else ('','','')
   accuracy.append(dict(zone=zone,target=target,metric=metric,value=v,ci95_low=l,ci95_high=h,classification_coverage=coverage,status='COMPLETE' if un==0 else 'BLOCKED_UNRESOLVED_REFERENCE'))
 area=[];matrix=[];accuracy=[]
 for zone in ['Z00','Z01','Z02','Z03']:
  group={k:v for k,v in strata.items() if zone=='Z00' or v[0]['zone']==zone}
  for target in ['rebound','persistent']:run(zone,group,target)
 save(o/'adjusted_area.csv',area);save(o/'area_weighted_matrix.csv',matrix);save(o/'accuracy_metrics.csv',accuracy)
 print(json.dumps(dict(samples=len(master),complete_targets=sum(r['status']=='COMPLETE' for r in area),target_zone_pairs=len(area),message='No final accuracy for unresolved reference labels.'),indent=2))
if __name__=='__main__':main()
