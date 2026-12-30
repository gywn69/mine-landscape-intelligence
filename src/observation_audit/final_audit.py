import pandas as pd,numpy as np,sys
from pathlib import Path
p=Path(sys.argv[1]);o=Path(sys.argv[2])
l=pd.concat([pd.read_csv(x) for x in sorted(p.glob('M01_Seasonal_Windows_Landsat*.csv'))],ignore_index=True)
m=pd.concat([pd.read_csv(x) for x in sorted(p.glob('M01_Monthly_Observation_Landsat*.csv'))],ignore_index=True)
s=pd.read_csv(o/'sentinel_stats.csv');d=pd.read_csv(p/'M01_S2_Acquisition_Dates_2019_2025.csv');r=pd.read_csv(p/'M01_CHIRPS_Monthly_2000_2025.csv');a=pd.read_csv(p/'M01_Annual_Data_Audit_2000_2026.csv')
for name,x,cols in [('Landsat seasonal',l,['year','window_id','zone_id']),('Landsat monthly',m,['year','month','zone_id']),('S2 date',d,['year','month']),('rainfall',r,['year','month']),('S2 stats',s,['year','type','start_month','end_month','zone_id'])]:
 print(name,x.shape,'missing',x.isna().sum().sum(),'duplicate',x.duplicated(cols).sum())
 if 'coverage_1_pct' in x:
  bad=~((x.coverage_1_pct>=x.coverage_3_pct-1e-8)&(x.coverage_3_pct>=x.coverage_5_pct-1e-8)&(x.coverage_5_pct>=x.coverage_10_pct-1e-8)&(x.coverage_10_pct>=-1e-8)&(x.coverage_1_pct<=100+1e-8))
  print('invalid coverage',bad.sum())
print('s2 scene/date count',d.scene_count.sum(),d.available_dates.sum(), 'negative or invalid',((d.available_dates>d.scene_count)|(d.available_dates<0)).sum())
print('rainfall correct days',sum(r.available_days==r.expected_days))
# Check all Landsat windows against monthly linear aggregation
diffs=[];datediffs=[]
for v in l.itertuples():
 sub=m[(m.year==v.year)&(m.zone_id==v.zone_id)&m.month.between(v.start_month,v.end_month)]
 diffs.append(abs(sub.observations.sum()-v.observations))
 datediffs.append(abs(sub.available_dates.sum()-v.available_dates))
print('Landsat seasonal monthly sum max abs diff',max(diffs),'date max diff',max(datediffs))
print('Land annual dates and obs exceed check',sum(m.observations>m.available_dates+1e-8),sum(l.observations>l.available_dates+1e-8))
print('S2 monthly max audit separate GDAL')
# rank
def rank(x):
 return x.groupby('window_id').agg(mean3=('coverage_3_pct','mean'),min3=('coverage_3_pct','min'),mean5=('coverage_5_pct','mean'),min5=('coverage_5_pct','min'),meanobs=('observations','mean'),p10_3=('coverage_3_pct',lambda v: np.percentile(v,10))).sort_values(['min3','mean3'],ascending=False).round(2)
ls=l[(l.duration_months==4)&(l.zone_id!='Z00')];ss=s[(s.type=='season')&(s.zone_id!='Z00')]
groups={'landsat_historical':ls[ls.year<=2013],'landsat_modern':ls[ls.year>=2014],'landsat_all':ls,'landsat_overlap':ls[ls.year.between(2019,2025)],'sentinel_overlap':ss,'combined_overlap':pd.concat([ls[ls.year.between(2019,2025)],ss])}
for n,x in groups.items():
 print(n,rank(x).to_string());rank(x).to_csv(o/f'{n}_seasonal_ranking.csv')
for name,x in [('historical',l[(l.year<=2013)&(l.window_id=='Annual')]),('modern',l[(l.year>=2014)&(l.window_id=='Annual')]),('sentinel',s[s.type=='annual'])]:
 print(name,x.groupby('zone_id')[['observations','coverage_3_pct','coverage_5_pct']].agg(['mean','min']).round(2).to_string())
 print(name,'core annual <70%',x[(x.zone_id=='Z01')&(x.coverage_5_pct<70)][['year','coverage_5_pct','coverage_3_pct']].round(2).to_string(index=False))
print('historic AOI\n',l[(l.window_id=='Annual')&(l.zone_id=='Z00')&(l.year<=2013)][['year','coverage_5_pct','coverage_3_pct','observations']].round(2).to_string(index=False))
print('S2 2025',s[(s.year==2025)&(s.type=='annual')][['zone_id','observations','coverage_5_pct','coverage_3_pct']].round(2).to_string(index=False))
l.to_csv(o/'landsat_seasonal_2000_2025.csv',index=False);m.to_csv(o/'landsat_monthly_2000_2025.csv',index=False)
