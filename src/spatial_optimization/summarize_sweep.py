import csv,sys
from pathlib import Path
p=Path(sys.argv[1]); rows=[]
for f,r in [(Path(sys.argv[2]),.8),(p,.9),(Path(sys.argv[3]),.95)]:
    m=next(x for x in csv.DictReader((f/'capacity_scenarios.csv').open()) if x['capacity']=='50' and x['strategy']=='diversified')
    s=next(x for x in csv.DictReader((f/'solver_audit.csv').open()) if x['capacity']=='50')
    rows.append(dict(retention_floor=r,capacity=50,hotspots=m['hotspots_represented'],decline_ha=m['decline_ha'],area_retained_pct=m['area_retained_pct'],stage1_status=s['stage1_status'],stage2_status=s['stage2_status']))
with (p/'retention_sensitivity.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
