"""Portable checks for archived or regenerated key mine landscape evidence. No GIS dependency."""
import argparse,csv,json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def rows(p):
    with p.open(encoding='utf-8') as f:return list(csv.DictReader(f))
def pick(tab,**keys):
    r=[x for x in tab if all(x[k]==str(v) for k,v in keys.items())]
    assert len(r)==1,(keys,len(r))
    return r[0]
def main():
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--archived',action='store_true');g.add_argument('--results',type=Path);a=p.parse_args()
    base=ROOT/'results' if a.archived else a.results
    cross_sensor=base/'cross_sensor'/('results' if a.archived else '')
    tests=[]
    def check(name,ok):
        tests.append(dict(check=name,status='PASS' if bool(ok) else 'FAIL'));assert ok,name
    def eq(x,y,tol=1e-6):return math.isclose(float(x),float(y),rel_tol=tol,abs_tol=tol)
    q=rows(base/'uncertainty/checks.csv');check('Uncertainty audit 398 checks zero violations',len(q)==398 and all(r['status']=='PASS' and int(r['error_count'])==0 for r in q))
    z=pick(rows(base/'uncertainty/agreement_by_zone.csv'),zone='Z00');check('Z00 support 771985',int(z['zone_pixels'])==771985)
    check('All 3 fits within Z00',int(z['all_models_pixels'])==771985)
    check('Unanimous class MMU count',int(z['same_MMU_class_pixels'])==573425)
    annual=rows(cross_sensor/'annual_agreement_metrics.csv')
    for metric,eligible,ref in [('ndvi',3296,.93819530279529),('nbr',3301,.944468)]:
        r=pick(annual,metric=metric,period='2019-2025');check(metric+' eligible pairs',int(r['eligible_pairs'])==eligible);check(metric+' pooled weighted r',eq(r['weight_adjusted_pearson'],ref))
    screen=json.loads((cross_sensor/'screen_summary.json').read_text())['counts']
    check('Cross-sensor screen 480 samples',sum(screen.values())==480)
    check('Cross-sensor screen directions',screen=={'CONSENSUS_STABLE':273,'CROSS_SENSOR_DISAGREEMENT':84,'CONSENSUS_INCREASE':46,'CONSENSUS_DECREASE':44,'CROSS_INDEX_DISAGREEMENT':20,'INSUFFICIENT_PAIRED_COVERAGE':13})
    action=[r for r in rows(base/'monitoring_triage/action_by_zone.csv') if r['zone']=='Z00']
    check('Exclusive operational classes total',sum(int(r['pixels']) for r in action)==771985)
    check('Operational area closure',eq(sum(float(r['hectares']) for r in action),69478.65))
    check('Recent dual-index decline area',int(pick(action,action_code=1)['pixels'])==93347)
    q42=json.loads((base/'spatial_optimization/run_manifest.json').read_text())
    check('Hotspot and planning-cell counts',q42['hotspot_count']==179 and q42['grid_cells']==2017)
    c42=rows(base/'spatial_optimization/capacity_scenarios.csv')
    for k,h1,h2 in [(25,2,16),(50,3,25),(100,6,46)]:
        x=pick(c42,capacity=k,strategy='area_only');y=pick(c42,capacity=k,strategy='diversified')
        check('Spatial optimization: '+str(k)+' capacity & hotspot objective',int(x['selected_cells'])==int(y['selected_cells'])==k and int(x['hotspots_represented'])==h1 and int(y['hotspots_represented'])==h2 and float(y['area_retained_pct'])>=90)
    s42=rows(base/'spatial_optimization/solver_audit.csv');check('Spatial optimization: all solver gaps zero',all(float(r['stage1_gap'])==float(r['stage2_gap'])==0 for r in s42))
    ss=rows(base/'access_optimization/access_sensitivity.csv')
    check('Proxy scenario areas',all(eq(pick(ss,scenario=k)['decline_proxy_ha'],v) for k,v in [('strict',2732.85),('central',5670.45),('broad',7824.78)]))
    c43=rows(base/'access_optimization/capacity_comparison.csv');x=pick(c43,scenario='central',capacity=50,strategy='phase42_diversified');y=pick(c43,scenario='central',capacity=50,strategy='access_diversified')
    check('Access-aware optimization: central 50 baseline and revised qualified area',eq(x['proxy_decline_ha'],960.48) and eq(y['proxy_decline_ha'],1431.18))
    check('Access-aware optimization: central 50 qualified hotspot count',int(x['represented_hotspots'])==19 and int(y['represented_hotspots'])==26)
    check('Access-aware optimization: central 50 qualified cells',int(x['cells_with_proxy_decline'])==41 and int(y['cells_with_proxy_decline'])==50)
    s43=rows(base/'access_optimization/solver_audit.csv');check('Access-aware optimization: all 9 solver optimum and retention constraints',len(s43)==9 and all(float(r['stage1_gap'])==float(r['stage2_gap'])==0 and int(r['selected_proxy_pixels'])>=int(r['required_proxy_pixels']) for r in s43))
    if not a.archived:(base/'metric_audit.json').write_text(json.dumps(tests,indent=2))
    print(f'{len(tests)}/{len(tests)} evidence checks PASS')
if __name__=='__main__':main()
