#!/usr/bin/env python3
"""Run core mine landscape local pipeline from the six original export inputs."""
import argparse,hashlib,json,subprocess,sys,zipfile,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def sha256(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def extract(src,dst):
    dst.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(src) as z:
        for member in z.infolist():
            p=(dst/member.filename).resolve()
            if not p.is_relative_to(dst.resolve()):raise ValueError(f'Invalid archive member: {member.filename}')
        z.extractall(dst)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raw',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    p.add_argument('--geo-python',default=sys.executable);p.add_argument('--table-python',default=sys.executable)
    a=p.parse_args();out=a.out.resolve();raw=a.raw.resolve()
    if out.exists() and any(out.iterdir()):p.error('Choose a new empty output directory; source artifacts are never overwritten.')
    out.mkdir(parents=True,exist_ok=True)
    records=[r for r in json.loads((ROOT/'config/input_manifest.json').read_text()) if r['core_required']]
    paths={r['role']:raw/r['filename'] for r in records}
    for r in records:
        f=paths[r['role']]
        if not f.is_file():raise FileNotFoundError(f'Missing input {f}')
        if sha256(f)!=r['sha256']:raise ValueError(f'SHA256 mismatch: {f}')
    log=out/'logs';log.mkdir();stage=out/'staging';stage.mkdir()
    for role in ['landsat_cube','q3_tiles','q1q5_tiles']:extract(paths[role],stage/role)
    def step(name,py,script,*params):
        argv=[py,str(ROOT/script),*map(str,params)]
        print(name,flush=True)
        with (log/(name+'.log')).open('w') as f:subprocess.run(argv,stdout=f,stderr=subprocess.STDOUT,check=True)
    geo=a.geo_python;tab=a.table_python;data=ROOT/'data';s=ROOT/'src'
    (out/'cross_sensor').mkdir()
    step('uncertainty',geo,'src/uncertainty/assess_uncertainty.py','--q3',stage/'q3_tiles','--alternatives',stage/'q1q5_tiles','--cube',stage/'landsat_cube','--pilot',paths['pilot_2011'],'--zones',data/'study_zones.geojson','--out',out/'uncertainty')
    step('cross_sensor_extract',geo,'src/cross_sensor/kit/extract_landsat.py',paths['landsat_cube'],data/'locked_samples.csv',out/'cross_sensor/landsat_annual_2019_2025.csv')
    step('cross_sensor_evaluate',tab,'src/cross_sensor/kit/evaluate_cross_sensor.py',paths['s2_samples'],out/'cross_sensor/landsat_annual_2019_2025.csv',data/'locked_samples.csv',data/'design_weights.csv',out/'cross_sensor')
    step('cross_sensor_summary',tab,'src/cross_sensor/kit/summarize_results.py',out/'cross_sensor',data/'locked_samples.csv')
    monitoring_triage=stage/'monitoring_inputs';monitoring_triage.mkdir()
    for f in list((stage/'landsat_cube').glob('*.tif'))+[out/'uncertainty/uncertainty_q1_q3_q5.tif',data/'study_zones.geojson']:
        # Avoid privileged symlink requirements; copies stay in scratch only.
        shutil.copyfile(f,monitoring_triage/f.name)
    step('monitoring_triage',geo,'src/monitoring_triage/build_monitoring_actions.py','--inputs',monitoring_triage,'--screen',out/'cross_sensor/automated_recent_change_screen.csv','--out',out/'monitoring_triage')
    step('monitoring_plot',geo,'src/monitoring_triage/plot_monitoring_actions.py',out/'monitoring_triage')
    step('spatial_optimization',geo,'src/spatial_optimization/optimize_spatial_selection.py','--input',out/'monitoring_triage','--out',out/'spatial_optimization')
    for r,label in [(0.8,'80'),(0.95,'95')]:
        step('spatial_sweep_'+label,geo,'src/spatial_optimization/optimize_spatial_selection.py','--input',out/'monitoring_triage','--out',out/'spatial_optimization'/('sweep_'+label),'--budgets',50,'--retention',r)
    step('spatial_sweep_summary',geo,'src/spatial_optimization/summarize_sweep.py',out/'spatial_optimization',out/'spatial_optimization/sweep_80',out/'spatial_optimization/sweep_95')
    step('spatial_qa',geo,'src/spatial_optimization/verify_spatial_selection.py',out/'spatial_optimization')
    step('spatial_plot',geo,'src/spatial_optimization/plot_spatial_selection.py',out/'spatial_optimization',out/'monitoring_triage')
    step('access_optimization',geo,'src/access_optimization/optimize_access_selection.py','--terrain',paths['terrain'],'--monitoring',out/'monitoring_triage','--spatial',out/'spatial_optimization','--out',out/'access_optimization')
    step('access_plot',geo,'src/access_optimization/plot_access_selection.py',out/'access_optimization')
    step('core_metric_audit',geo,'tests/verify_metrics.py','--results',out)
    print('Core pipeline complete:',out)
if __name__=='__main__':main()
