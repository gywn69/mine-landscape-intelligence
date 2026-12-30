#!/usr/bin/env python3
"""Probability sample for M01 Phase 3.2. GDAL+NumPy. Run: python create_sample.py --raster FILE --zones GEOJSON --out DIR"""
import argparse,csv,json
from pathlib import Path
import numpy as np
from osgeo import gdal,ogr,osr
gdal.UseExceptions()
SEED=20261229; TARGET=480; MINIMUM=12; ND=-32768
def csvsave(path,rows,fields=None):
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 p=argparse.ArgumentParser()
 for k in ['raster','zones','out']:p.add_argument('--'+k,required=True)
 a=p.parse_args();o=Path(a.out);blind=o/'01_ANNOTATOR_BLIND';ana=o/'02_ANALYST_ONLY';blind.mkdir(parents=True,exist_ok=True);ana.mkdir(parents=True,exist_ok=True)
 d=gdal.Open(a.raster);gt=d.GetGeoTransform();W,H=d.RasterXSize,d.RasterYSize;assert gt==(538980.,30.,0.,84420.,0.,-30.) and (W,H)==(995,996)
 bm={d.GetRasterBand(i).GetDescription():i for i in range(1,d.RasterCount+1)}
 def band(n):return d.GetRasterBand(bm[n]).ReadAsArray()
 c=band('Q3_CLASS_MMU9').astype(np.int16);raw=band('Q3_CLASS_RAW').astype(np.int16);agreement=band('CLASS_MMU_AGREE_ALL3');reb=band('MMU_REBOUND_MODEL_COUNT');pers=band('PERSISTENT_MODEL_COUNT')
 crs=d.GetSpatialRef();crs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);wgs=osr.SpatialReference();wgs.ImportFromEPSG(4326);wgs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);to_ll=osr.CoordinateTransformation(crs,wgs)
 zd=ogr.Open(a.zones);zl=zd.GetLayer();src=zl.GetSpatialRef();src.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);tr=osr.CoordinateTransformation(src,crs);zs={}
 for f in zl:
  geo=f.GetGeometryRef().Clone();geo.Transform(tr);vd=ogr.GetDriverByName('Memory').CreateDataSource('');vl=vd.CreateLayer('zone',crs,geo.GetGeometryType());ft=ogr.Feature(vl.GetLayerDefn());ft.SetGeometry(geo);vl.CreateFeature(ft)
  rr=gdal.GetDriverByName('MEM').Create('',W,H,1,gdal.GDT_Byte);rr.SetGeoTransform(gt);rr.SetProjection(d.GetProjection());gdal.RasterizeLayer(rr,[1],vl,burn_values=[1]);zs[f['zone_id']]=rr.ReadAsArray().astype(bool)
 zsum=sum(zs[z].astype(np.uint8) for z in ['Z01','Z02','Z03']);assert np.all(zsum==zs['Z00'].astype(np.uint8));assert int(zs['Z00'].sum())==771985 and np.all(c[zs['Z00']]>=0) and np.all(c[zs['Z00']]<=9)
 strata=[]
 for z in ['Z01','Z02','Z03']:
  for k in range(10):
   ix=np.flatnonzero(zs[z]&(c==k));N=len(ix)
   if N:strata.append(dict(zone=z,code=k,ix=ix,N=N,n=min(MINIMUM,N)))
 # Additional fixed sample allocation proportional to sqrt(N), with capped strata.
 remain=TARGET-sum(s['n'] for s in strata);assert remain>=0
 weights=np.sqrt([s['N'] for s in strata])
 while remain:
  chosen=max((i for i,s in enumerate(strata) if s['n']<s['N']),key=lambda i:weights[i]/(strata[i]['n']+1))
  strata[chosen]['n']+=1;remain-=1
 rng=np.random.default_rng(SEED);records=[];frames=[];Ntotal=int(zs['Z00'].sum())
 for s in strata:
  id=f"{s['zone']}_C{s['code']}";N=s['N'];n=s['n'];frames.append(dict(stratum=id,zone=s['zone'],map_class=s['code'],N_h=N,n_h=n,area_ha=N*.09,area_weight=N/Ntotal,inclusion_probability=n/N,design_weight=N/n))
  for idx in rng.choice(s['ix'],size=n,replace=False):
   row,col=divmod(int(idx),W);x=gt[0]+(col+.5)*30;y=gt[3]-(row+.5)*30;lon,lat,_=to_ll.TransformPoint(x,y)
   records.append(dict(stratum=id,zone=s['zone'],map_class=s['code'],raw_class=int(raw[row,col]),map_rebound='POS' if s['code'] in [5,6] else 'REVIEW' if s['code'] in [8,9] else 'NEG',map_persistent='POS' if s['code']==6 else 'REVIEW' if s['code'] in [8,9] else 'NEG',agreement_all3=int(agreement[row,col]),rebound_models=int(reb[row,col]),persistent_models=int(pers[row,col]),N_h=N,n_h=n,pi=n/N,design_weight=N/n,row=row,col=col,easting=x,northing=y,longitude=lon,latitude=lat))
 rng.shuffle(records)
 for i,r in enumerate(records,1):r['sample_id']=f'M01V{i:04d}'
 assert len(records)==TARGET and len({(r['row'],r['col']) for r in records})==TARGET and len({r['sample_id'] for r in records})==TARGET
 assert sum(s['N'] for s in strata)==Ntotal
 csvsave(ana/'sampling_frame.csv',frames);csvsave(ana/'sample_master_DO_NOT_SHOW_ANNOTATORS.csv',records,['sample_id']+[k for k in records[0] if k!='sample_id'])
 minimal=[{k:r[k] for k in ['sample_id','longitude','latitude','easting','northing']} for r in records]
 csvsave(blind/'validation_points_blind.csv',minimal)
 fields=['sample_id','ref_trajectory','ref_rebound','ref_persistent','mine_attribution','loss_start_min_year','loss_start_max_year','rebound_start_min_year','rebound_start_max_year','reference_source_early','reference_date_early','reference_source_mid','reference_date_mid','reference_source_late','reference_date_late','reference_quality','reviewer_id','notes']
 for name in ['reviewer_A.csv','reviewer_B.csv','adjudicated_labels.csv']:
  csvsave(blind/name,[dict(sample_id=r['sample_id'],**{k:'' for k in fields[1:]}) for r in records],fields)
 pts=[];polys=[]
 for r in records:
  props={'sample_id':r['sample_id']};x,y=r['easting'],r['northing']
  pts.append(dict(type='Feature',properties=props,geometry=dict(type='Point',coordinates=[r['longitude'],r['latitude']])))
  corners=[(x-15,y-15),(x+15,y-15),(x+15,y+15),(x-15,y+15),(x-15,y-15)]
  polys.append(dict(type='Feature',properties=props,geometry=dict(type='Polygon',coordinates=[[list(to_ll.TransformPoint(xx,yy)[:2]) for xx,yy in corners]])))
 for name,feat in [('validation_points_blind.geojson',pts),('validation_pixel_footprints_blind.geojson',polys)]:
  (blind/name).write_text(json.dumps(dict(type='FeatureCollection',features=feat),separators=(',',':')))
 kml='<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2"><Document><name>M01 blind validation sample</name>'
 for r in records:kml+=f"<Placemark><name>{r['sample_id']}</name><Point><coordinates>{r['longitude']},{r['latitude']},0</coordinates></Point></Placemark>"
 (blind/'validation_points_blind.kml').write_text(kml+'</Document></kml>')
 print(json.dumps(dict(N=Ntotal,sample_n=len(records),strata=len(strata),seed=SEED,zone_counts={z:sum(r['zone']==z for r in records) for z in ['Z01','Z02','Z03']},class_counts={k:sum(r['map_class']==k for r in records) for k in range(10)},min_n=min(s['n'] for s in strata),max_n=max(s['n'] for s in strata)),indent=2))
if __name__=='__main__':main()
