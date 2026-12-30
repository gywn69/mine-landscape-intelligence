import csv,sys,json
from pathlib import Path
from osgeo import gdal,ogr,osr
import numpy as np
gdal.UseExceptions()
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
with open(p/'M01_Landsat_Pilot_Metadata.csv') as f: meta={int(r['year']):r for r in csv.DictReader(f)}
paths=sorted(p.glob('M01_Landsat_Pilot_Cube_*.tif'));assert len(paths)==4
ref=gdal.Open(str(paths[0]));gt=ref.GetGeoTransform();w,h=ref.RasterXSize,ref.RasterYSize
srs=osr.SpatialReference();srs.ImportFromWkt(ref.GetProjection());assert srs.GetAuthorityCode(None)=='32650'
src=ogr.Open(str(p/'study_zones.geojson'));layer=src.GetLayer();orig=layer.GetSpatialRef();orig.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);transform=osr.CoordinateTransformation(orig,srs)
zones={}
for f in layer:
 geom=f.GetGeometryRef().Clone();geom.Transform(transform);ds=ogr.GetDriverByName('Memory').CreateDataSource('');ly=ds.CreateLayer('zone',srs,ogr.wkbUnknown);fe=ogr.Feature(ly.GetLayerDefn());fe.SetGeometry(geom);ly.CreateFeature(fe)
 raster=gdal.GetDriverByName('MEM').Create('',w,h,1,gdal.GDT_Byte);raster.SetProjection(ref.GetProjection());raster.SetGeoTransform(gt);gdal.RasterizeLayer(raster,[1],ly,burn_values=[1]);zones[f.GetField('zone_id')]=raster.ReadAsArray().astype(bool)
assert np.all(zones['Z00'].astype('int8')==sum(zones[x].astype('int8') for x in ['Z01','Z02','Z03']))
bands=['BLUE','GREEN','RED','NIR','SWIR1','SWIR2','NDVI','NBR','NDMI','BSI','EVI','NOBS_COMMON','NOBS_NDVI','NOBS_NBR','NOBS_NDMI','NOBS_BSI','NOBS_EVI','NOBS_L5','NOBS_L7','NOBS_L8','NOBS_L9','QUALITY_NBR']
qa=[];spectral=[];correlation=[];summaries=[];maps={}
for f in paths:
 year=int(f.stem[-4:]);m=meta[year];n=int(m['unique_dates']);ds=gdal.Open(str(f));assert ds.GetGeoTransform()==gt and ds.GetProjection()==ref.GetProjection()
 assert ds.RasterCount==22 and ds.RasterXSize==w and ds.RasterYSize==h
 assert all(ds.GetRasterBand(i).GetDescription()==b and ds.GetRasterBand(i).GetNoDataValue()==-32768 and ds.GetRasterBand(i).DataType==gdal.GDT_Int16 for i,b in enumerate(bands,1))
 a=ds.ReadAsArray();d={k:v for k,v in zip(bands,a)};valid=d['NOBS_COMMON']!=-32768;mask=zones['Z00']
 counts=a[11:21];q=d['QUALITY_NBR'];c=d['NOBS_COMMON'];nbr=d['NOBS_NBR']
 qexp=np.select([nbr>=5,nbr>=3,nbr>=1],[3,2,1],default=0)
 sensor_scene_sum=sum(int(m[f'L{x}_scenes']) for x in [5,7,8,9])
 tests={'grid_and_schema':0,'missing_core_count_pixels':int(np.count_nonzero(mask&~valid)), 'quality_mask_mismatch':int(np.count_nonzero((q!=-32768)!=valid)), 'count_mask_mismatch':int(np.count_nonzero((counts!=-32768)!=valid)), 'negative_counts':int(np.count_nonzero(counts[:,valid]<0)), 'count_above_unique_dates':int(np.count_nonzero(counts[:,valid]>n)), 'index_count_above_common':int(np.count_nonzero(counts[1:6,valid]>c[valid])), 'sensor_sum_mismatch':int(np.count_nonzero(counts[6:10,valid].sum(axis=0)!=c[valid])),'quality_flag_mismatch':int(np.count_nonzero(q[valid]!=qexp[valid])), 'sensor_scene_metadata_mismatch':abs(sensor_scene_sum-int(m['raw_scenes'])), 'science_outside_count_mask':int(np.count_nonzero((a[:11]!=-32768)&~valid))}
 for i,band in enumerate(bands[:11]):
  nobs=c if i<6 else d['NOBS_'+band]
  tests['science_count_mask_mismatch_'+band]=int(np.count_nonzero(valid&((d[band]!=-32768)!=(nobs>0))))
  low,high=(-500,12000) if i<6 else ((-10000,15000) if band=='EVI' else (-10000,10000))
  v=d[band][valid&(d[band]!=-32768)]
  tests['spectral_range_violation_'+band]=int(np.count_nonzero((v<low)|(v>high)))
 for sensor in [5,7,8,9]:
  tests[f'sensor_L{sensor}_above_scene_count']=int(np.count_nonzero(d[f'NOBS_L{sensor}'][valid]>int(m[f'L{sensor}_scenes'])))
 for test,v in tests.items():qa.append({'year':year,'test':test,'violations':v})
 print(year,'shape',a.shape,'mask valid',valid.sum(),'center cells',mask.sum(),'export edge excess',np.count_nonzero(valid&~mask),'violations',sum(tests.values()))
 for zone,zm in zones.items():
  z=zm&valid
  row={'year':year,'zone_id':zone,'pixel_count':int(z.sum()),'unique_dates':n}
  for nb in bands[11:21]:row['mean_'+nb]=float(d[nb][z].mean())
  for flag in [0,1,2,3]:row[f'quality_{flag}_pct']=float((q[z]==flag).mean()*100)
  for nb in ['NOBS_COMMON','NOBS_NBR']:
   for thr in [1,3,5]:row[f'{nb}_ge{thr}_pct']=float((d[nb][z]>=thr).mean()*100)
  total=int(c[z].sum())
  for sensor in [5,7,8,9]:row[f'L{sensor}_contrib_pct']=float(d[f'NOBS_L{sensor}'][z].sum()/total*100) if total else 0
  summaries.append(row)
  for band in bands[:11]:
   v=d[band][z&(d[band]!=-32768)]*.0001
   spectral.append({'year':year,'zone_id':zone,'band':band,'valid_pct':float(len(v)/z.sum()*100),'mean':float(v.mean()),'p02':float(np.percentile(v,2)),'median':float(np.median(v)),'p98':float(np.percentile(v,98)),'min':float(v.min()),'max':float(v.max())})
  common=z&(d['NDVI']!=-32768)&(d['NBR']!=-32768)&(d['NDMI']!=-32768)
  cc=np.corrcoef(np.vstack([d[b][common] for b in ['NDVI','NBR','NDMI']]))
  correlation.append({'year':year,'zone_id':zone,'n_pixels':int(common.sum()),'NDVI_NBR':cc[0,1],'NDVI_NDMI':cc[0,2],'NBR_NDMI':cc[1,2]})
 # Light map arrays for figure making, 2x downsample
 for b in ['RED','GREEN','BLUE','NDVI','NBR','QUALITY_NBR']:
  v=d[b][::2,::2].astype('float32');v[(v==-32768)|~mask[::2,::2]]=np.nan
  if b!='QUALITY_NBR':v*=.0001
  maps[f'{year}_{b}']=v
 for r in summaries[-4:]:
  if r['zone_id'] in ['Z00','Z01']:
   print(r['zone_id'],'common mean',round(r['mean_NOBS_COMMON'],3),'NBR avg',round(r['mean_NOBS_NBR'],3),'NBR ≥3',round(r['NOBS_NBR_ge3_pct'],2),'≥5',round(r['NOBS_NBR_ge5_pct'],2),'sensor %',[(x,round(r[f'L{x}_contrib_pct'],2)) for x in [5,7,8,9]])
def write(name,rows):
 with open(out/name,'w',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
write('pilot_validation_tests.csv',qa);write('pilot_zonal_quality.csv',summaries);write('pilot_spectral_statistics.csv',spectral);write('pilot_index_correlations.csv',correlation)
np.savez_compressed(out/'preview_arrays.npz',**maps)
print('Total checks',len(qa),'total violations',sum(r['violations'] for r in qa))
