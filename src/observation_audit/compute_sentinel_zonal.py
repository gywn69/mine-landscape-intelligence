from osgeo import gdal,ogr,osr
import numpy as np,csv,glob,os,json,sys
p=sys.argv[1] if len(sys.argv)>1 else '.'
out=sys.argv[2] if len(sys.argv)>2 else 'sentinel_stats.csv'
gdal.UseExceptions()
ras=sorted(glob.glob(p+'/*tif')); base=gdal.Open(ras[0]); gt=base.GetGeoTransform(); W,H=base.RasterXSize,base.RasterYSize
src=ogr.Open(p+'/study_zones.geojson'); lay=src.GetLayer()
s=lay.GetSpatialRef(); t=osr.SpatialReference();t.ImportFromEPSG(32650);s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER);t.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); trans=osr.CoordinateTransformation(s,t)
design={}
for f in lay:
 gid=f.GetField('zone_id'); geom=f.GetGeometryRef().Clone(); geom.Transform(trans)
 # independent per-zone rasterization for centre pixels and fractional sensitivity
 ds=ogr.GetDriverByName('Memory').CreateDataSource(''); l=ds.CreateLayer('r',t,ogr.wkbUnknown); feat=ogr.Feature(l.GetLayerDefn());feat.SetGeometry(geom);l.CreateFeature(feat)
 def raster(factor):
  m=gdal.GetDriverByName('MEM').Create('',W*factor,H*factor,1,gdal.GDT_Byte);m.SetProjection(base.GetProjection());m.SetGeoTransform((gt[0],gt[1]/factor,0,gt[3],0,gt[5]/factor));gdal.RasterizeLayer(m,[1],l,burn_values=[1]);v=m.ReadAsArray();return v.reshape(H,factor,W,factor).mean(axis=(1,3))
 center=raster(1); frac=raster(5)
 design[gid]=(center,frac,f.GetField('area_km2'),f.GetField('zone_name'))
 print(gid,'geometric km2 (declared)',f.GetField('area_km2'),'center cells',int(center.sum()), 'fractional km2',round(frac.sum()*0.0081,4))
print('partition center:',np.max(np.abs(design['Z00'][0]-sum(design[z][0] for z in ['Z01','Z02','Z03']))))
rows=[];sens=[]
for path in ras:
 d=gdal.Open(path); y=int(path[-8:-4]); a=d.ReadAsArray(); nod=a==65535; mask=~nod[0]
 assert a.shape==(12,H,W) and d.GetGeoTransform()==gt and d.GetProjection()==base.GetProjection()
 assert all(d.GetRasterBand(i).GetDescription()==f'M{i:02}' and d.GetRasterBand(i).GetNoDataValue()==65535 for i in range(1,13))
 print(y,'nodata consistent',np.all(nod==nod[0]),'valid cells',mask.sum(),'AOI mask mismatch',int(np.sum(mask!=design['Z00'][0].astype(bool))),'max monthly',a[:,mask].max(axis=1).tolist(),'annual zone max',a[:,mask].sum(axis=0).max())
 assert np.all(nod==nod[0]); assert all(np.max(a[i,mask]) <= 31 for i in range(12))
 for typ,start,end in [('month',m,m) for m in range(1,13)]+[('season',i,i+3) for i in range(1,10)]+[('annual',1,12)]:
  v=np.where(nod,0,a)[start-1:end].sum(axis=0)
  for gid,(centre,fraction,area,name) in design.items():
   w=centre*mask; wf=fraction*mask
   row={'sensor':'Sentinel-2','year':y,'type':typ,'start_month':start,'end_month':end,'window_id':'Annual' if typ=='annual' else f'M{start:02}-M{end:02}','zone_id':gid,'zone_name':name,'area_km2':area,'observations':float(np.average(v,weights=w))}
   for q in [1,3,5,10]:row[f'coverage_{q}_pct']=float(np.average(v>=q,weights=w)*100)
   rows.append(row)
   sens.append(abs(row['coverage_3_pct']-np.average(v>=3,weights=wf)*100))
print('Max fractional vs center delta coverage3',max(sens),'mean delta',np.mean(sens))
with open(out,'w',newline='') as f:
 writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
