#!/usr/bin/env python3
"""Repair exterior zero fill only. Requires GDAL and NumPy.
Usage: python normalize_cube.py --cube DIR --mask pilot_support.tif --out DIR
The supplied mask is the identical support of four validated pilot products.
"""
import argparse
from pathlib import Path
from osgeo import gdal
import numpy as np
gdal.UseExceptions()
p=argparse.ArgumentParser();p.add_argument('--cube',required=True);p.add_argument('--mask',required=True);p.add_argument('--out',required=True);a=p.parse_args()
m=gdal.Open(a.mask); inside=m.ReadAsArray()==1
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
files=sorted(Path(a.cube).glob('M01_Phase13_Spectral_Cube_*.tif'))
assert len(files)==7
for f in files:
    d=gdal.Open(str(f))
    assert d.GetGeoTransform()==m.GetGeoTransform() and d.GetSpatialRef().IsSame(m.GetSpatialRef()) and (d.RasterYSize,d.RasterXSize)==inside.shape
    target=out/f.name
    assert target.resolve()!=f.resolve() and not target.exists(), f'Refusing overwrite: {target}'
    # Preflight each band before creating output.
    for i in range(1,d.RasterCount+1):
        b=d.GetRasterBand(i);v=b.ReadAsArray()
        assert b.GetNoDataValue()==-32768 and b.DataType==gdal.GDT_Int16
        assert np.all(v[~inside]==0), f'Unexpected exterior values: {f}:{i}'
    r=gdal.GetDriverByName('GTiff').Create(str(target),d.RasterXSize,d.RasterYSize,d.RasterCount,gdal.GDT_Int16,options=['COMPRESS=DEFLATE','PREDICTOR=2','TILED=YES','BIGTIFF=IF_SAFER'])
    r.SetGeoTransform(d.GetGeoTransform());r.SetProjection(d.GetProjection());r.SetMetadata(d.GetMetadata())
    for i in range(1,d.RasterCount+1):
        b=d.GetRasterBand(i);v=b.ReadAsArray();v[~inside]=-32768
        rb=r.GetRasterBand(i);rb.SetNoDataValue(-32768);rb.SetDescription(b.GetDescription());rb.SetMetadata(b.GetMetadata());rb.WriteArray(v)
    r.FlushCache();r=None
    print('Normalized',f.name,flush=True)
