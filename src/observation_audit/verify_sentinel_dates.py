from osgeo import gdal
import numpy as np, csv, sys
from pathlib import Path
p=Path(sys.argv[1])
with open(p/'M01_S2_Acquisition_Dates_2019_2025.csv') as f:
 rows=list(csv.DictReader(f))
lookup={(int(float(r['year'])),int(float(r['month']))):int(r['available_dates']) for r in rows}
assert len(rows)==len(lookup)==84
nviol=0
for path in sorted(p.glob('M01_S2_Monthly_Count_*.tif')):
 y=int(path.stem[-4:]); a=gdal.Open(str(path)).ReadAsArray()
 for m in range(1,13):
  b=a[m-1]; v=b[b!=65535]
  bad=np.count_nonzero(v>lookup[y,m]);nviol+=bad
  assert bad==0, (y,m,bad)
print('Date-bound audit: 84 monthly raster bands; violations:',nviol)
print('Scene count:',sum(int(r['scene_count']) for r in rows))
print('Unique acquisition dates:',sum(int(r['available_dates']) for r in rows))
