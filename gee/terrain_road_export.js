// Terrain and road-proximity inputs
// One fixed-grid export; no imported AOI asset required.
// Input frame: 30 m, EPSG:32650, 995 x 996 cells, native analysis grid.
var FOLDER = 'Mine_Landscape_Intelligence';
var NAME = 'M01_Phase43_Terrain_Road_30m';
var CRS = 'EPSG:32650';
var PIXEL = 30;
var PAD = 200;  // 6 km around the previous raster
var NODATA = -9999;
var X0 = 538980;
var Y0 = 84420;
var W = 995;
var H = 996;
var xmin = X0 - PAD * PIXEL;
var ymax = Y0 + PAD * PIXEL;
var xmax = X0 + (W + PAD) * PIXEL;
var ymin = Y0 - (H + PAD) * PIXEL;
var transform = [PIXEL, 0, xmin, 0, -PIXEL, ymax];
var region = ee.Geometry.Rectangle(
  [xmin, ymin, xmax, ymax], ee.Projection(CRS), false
);

// Copernicus GLO-30 DSM, version 2024_1 (historical surface data).
var demCollection = ee.ImageCollection('COPERNICUS/DEM/GLO30_2024_1')
  .filterBounds(region)
  .select(['DEM', 'HEM', 'EDM', 'FLM', 'WBM']);
var nativeProjection = demCollection.first().select('DEM').projection();
var terrain = demCollection.mosaic()
  .setDefaultProjection(nativeProjection)
  .rename(['ELEVATION_M', 'HEIGHT_ERROR_M', 'EDIT_MASK',
           'FILL_MASK', 'WATER_MASK']);

// GRIP4 mapped road geometries (historical, not for navigation).
var roads = ee.FeatureCollection(
  'projects/sat-io/open-datasets/GRIP4/South-East-Asia'
).filterBounds(region);

// 0 = no mapped road pixel, 1 = mapped road pixel.
// Zero does NOT prove absence of a private or unrecorded mine road.
var roadMask = ee.Image.constant(0).toByte()
  .setDefaultProjection(CRS, transform)
  .paint(roads, 1, 1)
  .rename('ROAD_MASK');

var output = terrain.addBands(roadMask)
  .toFloat()
  .unmask(NODATA, false)
  .clip(region);

print('Terrain and road-proximity export initialized');
print('Expected width:', W + 2 * PAD);
print('Expected height:', H + 2 * PAD);
print('Export CRS:', CRS);
print('Export transform:', transform);
print('Bands in order:', output.bandNames());
print('DEM tile count:', demCollection.size());
print('GRIP4 feature count in buffered extent:', roads.size());
Map.centerObject(region, 10);
// No expensive map layers: run only one task.

Export.image.toDrive({
  image: output,
  description: NAME,
  folder: FOLDER,
  fileNamePrefix: NAME,
  region: region,
  crs: CRS,
  crsTransform: transform,
  maxPixels: 1e8,
  fileFormat: 'GeoTIFF',
  formatOptions: {
    cloudOptimized: true,
    noData: NODATA
  }
});
