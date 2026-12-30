// LandTrendr temporal segmentation
// Input: audited 53-band GeoTIFF (support, NBR/count pairs 2000–2025).
// Upload to GEE Assets as an Image; set SAMPLE pyramiding and -32768 NoData.
// Replace only ASSET_ID with the complete copied ID.
var ASSET_ID = 'projects/YOUR_PROJECT/assets/M01_Phase21_LT_Input_2000_2025';
var DRIVE_FOLDER = 'Mine_Landscape_Intelligence';
var MIN_DATES = 3;             // baseline; 1 and 5 are sensitivity runs
var RUN_MODE = 'FULL';         // 'PILOT' or 'FULL'
var TILE_IDS = ['NW', 'NE', 'SW', 'SE']; // edit only to rerun missing tiles
var ND = -32768;
var CRS = 'EPSG:32650';
var TX = [30, 0, 538980, 0, -30, 84420];
var PROJ = ee.Projection(CRS);
var MAX_SEG = 6;
var MAX_VERT = MAX_SEG + 1;
if ([1,3,5].indexOf(MIN_DATES) < 0) throw Error('MIN_DATES must be 1, 3 or 5');
if (['FULL','PILOT'].indexOf(RUN_MODE) < 0) throw Error('Invalid RUN_MODE');
if (ASSET_ID.indexOf('YOUR_PROJECT') >= 0) throw Error('Paste your actual asset ID');

// Select by position: names can be changed by GeoTIFF ingestion.
var input = ee.Image(ASSET_ID);
var support = input.select([0]).eq(1).selfMask().rename('AOI_SUPPORT');
function rect(c0,r0,c1,r1) {
  return ee.Geometry.Rectangle([
    538980 + c0*30, 84420 - r1*30,
    538980 + c1*30, 84420 - r0*30
  ], PROJ, false);
}
var full = rect(0,0,995,996);
var tiles = {
  NW: rect(0,0,498,498), NE: rect(498,0,995,498),
  SW: rect(0,498,498,996), SE: rect(498,498,995,996)
};
var pilot = rect(450,450,546,546);
var domain = RUN_MODE === 'PILOT' ? pilot : full;

// Read exact audited annual medians and valid unique-date counts.
var images = [];
var support1 = [], support3 = [], support5 = [];
for (var y = 2000; y <= 2025; y++) {
  var i = 1 + 2*(y-2000);
  var raw = input.select([i]);
  var n = input.select([i+1]);
  var sane = raw.neq(ND).and(raw.gte(-10000)).and(raw.lte(10000));
  function valid(t) {
    return sane.and(n.gte(t)).unmask(0).updateMask(support);
  }
  support1.push(valid(1).rename('valid'));
  support3.push(valid(3).rename('valid'));
  support5.push(valid(5).rename('valid'));
  // Disturbance is positive in LandTrendr orientation, so use -NBR.
  var d = raw.toFloat().multiply(-0.0001)
    .updateMask(valid(MIN_DATES)).updateMask(support)
    .clip(domain).rename('NBR_DIST')
    .set('system:time_start', ee.Date.fromYMD(y,7,1).millis())
    .set('year', y);
  images.push(d);
}
function sumValid(list, name) {
  return ee.ImageCollection.fromImages(list).sum()
    .rename(name).updateMask(support).toInt16();
}
var n1 = sumValid(support1,'VALID_YEARS_GE1');
var n3 = sumValid(support3,'VALID_YEARS_GE3');
var n5 = sumValid(support5,'VALID_YEARS_GE5');
var nSelected = MIN_DATES === 1 ? n1 : MIN_DATES === 3 ? n3 : n5;
var eligible = nSelected.gte(6);
var ts = ee.ImageCollection.fromImages(images)
  .sort('system:time_start').map(function(x) {
    return x.updateMask(eligible);
  });

var lt = ee.Algorithms.TemporalSegmentation.LandTrendr({
  timeSeries: ts,
  maxSegments: MAX_SEG,
  spikeThreshold: 0.9,
  vertexCountOvershoot: 3,
  preventOneYearRecovery: true,
  recoveryThreshold: 0.25,
  pvalThreshold: 0.05,
  bestModelProportion: 0.75,
  minObservationsNeeded: 6
});

var arr = lt.select('LandTrendr');
var vertexMask = arr.arraySlice(0,3,4);
var vertices = arr.arrayMask(vertexMask);
var nVert = vertices.arrayLength(1).unmask(0)
  .rename('N_VERT').updateMask(support);
var rmse = lt.select('rmse');
var fitOK = nVert.gte(2).and(nVert.lte(MAX_VERT))
  .and(eligible).and(rmse.mask().unmask(0))
  .rename('FIT_OK').updateMask(support);

// Fixed-width storage: 7 vertex slots, padded with ND.
// Restore original NBR orientation, encode spectral values ×10000.
var yearNames = [], nbrNames = [];
for (var v = 1; v <= MAX_VERT; v++) {
  yearNames.push('VYEAR_'+v);
  nbrNames.push('VNBR_'+v);
}
function pack(row, factor, labels) {
  return vertices.arraySlice(0,row,row+1)
    .arrayProject([1]).multiply(factor).round()
    .arrayPad([MAX_VERT],ND).arraySlice(0,0,MAX_VERT)
    .arrayFlatten([labels]).updateMask(fitOK);
}
var vertexYear = pack(0,1,yearNames);
var vertexNBR = pack(2,-10000,nbrNames);

var result = ee.Image.cat([
  support, n1, n3, n5, fitOK, nVert,
  rmse.multiply(10000).round().rename('RMSE_X10000').updateMask(fitOK),
  vertexYear, vertexNBR
]).updateMask(support).clip(domain)
  .unmask(ND,false).toInt32();

// Cheap metadata and input-only preview; no full-AOI interactive LT reductions.
print('Input bands — expected 53',input.bandNames().size());
print('Input projection — expected EPSG:32650 / 30 m',input.select([0]).projection());
print('Years — expected 26',ts.size());
print('Observation threshold',MIN_DATES);
print('Output bands — expected 21',result.bandNames());
Map.centerObject(domain,11);
Map.addLayer(input.select([51]).multiply(0.0001).updateMask(support),
  {min:-0.3,max:0.8,palette:['8c510a','dfc27d','f6e8c3','80cdc1','01665e']},
  'NBR 2025 input');
Map.addLayer(nSelected,{min:10,max:26,palette:['a50026','fee08b','006837']},
  'Valid years',false);
Map.addLayer(ee.Image().byte().paint(ee.FeatureCollection(
  Object.keys(tiles).map(function(k){return ee.Feature(tiles[k],{tile:k});})
),1,2),{palette:['ffffff']},'Export grid',false);

// Each task outputs all 21 bands, with disjoint exactly aligned tile extents.
function queue(id, region) {
  var name = 'M01_Phase21_LT_NBR_Q'+MIN_DATES+'_'+id;
  Export.image.toDrive({
    image:result,
    description:name,
    fileNamePrefix:name,
    folder:DRIVE_FOLDER,
    region:region,
    crs:CRS,
    crsTransform:TX,
    maxPixels:1e8,
    shardSize:128,
    fileFormat:'GeoTIFF',
    formatOptions:{cloudOptimized:true,noData:ND}
  });
}
if (RUN_MODE === 'PILOT') {
  queue('PILOT',pilot);
} else {
  TILE_IDS.forEach(function(k) {
    if (!tiles[k]) throw Error('Unknown tile '+k);
    queue(k,tiles[k]);
  });
}
print('LandTrendr baseline initialized — open Tasks and Run.');
