// Observation-threshold sensitivity.
// Run Q1 and Q5 on the exact baseline LandTrendr input asset. Do not change LT parameters.
var ASSET_ID = 'projects/YOUR_PROJECT/assets/M01_Phase21_LT_Input_2000_2025';
var DRIVE_FOLDER = 'Mine_Landscape_Intelligence';
var RUN_MODE = 'FULL';  // FULL or PILOT
var JOBS = {
  1: ['NW', 'NE', 'SW', 'SE'],
  5: ['NW', 'NE', 'SW', 'SE']
}; // For a rerun, leave only missing tiles, e.g. {1:['NE'],5:[]}.
var ND = -32768;
var CRS = 'EPSG:32650';
var TX = [30,0,538980,0,-30,84420];
var PROJ = ee.Projection(CRS);
var MAX_SEG = 6;
var MAX_VERT = MAX_SEG + 1;
if (ASSET_ID.indexOf('YOUR_PROJECT') >= 0) throw Error('Paste actual baseline LandTrendr input asset ID');
if (['FULL','PILOT'].indexOf(RUN_MODE) < 0) throw Error('Invalid RUN_MODE');

var input = ee.Image(ASSET_ID);
var support = input.select([0]).eq(1).selfMask().rename('AOI_SUPPORT');
function rect(c0,r0,c1,r1) {
  return ee.Geometry.Rectangle([
    538980+c0*30, 84420-r1*30,
    538980+c1*30, 84420-r0*30
  ], PROJ, false);
}
var full = rect(0,0,995,996);
var tiles = {
  NW: rect(0,0,498,498), NE: rect(498,0,995,498),
  SW: rect(0,498,498,996), SE: rect(498,498,995,996)
};
var pilot = rect(450,450,546,546);
var domain = RUN_MODE === 'PILOT' ? pilot : full;

// Same 53-band asset and quality-mask logic used for Q3.
var rawYears = [], valid = {1:[],3:[],5:[]};
function validMask(raw,n,t) {
  return raw.neq(ND).and(raw.gte(-10000)).and(raw.lte(10000))
    .and(n.gte(t)).unmask(0).updateMask(support).rename('valid');
}
for (var y=2000;y<=2025;y++) {
  var i=1+2*(y-2000);
  var raw=input.select([i]);
  var n=input.select([i+1]);
  [1,3,5].forEach(function(q){valid[q].push(validMask(raw,n,q));});
  rawYears.push(raw.toFloat().multiply(-0.0001).rename('NBR_DIST')
    .set('system:time_start',ee.Date.fromYMD(y,7,1).millis())
    .set('year',y));
}
function sumValid(q) {
  return ee.ImageCollection.fromImages(valid[q]).sum()
    .rename('VALID_YEARS_GE'+q).updateMask(support).toInt16();
}
var n1=sumValid(1),n3=sumValid(3),n5=sumValid(5);
var yearNames=[],nbrNames=[];
for(var v=1;v<=MAX_VERT;v++){
  yearNames.push('VYEAR_'+v);nbrNames.push('VNBR_'+v);
}
function makeModel(q){
  var nSelected=q===1?n1:n5;
  var eligible=nSelected.gte(6);
  var ts=ee.ImageCollection.fromImages(rawYears.map(function(img,k){
    return img.updateMask(valid[q][k]).updateMask(support)
      .clip(domain).updateMask(eligible);
  })).sort('system:time_start');
  // Identical model configuration to baseline Q3 fit.
  var lt=ee.Algorithms.TemporalSegmentation.LandTrendr({
    timeSeries:ts,
    maxSegments:MAX_SEG,
    spikeThreshold:0.9,
    vertexCountOvershoot:3,
    preventOneYearRecovery:true,
    recoveryThreshold:0.25,
    pvalThreshold:0.05,
    bestModelProportion:0.75,
    minObservationsNeeded:6
  });
  var arr=lt.select('LandTrendr');
  var vertices=arr.arrayMask(arr.arraySlice(0,3,4));
  var nVert=vertices.arrayLength(1).unmask(0)
    .rename('N_VERT').updateMask(support);
  var rmse=lt.select('rmse');
  var fitOK=nVert.gte(2).and(nVert.lte(MAX_VERT))
    .and(eligible).and(rmse.mask().unmask(0))
    .rename('FIT_OK').updateMask(support);
  function pack(row,factor,labels){
    return vertices.arraySlice(0,row,row+1).arrayProject([1])
      .multiply(factor).round().arrayPad([MAX_VERT],ND)
      .arraySlice(0,0,MAX_VERT).arrayFlatten([labels])
      .updateMask(fitOK);
  }
  // Preserve 21-band Q3 schema exactly.
  return ee.Image.cat([
    support,n1,n3,n5,fitOK,nVert,
    rmse.multiply(10000).round().rename('RMSE_X10000').updateMask(fitOK),
    pack(0,1,yearNames),pack(2,-10000,nbrNames)
  ]).updateMask(support).clip(domain).unmask(ND,false).toInt32();
}
function queue(q,id,region,result){
  var name='M01_Phase31_LT_NBR_Q'+q+'_'+id;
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
[1,5].forEach(function(q){
  var ids=JOBS[q]||[];
  if(!ids.length)return;
  var result=makeModel(q);
  print('Q'+q+' output bands — expected 21',result.bandNames());
  if(RUN_MODE==='PILOT'){
    queue(q,'PILOT',pilot,result);
  }else{
    ids.forEach(function(id){
      if(!tiles[id])throw Error('Unknown tile '+id);
      queue(q,id,tiles[id],result);
    });
  }
});
print('Input bands — expected 53',input.bandNames().size());
print('Input projection',input.select([0]).projection());
print('Sensitivity: Q1 and Q5 only; Q3 already exported.');
print('Export folder: '+DRIVE_FOLDER);
Map.centerObject(domain,11);
Map.addLayer(n1,{min:10,max:26,palette:['a50026','fee08b','006837']},'Q1 valid years',false);
Map.addLayer(n5,{min:10,max:26,palette:['a50026','fee08b','006837']},'Q5 valid years',false);
Map.addLayer(input.select([51]).multiply(0.0001).updateMask(support),
  {min:-0.3,max:0.8,palette:['8c510a','dfc27d','f6e8c3','80cdc1','01665e']},
  'NBR 2025 input');
print('Observation sensitivity initialized — open Tasks and Run.');
