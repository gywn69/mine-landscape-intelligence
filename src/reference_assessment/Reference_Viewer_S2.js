// M01 Phase 3.2 – blind reference imagery viewer, no map labels.
// Upload 01_ANNOTATOR_BLIND/validation_points_blind.csv as table asset
// (longitude = X, latitude = Y in WGS84). Or upload blind GeoJSON converted to SHP.
// Paste the full actual asset ID below. Do NOT upload the analyst master.
var POINT_ASSET = 'projects/YOUR_PROJECT/assets/M01_Validation_Points_Blind';
if(POINT_ASSET.indexOf('YOUR_PROJECT')>=0)throw Error('Paste actual blind validation table asset ID');
var points=ee.FeatureCollection(POINT_ASSET);
var s2=ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED');
var map1=ui.Map(),map2=ui.Map();
var linker=ui.Map.Linker([map1,map2]);
var id=ui.Textbox({placeholder:'M01V0001',value:'M01V0001'});
var y1=ui.Select({items:['2017','2018','2019','2020','2021','2022','2023','2024','2025'],value:'2019'});
var y2=ui.Select({items:['2017','2018','2019','2020','2021','2022','2023','2024','2025'],value:'2025'});
var msg=ui.Label('Enter blind sample ID, then click Load.');
function maskS2(img){
  var scl=img.select('SCL');
  var good=scl.eq(4).or(scl.eq(5)).or(scl.eq(6));
  return img.updateMask(good).select(['B4','B3','B2','B8','B11'])
    .multiply(0.0001).copyProperties(img,['system:time_start']);
}
function show(year,point,m){
  var start=ee.Date.fromYMD(Number(year),1,1);
  var stop=start.advance(1,'year'),roi=point.buffer(900);
  var c=s2.filterBounds(roi).filterDate(start,stop)
    .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE',80));
  c.size().evaluate(function(n){
    m.layers().reset();
    if(n>0){
      var img=c.map(maskS2).median().clip(roi);
      m.addLayer(img,{bands:['B4','B3','B2'],min:0.02,max:0.3},year+' RGB annual median');
      m.addLayer(img,{bands:['B8','B4','B3'],min:0.02,max:0.4},year+' false colour',false);
    }
    var fp=point.buffer(15,1).bounds(1);
    m.addLayer(ee.Image().byte().paint(ee.FeatureCollection([ee.Feature(fp)]),1,2),{palette:['ffffff']},'Approximate pixel guide');
    m.addLayer(ee.FeatureCollection([ee.Feature(point)]),{color:'ffdd27'},'Blind sample centre');
    m.widgets().reset([ui.Label(year+' | catalog scenes: '+n+' (not clear-scene count)',{position:'top-center'})]);
    m.centerObject(point,15);
  });
}
function load(){
  var sample=id.getValue().trim();
  var subset=points.filter(ee.Filter.eq('sample_id',sample));
  subset.size().evaluate(function(n){
    if(n!==1){msg.setValue('Expected exactly one sample; check sample ID.');return;}
    msg.setValue(sample+' | S2 is independent sensor evidence, not ground truth. Use historical imagery separately.');
    var point=ee.Feature(subset.first()).geometry();
    show(y1.getValue(),point,map1);show(y2.getValue(),point,map2);
  });
}
var panel=ui.Panel([
  ui.Label('M01 – Blind reference viewer',{fontWeight:'bold',fontSize:'18px'}),
  ui.Label('Sample ID'),id,
  ui.Label('Left year'),y1,ui.Label('Right year'),y2,
  ui.Button('Load sample',load),msg,
  ui.Label('Annual medians are only supporting context. For 2000–2016 use dated historical imagery or records; mark UNKNOWN if coverage is inadequate. The exact 30 m UTM pixel footprint is supplied as separate GeoJSON.')
],ui.Panel.Layout.flow('vertical'),{width:'320px'});
ui.root.clear();ui.root.add(ui.SplitPanel(panel,ui.SplitPanel(map1,map2,'horizontal',true),'horizontal',false));
load();
