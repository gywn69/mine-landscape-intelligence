// Automated cross-sensor corroboration, 480 locked locations.
var FOLDER='Mine_Landscape_Intelligence';
var RUN_BATCHES=['A','B','C'];
var BATCHES={A:[2019,2020,2021],B:[2022,2023],C:[2024,2025]};
var CRS='EPSG:32650';
var GRID=ee.Projection(CRS,[10,0,0,0,-10,0]);
// Encoded locked UTM grid positions (base36 col,row; four chars per ID).
var PACKED=[
  'd915lq65izoz1zif907q0nfw7spjh11o1rdh50fs299hbfheij4d8qksadjv9oh1he45he5qk8o17blb9tfjbsi33o4zm7nt1obs8728m0osay7di231nhgi',
  'kdd0hipvb9k7l4nkdmifi4jigphxe3dek8288pn1897momccepq5br339yorfsedhjo9lw6pale9exogj728igbij7pkqteagu5wca4rh6aqdd2xjvawgheu',
  'n74b1dh69geyhwjofrbmhj232pksj4cp7u6g4u85p2gtih5dbcjs5qgl528jimae0ff169eq2q8pldovi0eqlvbaeg372oh3bkk20fh3laodbr5khkdydfjq',
  '1ca93g93l9lpbf4qqqdb4akfh7dycbm269l8b2q2e2gz568omq8ib50he5fo0fg573e999ko5cl3fzn5ivj8h267gke5iv5eajecn4fgg5a2ff677djxjyb9',
  'jb1ug66lgfhf2dbvjqou3wbfbd9n7f24dx40en6heafypahxdc4ghoi6bcpodl8sgw4icl929fiz8vijaglv4x9mgplp928za5mtr9g045f9hw52fvn1bb94',
  'puc37j1x72kikxatm65b1aij8p1rr5bsgdm3auq6h6ntnclg3likesla8nh37n65mekxhe5in99z6l4il2kho6di9dny82ohe0k51wht1kbrhphopeh2a60u',
  'aifupiciarcgj65nnd7kgs0uconq7858ez56hg8na66z5xk9h8dah8jaky27id0z6r43k5d54rfxcbj6lqbkjg8i2xjm1vi15j54edky2y5nh579g2qbdae4',
  'ksoxi4fiqrb1jii9jjckau92bk3h8j32km4pnf6rnj4mbrc22jgm437gb2gw9rc2hhm8g150jja6gzlie5ori25rep7q4d8hgphq2qi0esipcw6efyf2a27z',
  'kl4jez6ils9n8soppkc6nucodz3xc0lg5mj37xh881co20k3e05j72i0jy5v654gptjlhuo4nfh68we6h27dpqibh6hx4g9sha9det4ae6av72hea5bwcmno',
  '2ukj9wp2lobnpbak5eoh4ogc2qk5cy5h75a7o4947tgy1xk28f4u41jy9hqvfqbmqodccvgzc6ntesew0kbohqcsnk4oh0hqdsqbf74rdx8c3yevelpdcx3l',
  '8k3xlknmif689x0mgt8b8ul6qvd7e0m71ng21xaqc24qex0p0og0o0f0l3a3rhew0if52vkz1lj7fzl16mim8tpobsmn38ab4h6pbw2yg3gsmjfbhzksdrir',
  'md6t8vnlr1gmn9lt7eeoghpcjmpq6h59gkd273g2h459hh4tg59k5c6rdmlacka9k559fx5cf4ehgf869kdqa711if6y3fa7g4ping7qdic0ky79kb3dgm8g',
  '6fkefg2olpg7okc97jbwatnrl0ok6uixg1pjimkajy4anmf5409c9c57qvee4d9y53hbhoqnddqofzmga2h2nv7udu9a6tahii27g5cj8mfmh957f3j0osjx',
  'ca3h3h6e6a65dbhi4f9sc28wancm3o71le8bappvazazhh487dlz1e8ansevbymmod60c2pdahoj534eaf6616cc6h3ej35p3vbnkqfncfq9mv4enrjk8vph',
  'msi9av4d9t6efbesha8kmqnwbzds1hjma6gdgn1f4f9ui3169akzj9bib41wglii7m2p50muree4ashxg8mqmumxl9ob6ggg33jw5m7teyibg8hpg7iv2ej2',
  'ck1miz4p9iomg8hkkjf0kzb81a8ahs3r0cfdg58ypi86mxj2dobbbj1jjb1vhr55c4cw5x7ybohdga8bh8flhghml3pdq9hagi9reb6rmdntdwp4hvigezqz',
].join('');
if(PACKED.length!==480*4)throw Error('Locked sample encoding error');
var pilot=[];
for(var i=0;i<480;i++){
  var k=i*4;
  var col=parseInt(PACKED.slice(k,k+2),36);
  var row=parseInt(PACKED.slice(k+2,k+4),36);
  var id='M01V'+('0000'+(i+1)).slice(-4);
  pilot.push([id,538995+30*col,84405-30*row]);
}
var core=ee.FeatureCollection(pilot.map(function(p){
  var e=p[1],n=p[2];
  return ee.Feature(ee.Geometry.Rectangle([e-15,n-15,e+15,n+15],CRS,false),
    {sample_id:p[0],center_e:e,center_n:n});
}));
var roi=ee.Geometry.Rectangle([538980,54540,568830,84420],CRS,false);
var S2=ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(roi).filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE',80));
function maskedIndices(im){
  var scl=im.select('SCL');
  var good=scl.eq(4).or(scl.eq(5)).or(scl.eq(6));
  // NDVI 10 m; NBR B8A/B12 both native 20 m.
  var ndvi=im.normalizedDifference(['B8','B4']).rename('NDVI');
  var nbr=im.normalizedDifference(['B8A','B12']).rename('NBR');
  return ndvi.addBands(nbr).updateMask(good).toFloat()
    .copyProperties(im,['system:time_start']);
}
var empty=ee.Image.constant([0,0]).rename(['NDVI','NBR']).toFloat()
  .updateMask(ee.Image.constant(0));
var xy=ee.Image.pixelCoordinates(GRID).rename(['col','row']);
function annual(y){
  var start=ee.Date.fromYMD(y,1,1);
  var c=S2.filterDate(start,start.advance(1,'year')).map(maskedIndices)
    .merge(ee.ImageCollection.fromImages([empty]));
  var vals=c.median().multiply(10000).round().toInt16().unmask(-32768,false);
  var counts=c.count().rename(['NOBS_NDVI','NOBS_NBR']).toInt16().unmask(0,false);
  return xy.addBands(vals).addBands(counts)
    .addBands(ee.Image.constant(y).rename('year').toInt16())
    .sampleRegions({collection:core,properties:['sample_id','center_e','center_n'],
      projection:GRID,tileScale:4,geometries:false});
}
RUN_BATCHES.forEach(function(b){
  var yrs=BATCHES[b];if(!yrs)throw Error('Unknown batch '+b);
  var name='M01_P33_S2_Auto_'+b;
  Export.table.toDrive({collection:ee.FeatureCollection(yrs.map(annual)).flatten(),
    description:name,folder:FOLDER,fileNamePrefix:name,fileFormat:'CSV',
    selectors:['sample_id','year','center_e','center_n','col','row','NDVI','NBR','NOBS_NDVI','NOBS_NBR']});
  print(name+' expected rows: '+480*9*yrs.length);
});
print('480 locked samples; 9 sampling cells each. NBR effective resolution 20 m.');
print('Counts are valid scene observations, not unique acquisition dates.');
