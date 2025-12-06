var cfg = {
  startYear: 1990,
  endYear: 2023,
  startDay: '06-20',
  endDay: '09-20',
  index: 'NBR'
};

var paths = {
  aoi: 'users/username/aoi_sarawak',
  outChangeAsset: 'users/username/landtrendr/lt_nbr_change_1990_2023'
};

var maskThese = ['cloud', 'shadow', 'snow', 'water'];

var runParams = { 
  maxSegments:            6,
  spikeThreshold:         0.9,
  vertexCountOvershoot:   3,
  preventOneYearRecovery: true,
  recoveryThreshold:      0.25,
  pvalThreshold:          0.05,
  bestModelProportion:    0.75,
  minObservationsNeeded:  6
};

var changeParams = {
  delta:  'loss',
  sort:   'greatest',
  year:   {checked: true, start: 1986, end: 2023},
  mag:    {checked: true, value: 200, operator: '>'},
  dur:    {checked: true, value: 4,   operator: '<'},
  preval: {checked: true, value: 300, operator: '>'},
  mmu:    {checked: true, value: 11}
};

var ltgee = require('users/emaprlab/public:Modules/LandTrendr.js');

var aoi = ee.FeatureCollection(paths.aoi).geometry();

changeParams.index = cfg.index;

var lt = ltgee.runLT(
  cfg.startYear,
  cfg.endYear,
  cfg.startDay,
  cfg.endDay,
  aoi,
  cfg.index,
  [],
  runParams,
  maskThese
);

var changeImg = ltgee
  .getChangeMap(lt, changeParams)
  .clip(aoi)
  .toFloat();

var palette = ['#9400D3', '#4B0082', '#0000FF', '#00FF00', '#FFFF00', '#FF7F00', '#FF0000'];

var yodVizParms = {
  min: cfg.startYear,
  max: cfg.endYear,
  palette: palette
};

var magVizParms = {
  min: 200,
  max: 800,
  palette: palette
};

Map.centerObject(aoi, 9);
Map.addLayer(changeImg.select(['mag']), magVizParms, 'LT_NBR_mag_1990_2023');
Map.addLayer(changeImg.select(['yod']), yodVizParms, 'LT_NBR_yod_1990_2023');

Export.image.toAsset({
  image: changeImg,
  description: 'lt_nbr_change_1990_2023',
  assetId: paths.outChangeAsset,
  region: aoi,
  scale: 30,
  crs: 'EPSG:4326',
  maxPixels: 1e13
});

print('Bands in changeImg:', changeImg.bandNames());
