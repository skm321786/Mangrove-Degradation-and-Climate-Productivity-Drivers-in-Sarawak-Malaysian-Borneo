// LandTrendr configuration
var cfg = {
  startYear: 1990,
  endYear: 2023,
  startDay: '06-20',
  endDay: '09-20',
  index: 'NBR'
};

var paths = {
  aoi: 'users/username/aoi_studyarea',
  mangroveMask: 'users/username/mangrove_mask',
  outChangeAsset: 'users/username/landtrendr/lt_' + cfg.index.toLowerCase() + '_change_' +
                  cfg.startYear + '_' + cfg.endYear
};

// LandTrendr segmentation parameters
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

// Change-mapping parameters (disturbance filtering)
var changeParams = {
  delta:  'loss',
  sort:   'greatest',
  year:   { checked: false, start: cfg.startYear, end: cfg.endYear },
  mag:    { checked: true,  value: 200, operator: '>', dsnr: false },  
  dur:    { checked: true,  value: 4,   operator: '<' },              
  preval: { checked: true,  value: 300, operator: '>' },              
  mmu:    { checked: true,  value: 11 }
};

changeParams.index = cfg.index;

// Load AOI and mask
var aoi = ee.FeatureCollection(paths.aoi).geometry();
var mangroveMask = ee.Image(paths.mangroveMask).gt(0);

// Load LT-GEE module
var ltgee = require('users/emaprlab/public:Modules/LandTrendr.js');

// Cloud/snow/water masking classes in LT-GEE
var maskThese = ['cloud', 'shadow', 'snow', 'water'];

// Run LandTrendr on Landsat NBR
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

// Build change image (year, magnitude, duration, etc.)
var changeImg = ltgee
  .getChangeMap(lt, changeParams)
  .updateMask(mangroveMask)
  .clip(aoi);

// Optional visualisation
var palette = ['#9400D3', '#4B0082', '#0000FF', '#00FF00', '#FFFF00', '#FF7F00', '#FF0000'];

var yodViz = {
  min: cfg.startYear,
  max: cfg.endYear,
  palette: palette
};

var magViz = {
  min: 200,
  max: 800,
  palette: palette
};

Map.centerObject(aoi, 9);
Map.addLayer(changeImg.select('yod'), yodViz, 'LT Year of Disturbance (' + cfg.index + ')');
Map.addLayer(changeImg.select('mag'), magViz, 'LT Magnitude (' + cfg.index + ')');

// Export full change attribute stack to Asset
Export.image.toAsset({
  image: changeImg,
  description: 'lt_' + cfg.index.toLowerCase() + '_change_' + cfg.startYear + '_' + cfg.endYear,
  assetId: paths.outChangeAsset,
  region: aoi,
  scale: 30,
  maxPixels: 1e13
});

