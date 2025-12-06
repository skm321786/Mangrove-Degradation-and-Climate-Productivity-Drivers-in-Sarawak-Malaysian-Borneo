var cfg = {
  startYear: 1990,
  endYear: 2023
};

var paths = {
  aoi: 'aoi_sarawak',
  landsatExport: 'landsat_gs_stack_1990_2023',
  nppExport: 'export/npp_stack_2001_2023',
  climateExport: 'export/terraclimate_gs_stack_1990_2023'
};

var aoi = ee.FeatureCollection(paths.aoi).geometry();

function stackByYear(ic, bandNames, yearsList) {
  var init = ee.Image([]);
  var result = ee.Image(
    ee.List(yearsList).iterate(function (y, acc) {
      y = ee.Number(y);
      var img = ee.Image(ic.filter(ee.Filter.eq('year', y)).first());
      var renamed = img.select(bandNames).rename(
        ee.List(bandNames).map(function (b) {
          return ee.String(b).cat('_').cat(y.format());
        })
      );
      return ee.Image(acc).addBands(renamed);
    }, init)
  );
  return result.clip(aoi);
}

var landsatBands = ['red', 'nir', 'swir1', 'swir2', 'NDMI', 'NBR', 'kNDVI'];
var landsatYears = annualLandsat.aggregate_array('year').distinct().sort();
var landsatStack = stackByYear(annualLandsat, landsatBands, landsatYears);

Export.image.toAsset({
  image: landsatStack,
  description: 'landsat_gs_stack_1990_2023',
  assetId: paths.landsatExport,
  region: aoi,
  scale: 30,
  maxPixels: 1e13
});

var nppBands = ['NPP'];
var nppYears = annualNpp.aggregate_array('year').distinct().sort();
var nppStack = stackByYear(annualNpp, nppBands, nppYears);

Export.image.toAsset({
  image: nppStack,
  description: 'npp_stack_2001_2023',
  assetId: paths.nppExport,
  region: aoi,
  scale: 30,
  maxPixels: 1e13
});

var climateBands = ['srad', 'tmmx', 'tmmn', 'vpd', 'vap', 'vs', 'pr', 'def'];
var climateYears = annualClimate.aggregate_array('year').distinct().sort();
var climateStack = stackByYear(annualClimate, climateBands, climateYears);

Export.image.toAsset({
  image: climateStack,
  description: 'terraclimate_gs_stack_1990_2023',
  assetId: paths.climateExport,
  region: aoi,
  scale: 30,
  maxPixels: 1e13
});
