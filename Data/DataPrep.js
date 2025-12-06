
var cfg = {
  startYear: 1990,
  endYear: 2023,
  seasonStartMonth: 6,
  seasonStartDay: 20,
  seasonEndMonth: 9,
  seasonEndDay: 20
};

var paths = {
  aoi: 'aoi_sarawak',
  mangroveMask: 'gmw_mangrove_2020',
  outLandsat: 'landsat_gs_composites',
  outNpp: 'npp_annual',
  outClimate: 'terraclimate_gs'
};

var aoi = ee.FeatureCollection(paths.aoi).geometry();
var mangroveMask = ee.Image(paths.mangroveMask).gt(0);

function maskQa(img) {
  var qa = img.select('QA_PIXEL');
  var fill = qa.bitwiseAnd(1).eq(0);
  var cloud = qa.bitwiseAnd(1 << 3).eq(0);
  var shadow = qa.bitwiseAnd(1 << 4).eq(0);
  var snow = qa.bitwiseAnd(1 << 5).eq(0);
  var mask = fill.and(cloud).and(shadow).and(snow);
  return img.updateMask(mask);
}

function addIndices(img) {
  var red = img.select('red');
  var nir = img.select('nir');
  var swir1 = img.select('swir1');
  var swir2 = img.select('swir2');
  var ndmi = nir.subtract(swir1).divide(nir.add(swir1)).rename('NDMI');
  var nbr = nir.subtract(swir2).divide(nir.add(swir2)).rename('NBR');
  var sigma = nir.add(red).multiply(0.5);
  var kndvi = nir
    .subtract(red)
    .divide(sigma.multiply(2))
    .pow(2)
    .tanh()
    .rename('kNDVI');
  return img.addBands([ndmi, nbr, kndvi]);
}

function prepL57(img) {
  var filtered = maskQa(img);
  var scaled = filtered
    .select(['SR_B3', 'SR_B4', 'SR_B5', 'SR_B7'])
    .multiply(0.0000275)
    .add(-0.2)
    .rename(['red', 'nir', 'swir1', 'swir2']);
  var withIndices = addIndices(scaled);
  return withIndices.copyProperties(img, img.propertyNames());
}

function prepL89(img) {
  var filtered = maskQa(img);
  var scaled = filtered
    .select(['SR_B4', 'SR_B5', 'SR_B6', 'SR_B7'])
    .multiply(0.0000275)
    .add(-0.2)
    .rename(['red', 'nir', 'swir1', 'swir2']);
  var withIndices = addIndices(scaled);
  return withIndices.copyProperties(img, img.propertyNames());
}

var l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate(cfg.startYear + '-01-01', '2012-05-05')
  .map(prepL57);

var l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate('1999-01-01', '2021-12-31')
  .map(prepL57);

var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate('2013-04-11', cfg.endYear + '-12-31')
  .map(prepL89);

var l9 = ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate('2021-11-01', cfg.endYear + '-12-31')
  .map(prepL89);

var landsatAll = l5.merge(l7).merge(l8).merge(l9);

function filterSeason(ic, year) {
  year = ee.Number(year).int();
  var start = ee.Date.fromYMD(year, cfg.seasonStartMonth, cfg.seasonStartDay);
  var end = ee.Date.fromYMD(year, cfg.seasonEndMonth, cfg.seasonEndDay);
  return ic.filterDate(start, end);
}

function annualComposite(ic, year) {
  var season = filterSeason(ic, year).filterBounds(aoi);
  var comp = season.median();
  var masked = comp.updateMask(mangroveMask).set('year', ee.Number(year));
  return masked;
}

var years = ee.List.sequence(cfg.startYear, cfg.endYear);

var annualLandsat = ee.ImageCollection.fromImages(
  years.map(function (y) {
    return annualComposite(landsatAll, y);
  })
);

var refImage = ee.Image(annualLandsat.first());
var grid = refImage.projection();

var nppCollection = ee.ImageCollection('MODIS/006/MOD17A3HGF')
  .filterBounds(aoi)
  .filterDate('2001-01-01', cfg.endYear + '-12-31');

var nppYears = ee.List.sequence(ee.Number(cfg.startYear).max(2001), cfg.endYear);

function annualNppImage(year) {
  year = ee.Number(year).int();
  var img = ee.Image(
    nppCollection.filter(ee.Filter.calendarRange(year, year, 'year')).first()
  );
  var npp = img
    .select('Npp')
    .multiply(0.0001)
    .rename('NPP')
    .resample('bilinear')
    .reproject({ crs: grid.crs(), scale: grid.nominalScale() })
    .updateMask(mangroveMask)
    .set('year', year);
  return npp;
}

var annualNpp = ee.ImageCollection.fromImages(
  nppYears.map(function (y) {
    return annualNppImage(y);
  })
);

var tcCollection = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE')
  .filterBounds(aoi)
  .filterDate(cfg.startYear + '-01-01', cfg.endYear + '-12-31');

function annualClimateImage(year) {
  year = ee.Number(year).int();
  var season = tcCollection
    .filter(ee.Filter.calendarRange(year, year, 'year'))
    .filter(
      ee.Filter.calendarRange(cfg.seasonStartMonth, cfg.seasonEndMonth, 'month')
    );
  var meanVars = season.select(['tmmx', 'tmmn', 'srad', 'vpd', 'vap', 'vs']).mean();
  var sumVars = season.select(['pr', 'def']).sum();
  var tc = meanVars.addBands(sumVars);
  var srad = tc.select('srad').multiply(0.1);
  var tmmx = tc.select('tmmx').multiply(0.1);
  var tmmn = tc.select('tmmn').multiply(0.1);
  var vpd = tc.select('vpd').multiply(0.01);
  var vap = tc.select('vap').multiply(0.001);
  var vs = tc.select('vs').multiply(0.01);
  var pr = tc.select('pr');
  var def = tc.select('def');
  var stacked = srad
    .addBands([tmmx, tmmn, vpd, vap, vs, pr, def])
    .rename(['srad', 'tmmx', 'tmmn', 'vpd', 'vap', 'vs', 'pr', 'def'])
    .resample('bilinear')
    .reproject({ crs: grid.crs(), scale: grid.nominalScale() })
    .updateMask(mangroveMask)
    .set('year', year);
  return stacked;
}

var annualClimate = ee.ImageCollection.fromImages(
  years.map(function (y) {
    return annualClimateImage(y);
  })
);
