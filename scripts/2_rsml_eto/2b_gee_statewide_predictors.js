// =============================================================================
// 2b  Export the statewide RS-ML predictor stacks (Google Earth Engine)
// Paper: Methods 2.3 (RS-ML ETo surface generation)
// Exports 12 statewide stacks, one per calendar month, each holding the monthly
// mean daytime and nighttime MODIS LST (MOD11A1 v061, deg C) for 2014-2024 plus
// latitude. Study area: the California boundary from TIGER/2018/States. Grid:
// EPSG:3310 with 1-km cells snapped to whole kilometres (crsTransform below),
// the grid of every raster in this analysis. No additional QA mask is applied.
// Run in the Earth Engine Code Editor; the exports go to Google Drive.
// Inputs:  Earth Engine: MODIS/061/MOD11A1, TIGER/2018/States
// Outputs: Google Drive folder Liu_statewide_predictors/ (12 GeoTIFFs); place them in
//          data/external/gee_statewide_predictors/ for 2f
// =============================================================================

var california = ee.FeatureCollection('TIGER/2018/States')
  .filter(ee.Filter.eq('NAME', 'California')).geometry();
var modis = ee.ImageCollection('MODIS/061/MOD11A1');
var gridTransform = [1000, 0, -450000, 0, -1000, 500000];
var monthNames = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun',
                  'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];

function monthlyLST(year, month) {
  var monthly = modis.filterDate(ee.Date.fromYMD(year, month, 1),
                                 ee.Date.fromYMD(year, month, 1).advance(1, 'month')).mean();
  var suffix = year + '_' + ('0' + month).slice(-2);
  return monthly.select('LST_Day_1km').multiply(0.02).subtract(273.15)
    .rename('temp_day_' + suffix)
    .addBands(monthly.select('LST_Night_1km').multiply(0.02).subtract(273.15)
      .rename('temp_night_' + suffix));
}

for (var month = 1; month <= 12; month++) {
  var bands = [];
  for (var year = 2014; year <= 2024; year++) bands.push(monthlyLST(year, month));
  var stack = ee.Image.cat(bands)
    .addBands(ee.Image.pixelLonLat().select('latitude').rename('lat'))
    .clip(california);
  var label = monthNames[month - 1];
  Export.image.toDrive({
    image: stack,
    description: 'liu_statewide_predictors_' + label + '_2014_2024',
    folder: 'Liu_statewide_predictors',
    fileNamePrefix: 'liu_statewide_predictors_' + label + '_2014_2024',
    region: california,
    crs: 'EPSG:3310',
    crsTransform: gridTransform,
    maxPixels: 1e13,
    fileFormat: 'GeoTIFF',
    formatOptions: {cloudOptimized: true}
  });
}

Map.centerObject(california, 6);
print('Twelve export tasks created: one predictor stack per calendar month.');
