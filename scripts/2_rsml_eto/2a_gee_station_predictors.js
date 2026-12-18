// =============================================================================
// 2a  Sample the RS-ML predictors at the CIMIS stations (Google Earth Engine)
// Paper: Methods 2.3 (RS-ML ETo surface generation)
// Samples the model's inputs at the 107 stations for every year-month 2014-2024:
// monthly mean daytime and nighttime land-surface temperature from MODIS Terra
// MOD11A1 v061 (scaled x 0.02 - 273.15 to deg C) and latitude. No additional
// QA mask is applied. A few points fall on a blank MODIS pixel (usually at the
// coast or during a temporary gap); only those values are filled from the
// surrounding 3 km x 3 km neighbourhood, and original_lst_available flags them.
// Before running: upload outputs/1_station_based_eto/1c_station_locations/
// cimis_statewide_core107_gee_points.csv as an Earth Engine table asset and put
// its asset ID in stationPoints below. Run in the Earth Engine Code Editor and
// save the exported CSV to the output path below.
// Inputs:  Earth Engine: MODIS/061/MOD11A1; the station points asset (see above)
// Outputs: Google Drive export, saved as
//          outputs/2_rsml_eto/2a_gee_station_predictors/liu_predictors_cimis_core107_monthly_2014_2024.csv
// =============================================================================

// Replace with the asset ID of your uploaded station points table.
var stationPoints = ee.FeatureCollection('projects/sv-eto-project/assets/cimis_points');

var startYear = 2014;
var endYear = 2024;
var modis = ee.ImageCollection('MODIS/061/MOD11A1');

function toCelsius(image, bandName, outputName) {
  return image.select(bandName)
    .multiply(0.02)
    .subtract(273.15)
    .rename(outputName);
}

function makePredictorImage(year, month) {
  var start = ee.Date.fromYMD(year, month, 1);
  var end = start.advance(1, 'month');
  var monthly = modis.filterDate(start, end);

  var tempDayOriginal = toCelsius(monthly.mean(), 'LST_Day_1km', 'temp_day');
  var tempNightOriginal = toCelsius(monthly.mean(), 'LST_Night_1km', 'temp_night');

  // Retain an original pixel whenever it exists. Focal means are used only
  // where the original LST pixel is masked. Radius 1,500 m = 3 km wide area.
  var tempDay = tempDayOriginal.unmask(
    tempDayOriginal.focalMean({radius: 1500, units: 'meters', kernelType: 'square'})
  );
  var tempNight = tempNightOriginal.unmask(
    tempNightOriginal.focalMean({radius: 1500, units: 'meters', kernelType: 'square'})
  );
  var originalLSTAvailable = tempDayOriginal.mask()
    .and(tempNightOriginal.mask())
    .rename('original_lst_available')
    .unmask(0)
    .toByte();

  // Liu's stored model used the middle day of each calendar month.
  // getRelative is zero-based, hence +1 for conventional day-of-year.
  var yDate = ee.Date.fromYMD(year, month, 15)
    .getRelative('day', 'year').add(1).toInt();
  var yDateImage = ee.Image.constant(yDate).rename('yDate').toInt16();
  var latitude = ee.Image.pixelLonLat().select('latitude').rename('lat');

  return tempDay.addBands(tempNight)
    .addBands(yDateImage)
    .addBands(latitude)
    .addBands(originalLSTAvailable)
    .set({
      year: year,
      month: month,
      yDate: yDate,
      monthly_modis_image_count: monthly.size(),
      'system:time_start': start.millis()
    });
}

var samples = ee.FeatureCollection([]);

for (var year = startYear; year <= endYear; year++) {
  for (var month = 1; month <= 12; month++) {
    var predictors = makePredictorImage(year, month);
    var oneMonth = predictors.sampleRegions({
      collection: stationPoints,
      properties: ['station_id'],
      scale: 1000,
      geometries: false,
      tileScale: 4
    }).map(function(feature) {
      return feature.set({
        year: predictors.get('year'),
        month: predictors.get('month'),
        yDate: predictors.get('yDate'),
        monthly_modis_image_count: predictors.get('monthly_modis_image_count')
      });
    });
    samples = samples.merge(oneMonth);
  }
}

print('CIMIS station points', stationPoints.size());
print('Expected station-month rows', 107 * 12 * (endYear - startYear + 1));
print('Sampled predictor rows', samples.size());
print('Preview', samples.limit(10));

Export.table.toDrive({
  collection: samples,
  description: 'liu_predictors_cimis_core107_monthly_2014_2024',
  folder: 'Liu_ETo_predictors',
  fileNamePrefix: 'liu_predictors_cimis_core107_monthly_2014_2024',
  fileFormat: 'CSV',
  selectors: [
    'station_id', 'year', 'month', 'yDate', 'monthly_modis_image_count',
    'temp_day', 'temp_night', 'lat', 'original_lst_available'
  ]
});
