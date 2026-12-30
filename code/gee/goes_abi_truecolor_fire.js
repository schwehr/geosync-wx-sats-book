/**
 * Chapter 11: GOES-19 ABI Synthetic Green True Color, Day Cloud Phase,
 * and Active Fire Hotspot Detection in Google Earth Engine.
 *
 * Ready to paste directly into the Google Earth Engine Code Editor
 * (https://code.earthengine.google.com/). No API keys or embedded secrets.
 * If using the Python API (`ee.Initialize(project='<YOUR_GCP_PROJECT>')`),
 * substitute your own Google Cloud Project ID.
 *
 * Verified live Earth Engine collections (December 30, 2026):
 *   - NOAA/GOES/19/MCMIPF  (GOES-East Full Disk, operational since 2025-04-07)
 *   - NOAA/GOES/19/FDCF    (GOES-East Fire/Hot Spot Characterization Full Disk)
 *   (Swap '19' -> '18' for GOES-West at 137.0 deg W.)
 *
 * References:
 *   - Gorelick et al. (2017), Remote Sensing of Environment 202, 18-27.
 *   - Bah, Gunshor, & Schmit (2018), Earth and Space Science 5(9), 549-558.
 *   - Schmidt (2020), in The GOES-R Series, Elsevier, pp. 145-163.
 */

// ---------------------------------------------------------------------------
// 1. Configuration (edit satellite ID or UTC time window as needed)
// ---------------------------------------------------------------------------
var SATELLITE = '19';  // '19' = GOES-East (75.2 W); '18' = GOES-West (137.0 W)
var START_UTC = '2026-08-15T17:00:00Z';
var END_UTC   = '2026-08-15T18:00:00Z';

// Region of interest: Western North America / Continental US wildfire season
var ROI = ee.Geometry.Rectangle([-126.0, 24.0, -66.0, 50.0]);

// ---------------------------------------------------------------------------
// 2. Load GOES-19 ABI MCMIPF and FDCF collections
// ---------------------------------------------------------------------------
var mcmipCol = ee.ImageCollection('NOAA/GOES/' + SATELLITE + '/MCMIPF')
  .filterDate(START_UTC, END_UTC);

var fdcfCol = ee.ImageCollection('NOAA/GOES/' + SATELLITE + '/FDCF')
  .filterDate(START_UTC, END_UTC);

var rawImg = mcmipCol.first();
var fdcImg = fdcfCol.first();

print('Selected MCMIPF scene:', rawImg.id(),
      'Timestamp (UTC):', ee.Date(rawImg.get('system:time_start')));

// ---------------------------------------------------------------------------
// 3. Unpack physical reflectance factors (C01-C06) & Kelvin Tb (C07-C16)
//    GEE stores GOES-R ABI MCMIP bands as packed integers with per-image
//    '<BAND>_scale' and '<BAND>_offset' properties and 'DQF_Cxx' flags
//    (0 = Good pixels, 1 = Conditionally usable, 2..4 = degraded/invalid).
// ---------------------------------------------------------------------------
function unpackAbiBand(image, bandName, maxDqf) {
  var scale  = ee.Number(image.get(bandName + '_scale'));
  var offset = ee.Number(image.get(bandName + '_offset'));
  var dqfBand = bandName.replace('CMI_', 'DQF_');
  var goodMask = image.select(dqfBand).lte(maxDqf);

  return image.select(bandName)
    .multiply(scale)
    .add(offset)
    .updateMask(goodMask)
    .rename(bandName);
}

var MAX_DQF = 0;  // Strict good-quality pixels only (set 1 for conditionally usable)

var blue   = unpackAbiBand(rawImg, 'CMI_C01', MAX_DQF);  // 0.47 um (Blue)
var red    = unpackAbiBand(rawImg, 'CMI_C02', MAX_DQF);  // 0.64 um (Red)
var veggie = unpackAbiBand(rawImg, 'CMI_C03', MAX_DQF);  // 0.86 um (NIR / Veggie)
var snow   = unpackAbiBand(rawImg, 'CMI_C05', MAX_DQF);  // 1.61 um (Snow/Ice)
var swir39 = unpackAbiBand(rawImg, 'CMI_C07', MAX_DQF);  // 3.89 um (Shortwave IR, K)
var lwir10 = unpackAbiBand(rawImg, 'CMI_C13', MAX_DQF);  // 10.35 um (Clean LWIR, K)

// ---------------------------------------------------------------------------
// 4. Bah et al. (2018) Synthetic Green True-Color RGB
//    GOES ABI lacks a 0.51 um green band; synthesize green from R, NIR, B:
//      G_syn = 0.45 * R + 0.10 * NIR + 0.45 * B
// ---------------------------------------------------------------------------
var rClamp = red.clamp(0, 1);
var bClamp = blue.clamp(0, 1);
var nClamp = veggie.clamp(0, 1);

var greenSyn = rClamp.multiply(0.45)
  .add(nClamp.multiply(0.10))
  .add(bClamp.multiply(0.45))
  .clamp(0, 1)
  .rename('GREEN_SYN');

// Apply gamma = 2.2 display stretch (I^(1/2.2)) to brighten dark land/oceans
var INV_GAMMA = 1.0 / 2.2;
var trueColor = ee.Image.cat([rClamp, greenSyn, bClamp])
  .pow(INV_GAMMA)
  .rename(['R', 'G', 'B']);

// ---------------------------------------------------------------------------
// 5. Day Cloud Phase Distinction RGB (JMA/NOAA operational recipe)
//    R: 10.35 um inverted [280.65 K -> 219.65 K] (cold glaciated tops = red/green)
//    G: 0.64 um reflectance [0.00 -> 0.78]       (thick clouds = bright)
//    B: 1.61 um reflectance [0.01 -> 0.59]       (liquid water reflects; ice absorbs)
// ---------------------------------------------------------------------------
var dcpR = lwir10.subtract(280.65).divide(219.65 - 280.65).clamp(0, 1);
var dcpG = red.divide(0.78).clamp(0, 1);
var dcpB = snow.subtract(0.01).divide(0.59 - 0.01).clamp(0, 1);
var dayCloudPhase = ee.Image.cat([dcpR, dcpG, dcpB]).rename(['R', 'G', 'B']);

// ---------------------------------------------------------------------------
// 6. Active Fire Hotspot Overlay: SWIR-LWIR BTD (3.9 um - 10.3 um) + FDCF
//    Sub-pixel fires (600-1200 K) radiate disproportionately at 3.9 um due to
//    Planck nonlinearity, yielding BTD = Tb(3.9) - Tb(10.3) >> 10 K.
// ---------------------------------------------------------------------------
var btdFire = swir39.subtract(lwir10).rename('BTD_39_103');
var hotspotMask = btdFire.gte(10.0).and(swir39.gte(315.0));
var btdHotspots = btdFire.updateMask(hotspotMask);

// Official NOAA ABI L2 Fire/Hot Spot Characterization (FDCF) mask:
// Mask values 10/30 = processed fire, 11/31 = saturated fire; DQF == 0 = good.
var fdcMaskBand = fdcImg.select('Mask');
var fdcDqfBand  = fdcImg.select('DQF');
var officialFire = fdcMaskBand.eq(10)
  .or(fdcMaskBand.eq(11))
  .or(fdcMaskBand.eq(30))
  .or(fdcMaskBand.eq(31))
  .and(fdcDqfBand.eq(0));
var fdcPowerMw = fdcImg.select('Power').updateMask(officialFire);

// ---------------------------------------------------------------------------
// 7. Interactive Map Visualization
// ---------------------------------------------------------------------------
Map.setCenter(-98.5, 38.0, 4);

Map.addLayer(
  trueColor,
  {bands: ['R', 'G', 'B'], min: 0.0, max: 1.0},
  'GOES-' + SATELLITE + ' ABI Synthetic Green True Color'
);

Map.addLayer(
  dayCloudPhase,
  {bands: ['R', 'G', 'B'], min: 0.0, max: 1.0},
  'GOES-' + SATELLITE + ' Day Cloud Phase Distinction RGB',
  false
);

Map.addLayer(
  btdHotspots,
  {min: 10, max: 50, palette: ['yellow', 'orange', 'red', 'magenta']},
  'Fire Hotspots: BTD (3.9 um - 10.3 um >= 10 K, Tb3.9 >= 315 K)'
);

Map.addLayer(
  fdcPowerMw,
  {min: 50, max: 2000, palette: ['ffaa00', 'ff0000', 'ffffff']},
  'NOAA GOES-' + SATELLITE + ' FDCF Fire Radiative Power (MW)',
  false
);

// ---------------------------------------------------------------------------
// 8. Optional Cloud-Optimized GeoTIFF Export (uncomment to run as batch task)
// ---------------------------------------------------------------------------
/*
Export.image.toCloudStorage({
  image: trueColor.multiply(255).uint8(),
  description: 'goes19_abi_truecolor_cog',
  bucket: '<YOUR_GCS_BUCKET>',
  fileNamePrefix: 'goes19/truecolor_20260815_1700Z',
  region: ROI,
  scale: 2000,
  crs: 'EPSG:4326',
  maxPixels: 1e9,
  fileFormat: 'GeoTIFF',
  formatOptions: {cloudOptimized: true}
});
*/
