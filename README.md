# Satellite feature extraction for land surface temperature in Rome (GEE)

Google Earth Engine scripts that build the dataset for a Statistical Machine Learning project (Sapienza, 2026) studying temperature in specific areas of Rome during the summer period. For each sample point they export the mean of every variable inside a buffer around it, as a CSV plus GeoTIFF rasters.

## Structure

| Script | Resolution | Buffer | Extracts |
|---|---|---|---|
| [SentinelData.js](SentinelData.js) | 10 m | 50 m | NDVI, SAVI, NDWI, NDBI, albedo from Sentinel-2; vegetation and built-up fraction; distance to water; elevation, slope, aspect, TPI; LST |
| [LandsatData.js](LandsatData.js) | 30 m | 90 m | the same variables, with the spectral indices and albedo from Landsat 8 instead of Sentinel-2 |

## Data

Imagery from 1 March to 20 May 2026, cloud-masked, averaged over the period:

- **Sentinel-2 L2A surface reflectance** (`COPERNICUS/S2_SR_HARMONIZED`): spectral indices, albedo
- **Landsat 8 Collection 2 Level 2** (`LANDSAT/LC08/C02/T1_L2`): land surface temperature (°C, thermal band at 100 m resampled), spectral indices in the Landsat script
- **Dynamic World** (`GOOGLE/DYNAMICWORLD/V1`): water mask for the distance to water
- **Copernicus DEM GLO-30** (`COPERNICUS/DEM/GLO30`): elevation, slope, aspect, topographic position index

The sample points are a FeatureCollection imported into Earth Engine as `table`; they are not included here.
