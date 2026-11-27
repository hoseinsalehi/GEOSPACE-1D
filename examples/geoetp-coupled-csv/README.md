# GEOSPACE-1D and the coupled GEOET-P from csv station inputs

This example runs one station from a folder of csv files, with the same input structure as the GEOSPACE-1D example data (`data/SpikeII`, `examples/hm-console`). The same folder drives two models:

- **GEOSPACE-1D** as distributed in HortonMachine 0.11.5 (WHETGEO-1D + GEOET 2.0 + BrokerGEO), with the ET models PT, PM-FAO and PROSPERO.
- **The coupled GEOET-P.** GEOET-Prospero (energy-balance ET with plant-functional-type tiles, snow and urban tiles) coupled hour by hour with WHETGEO-1D and BrokerGEO in the same GEOSPACE-1D structure: one soil-column geopackage, a top-boundary series and the meteorological csv files. GEOET-P reads the csv files directly (no NetCDF), or through an optional conversion layer that gives identical results.

The example station is the ICOS tower **IT-Tor** (Torgnon, alpine grassland, 2068 m), 2019-2020. All inputs are hourly and come from gridded products at the 1 km cell that contains the tower; the tower data are included for evaluation only.

## Contents

```
examples/geoetp-coupled-csv/
  README.md
  scripts/
    geospace_prepare_station.groovy   builds <station>.gpkg from the csv files (needed by both models)
    run_geospace.groovy               runs GEOSPACE-1D (PT, PM or PROSPERO) on one station
    run_all_stations.sh               prepare + PT, PM, PROSPERO for the station folders
    run_geoetp_coupled.groovy         runs the coupled GEOET-P on one station
    run_all_geoetp_coupled.sh         coupled GEOET-P for the station folders
    csv_to_forcing.py, run_geoetp_converted.sh   optional conversion-layer route
  model_files/
    geoetp_coupled_template.cfg       GEOET-P configuration
    pft_tile_library_literature_urban.json             land-cover classes -> plant-functional-type tiles
    pft_parameter_library_literature_rsmin_2026-10-01.csv   parameters of each plant functional type (literature values)
  geoetp_src/
    CsvStationInput.java, ProsperoModelReadyNetcdfRunner.java, PftTileGrid.java
                                      GEOET-P sources that add the csv station reader
  data/IT-Tor/
    airTemperature.csv ... zero.csv   model inputs, one csv per variable
    site_parameters.csv               location, period, root depth, canopy height, soil limits, irrigation rule
    soil_layers_vanGenuchten.csv      soil layers and van Genuchten parameters
    land_cover_tile_fractions.csv     land-cover tiles of the 1 km cell (GEOET-P)
    obs_hourly_FLUXNET_FLUXMET_IT-Tor_2019_2020.csv, obs_daily_FLUXNET_FLUXMET_IT-Tor_2019_2020.csv
                                      tower observations (evaluation only)
```

A new station is added as a new folder under `data/` with the same files.

## Requirements

- Java 21.
- HortonMachine 0.11.5-SNAPSHOT (`hortonmachine_0.11.5-SNAPSHOT`); its `libs/` folder contains whetgeo1d, geoet and brokergeo 2.0.0-SNAPSHOT, Groovy and the NetCDF and SQLite libraries.
- For the coupled model: a compiled GEOET-P that includes the sources in `geoetp_src/` (jar or classes folder), given to the scripts as `GEOETP`.
- For the conversion route only: Python 3 with numpy, pandas and netCDF4.

## Input files

Every input file has the HortonMachine header of the GEOSPACE-1D examples, followed by one row per hour (UTC). -9999 marks a missing value; the value at hour h refers to the hour starting at h.

```
@T,table
Created,2026-11-27 14:00
Author,HortonMachine library
@H,timestamp,value_1
ID,,1
Type,Date,Double
Format,yyyy-MM-dd HH:mm,
,2019-01-01 00:00,-4.3443
```

| File | Units | Read by | Content and source |
|---|---|---|---|
| precipitation.csv | mm h-1 | both (top boundary) | Water reaching the soil: rain plus snowmelt, with snowfall held in a snow store. PoGrid v2.0 daily precipitation with ERA5-Land hourly timing and the daily SWE. |
| zero.csv | - | GEOSPACE-1D | Zeros, bottom-boundary file (free drainage, the value is not used). |
| airTemperature.csv | degC | both | Air temperature at 2 m. |
| relativeHumidity.csv | % | both | Relative humidity. |
| windVelocity_2m.csv | m s-1 | GEOSPACE-1D | ERA5-Land 10 m wind x 0.748 (FAO-56, eq. 47). |
| windVelocity_10m.csv | m s-1 | GEOET-P | ERA5-Land wind speed at 10 m. |
| shortWaveRadiationDirect.csv | W m-2 | both | Direct shortwave on the horizontal, with horizon shading. |
| shortWaveRadiationDiffuse.csv | W m-2 | both | Diffuse shortwave x sky-view factor, plus terrain-reflected radiation. |
| longWaveRadiation.csv | W m-2 | both | Incoming longwave. |
| netRadiation.csv | W m-2 | both | Rn = (1 - albedo)(SWdir + SWdif) + LWdn - LWup. GEOET-P reads it but computes its own radiation balance. |
| soilFlux.csv | W m-2 | both | Soil heat flux (Santanello and Friedl), used by GEOSPACE-1D. GEOET-P computes the soil heat flux from its soil energy balance. |
| leafAreaIndex.csv | m2 m-2 | both | LAI, MODIS MCD15A3H, daily. |
| atmosphericPressure_estimate.csv | Pa | GEOSPACE-1D | -9999 everywhere, so that GEOET estimates the pressure from the elevation (as in the example). |
| atmosphericPressure.csv | Pa | GEOET-P | Surface pressure. |
| rainfall_total.csv | mm h-1 | GEOET-P | Total precipitation (rain and snow), used by the urban surface store. |
| snowWaterEquivalent.csv | mm | GEOET-P | SWE (GEOtop 500 m simulations at this station). |
| snowThermalResistance.csv | m2 K W-1 | GEOET-P | Thermal resistance of the snowpack (-9999 without snow). |
| surfaceAlbedo.csv | - | GEOET-P | MODIS MCD43A3 blue-sky albedo. |
| soilReferenceTemperature.csv | K | GEOET-P | Soil temperature at 0.175 m (ERA5-Land layer 2). |
| soilThermalConductivity.csv | W m-1 K-1 | GEOET-P | Soil thermal conductivity, 0-0.175 m (Lu et al., 2014). |
| rootDepth.csv | m | GEOET-P | Root depth of the land-cover class. |
| canopyHeight.csv | m | GEOET-P | Canopy height. |

**Soil.** `soil_layers_vanGenuchten.csv` lists the six SoilGrids v2.0 depths with sand, silt and clay and the Rosetta3 van Genuchten parameters (thetaR, thetaS, alpha, n, Ks). The column is 2.0 m deep with 1 cm cells, hydrostatic at the start with the water table at the base, and free drainage at the bottom.

## Running

Set the paths once (on Windows use `;` instead of `:` in the classpath):

```
export HM=/path/to/hortonmachine_0.11.5-SNAPSHOT
export GEOETP=/path/to/geoet-p.jar        # coupled model only
cd examples/geoetp-coupled-csv/scripts
```

**GEOSPACE-1D**

```
java -cp "$HM/libs/*" groovy.ui.GroovyMain geospace_prepare_station.groovy ../data/IT-Tor
java -cp "$HM/libs/*" groovy.ui.GroovyMain run_geospace.groovy ../data/IT-Tor PROSPERO
```

The model is `PT`, `PM` or `PROSPERO`; two optional dates (`"2020-01-01 00:00" "2020-12-31 23:00"`) restrict the window. `./run_all_stations.sh ../data` runs the three models for all station folders, one after the other (two runs on the same gpkg at the same time can hit a SQLite lock). Settings: 1 h step, TOP_COUPLED upper boundary with a ponding cell, Jarvis stresses, BrokerGEO over the root zone, no spin-up, no irrigation. Outputs: `<station>_<model>_hourly.csv` and `<station>_<model>_output.gpkg` in the station folder.

**Coupled GEOET-P**

```
java -cp "$GEOETP:$HM/libs/*" groovy.ui.GroovyMain run_geoetp_coupled.groovy ../data/IT-Tor ../model_files/geoetp_coupled_template.cfg [firstYear lastYear]
```

or `./run_all_geoetp_coupled.sh ../data` (builds a missing gpkg first). The runner builds the monthly GEOET-P input in memory from the csv files, writes `<station>_geoetp.cfg` (the template plus `pft-cell-override-file = land_cover_tile_fractions.csv`) and the tile cache, and then runs hour by hour: GEOET-P solves the canopy, soil, snow and urban energy balances with the soil moisture of the WHETGEO-1D column from the previous hour, WHETGEO-1D advances one hour, and BrokerGEO splits E and T over the column.

Defaults: 1 spin-up year (the first year is run twice and its first pass is not written), surface ponding cap 5 mm, generic FAO-56 irrigation (p = 0.5, April-September, refill to field capacity) only where `irrigation_rule = deficit` in `site_parameters.csv`. Environment variables `SPINUP_YEARS`, `IRR_RULE`, `IRR_MAD`, `IRR_MONTHS` and `MAX_PONDING_M` override them. Outputs go to `<station>/geoetp_coupled/`: `<station>_hourly.csv` and monthly surface diagnostics.

**Conversion route (optional).** `PY=python3 ./run_geoetp_converted.sh ../data/IT-Tor` converts the csv folder to temporary monthly forcing files, runs the coupled model with its NetCDF reader, and deletes the temporary files. Outputs go to `<station>/geoetp_coupled_converted/`.

## Hourly output columns

| Column | Content |
|---|---|
| datetime_utc | hour (UTC) |
| precipitation_mm | water input of the hour (rain + snowmelt; plus condensation and irrigation in GEOET-P) |
| ET_mm, E_mm, T_mm | evapotranspiration, evaporation and transpiration (PT and PM give only ET) |
| theta_0_5cm, theta_0_10cm, theta_root | volumetric water content |
| storage_0_root_mm | water stored in the root zone |
| bottom_drainage_mm, runoff_mm | drainage at -2 m; surface runoff |
| water_volume_error | mass-balance error of the Richards solver |
| dew_to_soil_mm, unmet_E_mm, unmet_T_mm, broker_uptake_mm, applied_uptake_mm | coupling diagnostics |
| irrigation_mm | irrigation applied (GEOET-P only) |

Tower ET for evaluation: `et_corrected_mm` in the daily observation file (LE_CORR / 2.45 MJ kg-1); hourly ET from LE as LE x 3600 / 2.45e6 mm.

## Reference results for this example

Runs of 2019-2020 as in the commands above (Java 21, macOS). ET of 2020 in mm:

| GEOET-P coupled | GEOSPACE-1D PT | GEOSPACE-1D PM | GEOSPACE-1D PROSPERO | Tower (et_corrected) |
|---|---|---|---|---|
| 504 | 628 | 559 | 703 | 466 |

The largest water-balance error is below 1e-8 in all runs. The csv reader and the conversion route give bit-identical hourly outputs; compared with the same run on NetCDF forcing, hourly ET differs by at most 4e-5 mm (rounding of the csv values).

## Limitations

- The inputs describe the 1 km cell, not the tower footprint.
- PoGrid v2.0 precipitation is not corrected for gauge undercatch.
- SWE is prescribed, not simulated.
- One soil column: no aquifer and no lateral flow.

## Data sources

PoGrid v2.0 daily precipitation (doi:10.5281/zenodo.19207256); ERA5-Land hourly (Copernicus Climate Change Service); MODIS MCD15A3H and MCD43A3; SoilGrids v2.0 with Rosetta3; CORINE Land Cover 2012 and HRL Imperviousness 2012; EU-DEM; GEOtop 500 m snow simulations. Tower data: ICOS IT-Tor FLUXNET release v1.3 (FLUXMET product), distributed under CC BY 4.0; cite the ICOS/FLUXNET release when using them.

Contact: Hossein Salehi, University of Trento.
