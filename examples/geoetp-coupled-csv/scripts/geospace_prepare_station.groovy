// GEOSPACE-1D: build <station>.gpkg from the csv files of one station folder (same steps as
// examples/hm-console/geospace_01_prepare_data.groovy). Works for every station of the package.
// usage:  java -cp "<hortonmachine>/libs/*" groovy.ui.GroovyMain geospace_prepare_station.groovy <path/to/station_folder>
// reads : site_parameters.csv, soil_layers_vanGenuchten.csv and the time-series csv files of the folder
// writes: <station_folder>/<station>.gpkg
import org.hortonmachine.HM
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsBuilder
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler
import org.geoframe.geoet.io.GeoetInputsBuilder
import org.geoframe.geoet.io.GeoetInputsHandler as G

def a = (binding.hasVariable("args") ? args : []) as List
assert a.size() >= 1 : "usage: geospace_prepare_station.groovy <station_folder>"
def folder = new File(a[0]).absoluteFile
def station = folder.name
def dir = folder.absolutePath + "/"

// --- simple csv reader (quoted fields allowed)
def readCsv = { File f ->
    def rows = []
    f.eachLine { line -> rows << (line.split(/,(?=(?:[^"]*"[^"]*")*[^"]*$)/, -1).collect { it.replaceAll(/^"|"$/, "") }) }
    def head = rows[0]; rows.drop(1).collect { r -> [head, r].transpose().collectEntries { it } }
}
def site = readCsv(new File(dir + "site_parameters.csv")).collectEntries { [(it.parameter): it.value] }
def layers = readCsv(new File(dir + "soil_layers_vanGenuchten.csv"))

double columnBottom = site.column_bottom_m as double          // -2.0 m
double cell = site.cell_size_m as double                      // 0.01 m
double rootsDepth = -Math.round((site.root_depth_m as double) * 100.0) / 100.0   // negative, snapped to 1 cm
def gpkg = dir + station + ".gpkg"
if (new File(gpkg).exists()) new File(gpkg).delete()

HM.connectGeopackage(gpkg).withCloseable { db ->
    def soil = new Whetgeo1DInputsBuilder(db)
    layers.eachWithIndex { L, i ->
        double top = L.top as double
        double bot = (i < layers.size() - 1) ? (L.bottom as double) : -columnBottom    // deepest layer extended to the base
        soil.layer(-top, Math.max(1, Math.round((bot - top) / cell) as int), 1, i + 1)
    }
    soil.domainBottom(columnBottom)
        .pseudoCell(0, 1, 1.0, "Surface ponding reservoir coupled via TOP_COUPLED")
        .initialCondition(0.0, columnBottom, 293.15)          // hydrostatic: water table at the base
        .initialCondition(columnBottom, 0.0, 293.15)
    layers.each { L ->
        soil.parameterSet(thetaS: L.thetaS as double, thetaR: L.thetaR as double, n: L.n as double, alpha: L.alpha_per_m as double,
                          thetaWP: L.thetaWP as double, thetaFC: L.thetaFC as double, alphaSpecificStorage: 1.0e-07,
                          betaSpecificStorage: 4.4e-10, Ks: L.Ks_m_s as double)
    }
    soil.vanGenuchtenSlots()
        .timeseriesFromCsv("timeseries_topBC", dir + "precipitation.csv")      // rain + snowmelt reaching the soil [mm/h]
        .timeseriesFromCsv("timeseries_bottomBC", dir + "zero.csv")           // free drainage: value not used
    soil.write()

    def soilIn = new Whetgeo1DInputsHandler(db); soilIn.read()
    def roots = soilIn.profileOnCells([0.0, rootsDepth] as double[], [1.0, 1.0] as double[], 0.0)   // uniform root density
    new GeoetInputsBuilder(db)
        .parameters([startDate: site.period_start, endDate: site.period_end, timeStepMinutes: 60, rootsDepth: rootsDepth,
                     elevation: site.elevation_m as double, latitude: site.lat_wgs84 as double, longitude: site.lon_wgs84 as double,
                     canopyHeight: Math.round((site.canopy_height_m as double) * 1000) / 1000.0, typeOfCanopy: "multilayer", jarvisEtaE: -0.2,
                     useRadiationStress: 1, useTemperatureStress: 1, useVDPStress: 1, useWaterStress: 1,
                     alpha: 0.005, theta: 0.85, VPD0: 5.0, Tl: -5.0, T0: 20.0, Th: 45.0,
                     jarvisAlpha: 0.005, priestleyTaylorAlpha: 1.26, soilFluxParameterDay: 0.35, soilFluxParameterNight: 0.75])
        .rootDensity(roots)
        .timeseriesFromCsv(G.VAR_AIR_TEMPERATURE, dir + "airTemperature.csv")
        .timeseriesFromCsv(G.VAR_RELATIVE_HUMIDITY, dir + "relativeHumidity.csv")
        .timeseriesFromCsv(G.VAR_WIND_VELOCITY, dir + "windVelocity_2m.csv")
        .timeseriesFromCsv(G.VAR_SHORT_WAVE_RADIATION_DIRECT, dir + "shortWaveRadiationDirect.csv")
        .timeseriesFromCsv(G.VAR_SHORT_WAVE_RADIATION_DIFFUSE, dir + "shortWaveRadiationDiffuse.csv")
        .timeseriesFromCsv(G.VAR_LONG_WAVE_RADIATION, dir + "longWaveRadiation.csv")
        .timeseriesFromCsv(G.VAR_NET_RADIATION, dir + "netRadiation.csv")
        .timeseriesFromCsv(G.VAR_SOIL_FLUX, dir + "soilFlux.csv")
        .timeseriesFromCsv(G.VAR_LEAF_AREA_INDEX, dir + "leafAreaIndex.csv")
        .timeseriesFromCsv(G.VAR_ATMOSPHERIC_PRESSURE, dir + "atmosphericPressure_estimate.csv")
        .write()
}
println "wrote " + gpkg + "  (" + site.period_start + " .. " + site.period_end + ", " + layers.size() + " soil layers, roots " + rootsDepth + " m)"
