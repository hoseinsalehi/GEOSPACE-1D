// GEOSPACE-1D run for one station and one ET model.
// usage (headless):  java -cp "<hortonmachine>/libs/*" groovy.ui.GroovyMain run_geospace.groovy <path/to/station_folder> <PT|PM|PROSPERO> ["yyyy-MM-dd HH:mm" "yyyy-MM-dd HH:mm"]
// The coupling follows the GEOSPACE-1D tests: WHETGEO-1D Richards with root uptake (lagged one step),
// GEOET root density + Jarvis stress + ET model, BrokerGEO split over the root zone.
import org.hortonmachine.HM
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler
import org.geoframe.whetgeo1d.io.Whetgeo1DOutputsHandler
import org.geoframe.whetgeo1d.solvers.RichardsSolverWithRootWaterUptake1D
import static org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.RichardsBoundaryConditionType.*
import org.geoframe.geoet.io.GeoetInputsHandler as G
import org.geoframe.geoet.io.GeoetOutputsHandler
import org.geoframe.geoet.io.InputPreprocessor
import org.geoframe.geoet.core.config.Parameters
import org.geoframe.geoet.core.state.ETCurrentStepInput
import org.geoframe.geoet.core.state.ETProblemQuantities
import org.geoframe.geoet.solvers.*
import org.geoframe.geoet.core.config.Leaf
import org.geoframe.brokergeo.core.state.BGCurrentStepInput
import org.geoframe.brokergeo.core.state.BGProblemQuantities
import org.geoframe.brokergeo.core.fluxsplit.FluxSplitMethod
import org.geoframe.brokergeo.solvers.ETsBrokerOneFluxSolverMain
import org.geoframe.brokergeo.solvers.ETsBrokerTwoFluxesSolverMain
import org.geoframe.brokergeo.io.BrokerGeoOutputsHandler

def a = (binding.hasVariable("args") ? args : []) as List
// first argument: the station folder (path), e.g. /data/GEOSPACE1D_stations_csv/IT-Tor ; outputs are written into it
def stationDir = new File(a.size() > 0 ? a[0] : "IT-Tor").absoluteFile
assert new File(stationDir, stationDir.name + ".gpkg").exists() : "no ${stationDir.name}.gpkg in ${stationDir}: run geospace_prepare_station.groovy first"
def station = stationDir.name
def model = (a.size() > 1 ? a[1] : "PROSPERO").toUpperCase()
def base = stationDir.parentFile.absolutePath
def inGpkg = "${base}/${station}/${station}.gpkg"
// EXTERNAL: E and T come from an external surface model (GEOET-Prospero of the EMS paper) through a driver CSV
// (env DRIVER_CSV, columns datetime_utc,topBC_mm,E_mm,T_mm); the top boundary is then topBC_mm instead of the gpkg
// precipitation. OUT_TAG is appended to the output names (e.g. _it3).
def tag = System.getenv("OUT_TAG") ?: ""
def driver = [:]
if (model == "EXTERNAL") {
    def dp = System.getenv("DRIVER_CSV"); assert dp != null : "EXTERNAL needs DRIVER_CSV"
    new File(dp).eachLine { line, i -> if (i > 1) { def f = line.split(","); driver[f[0].substring(0, 16)] = [f[1] as double, f[2] as double, f[3] as double] as double[] } }
    println "driver ${dp}: ${driver.size()} hours"
}
def outGpkg = "${base}/${station}/${station}_${model}${tag}_output.gpkg"
// Soil profiles and per-cell uptake are written every PROFILE_EVERY_H hours (default 24, at 00:00 UTC);
// hourly profiles for ~200 cells cost ~0.35 GB per simulated year and per model.
int profileEvery = (System.getenv("PROFILE_EVERY_H") ?: "24") as int
[outGpkg, outGpkg + "-shm", outGpkg + "-wal"].each { new File(it).delete() }

def inDb = HM.connectGeopackage(inGpkg)
def soilIn = new Whetgeo1DInputsHandler(inDb); soilIn.read()
def etIn = new G(inDb); etIn.read()
def startDate = a.size() > 2 ? a[2] : etIn.getParameterString(G.PARAM_START_DATE)
def endDate = a.size() > 3 ? a[3] : etIn.getParameterString(G.PARAM_END_DATE)
int KMAX = soilIn.KMAX; int KREAL = KMAX - 1
double rootDepth = etIn.getParameterDouble(G.PARAM_ROOTS_DEPTH)
double etaE = etIn.getParameterDouble("jarvisEtaE")
println "GEOSPACE-1D ${station} ${model} ${startDate} -> ${endDate}  KMAX=${KMAX} rootDepth=${rootDepth}"

// ---- WHETGEO-1D
def richards = new RichardsSolverWithRootWaterUptake1D()
soilIn.applyTo(richards)
richards.beta0 = -766.45; richards.referenceTemperatureSWRC = 293.15; richards.maxPonding = 0.0
richards.typeClosureEquation = ["Water Depth", "Van Genuchten"] as String[]
richards.typeEquationState = ["Water Depth", "Van Genuchten"] as String[]
richards.typeUHCModel = ["", "Mualem Van Genuchten"] as String[]
richards.typeUHCTemperatureModel = "notemperature"
richards.interfaceHydraulicConductivityModel = "max"
richards.topBCType = TOP_COUPLED; richards.bottomBCType = BOTTOM_FREE_DRAINAGE
richards.tTimeStep = 3600; richards.timeDelta = 3600; richards.delta = 0
richards.newtonTolerance = 1e-9; richards.nestedNewton = 1; richards.picardIteration = 1; richards.stationID = 0

// ---- GEOET
def etInput = new ETCurrentStepInput(); def etVars = new ETProblemQuantities()
etVars.rootDepth = rootDepth
etInput.z = richards.z; etInput.rootDensityIC = etIn.rootDensityIC; etInput.time = 3600
def pre = new InputPreprocessor()
pre.parameters = new Parameters(); pre.variables = etVars; pre.input = etInput
pre.z = richards.z; pre.rootIC = etIn.rootDensityIC; pre.rootDepth = rootDepth
pre.tStartDate = startDate; pre.temporalStep = 60; pre.ID = 0
pre.elevation = etIn.getParameterDouble(G.PARAM_ELEVATION)
pre.latitude = etIn.getParameterDouble(G.PARAM_LATITUDE)
pre.longitude = etIn.getParameterDouble(G.PARAM_LONGITUDE)
pre.canopyHeight = etIn.getParameterDouble(G.PARAM_CANOPY_HEIGHT)
def roots = new RootDensitySolver(); roots.input = etInput; roots.variables = etVars; roots.rootDensityModel = "CostantMethod"

def twoFlux = (model == "PROSPERO" || model == "EXTERNAL")
def jarvis = twoFlux ? new JarvisStressFactorSolver() : new JarvisStressFactorSolverWithNetRadiation()
jarvis.input = etInput; jarvis.variables = etVars
jarvis.thetaWp = soilIn.thetaWP; jarvis.thetaFc = soilIn.thetaFC
jarvis.z = richards.z; jarvis.deltaZ = soilIn.spaceDelta; jarvis.ID = soilIn.parameterID
jarvis.stressFactorModel = "LinearStressFactor"
jarvis.alpha = etIn.getParameterDouble(G.PARAM_ALPHA); jarvis.thetaR = etIn.getParameterDouble(G.PARAM_THETA)
jarvis.VPD0 = etIn.getParameterDouble(G.PARAM_VPD0); jarvis.T0 = etIn.getParameterDouble(G.PARAM_T0)
jarvis.Tl = etIn.getParameterDouble(G.PARAM_TL); jarvis.Th = etIn.getParameterDouble(G.PARAM_TH)
jarvis.useRadiationStress = etIn.getParameterInt(G.PARAM_USE_RADIATION_STRESS) != 0
jarvis.useTemperatureStress = etIn.getParameterInt(G.PARAM_USE_TEMPERATURE_STRESS) != 0
jarvis.useVDPStress = etIn.getParameterInt(G.PARAM_USE_VDP_STRESS) != 0
jarvis.useWaterStress = etIn.getParameterInt(G.PARAM_USE_WATER_STRESS) != 0
if (twoFlux) {
    jarvis.etaE = etaE
    jarvis.representativeTranspirationSFModel = "RootDensityWeightedMethod"
    jarvis.representativeEvaporationSFModel = "AverageMethod"
} else {
    jarvis.representativeStressFactorModel = (model == "PT") ? "RootDensityWeightedMethod" : "AverageMethod"
}

def et = null, soilE = null, total = null
if (model == "PT") {
    et = new PriestleyTaylorSolverWithStressFactor(); et.input = etInput; et.variables = etVars; et.parameters = new Parameters()
    etIn.applyTo(et, "priestleyTaylor")
} else if (model == "PM") {
    et = new PenmanMonteithFAOSolverWithStressFactor(); et.input = etInput; et.variables = etVars; et.parameters = new Parameters()
    et.soilFluxParameterDay = etIn.getParameterDouble(G.PARAM_SOIL_FLUX_PARAMETER_DAY)
    et.soilFluxParameterNight = etIn.getParameterDouble(G.PARAM_SOIL_FLUX_PARAMETER_NIGHT)
} else if (model == "PROSPERO") {
    et = new ProsperoSolver(); et.input = etInput; et.variables = etVars; et.parameters = new Parameters()
    et.leafparameters = new Leaf(); et.typeOfCanopy = etIn.getParameterString(G.PARAM_TYPE_OF_CANOPY)
    soilE = new PenmanMonteithFAOSoilEvaporationSolverWithCanopy(); soilE.input = etInput; soilE.variables = etVars; soilE.parameters = new Parameters()
    total = new TotalEvapoTranspirationSolver(); total.input = etInput; total.variables = etVars; total.parameters = new Parameters()
}

// ---- BrokerGEO
def bIn = new BGCurrentStepInput(); bIn.z = richards.z; bIn.deltaZ = soilIn.spaceDelta; bIn.etaR = rootDepth
def broker
if (twoFlux) {
    bIn.etaE = etaE
    broker = new ETsBrokerTwoFluxesSolverMain(); broker.representativeEsModel = FluxSplitMethod.AVERAGE_WATER_WEIGHTED
    broker.representativeTsModel = FluxSplitMethod.ROOT_WATER_WEIGHTED
} else {
    broker = new ETsBrokerOneFluxSolverMain()
    broker.representativeTsModel = (model == "PT") ? FluxSplitMethod.ROOT_WATER_WEIGHTED : FluxSplitMethod.AVERAGE_WEIGHTED
}
broker.input = bIn; broker.variables = new BGProblemQuantities(); broker.useWaterStress = jarvis.useWaterStress

// ---- hourly ASCII summary (always written, small)
def csv = new File("${base}/${station}/${station}_${model}${tag}_hourly.csv").newPrintWriter()
csv.println("datetime_utc,precipitation_mm,ET_mm,E_mm,T_mm,theta_0_10cm,storage_0_root_mm,bottom_drainage_mm,runoff_mm,water_volume_error,theta_0_5cm,theta_root,dew_to_soil_mm,unmet_E_mm,unmet_T_mm,broker_uptake_mm,applied_uptake_mm")
// ---- time loop
def vars = [G.VAR_AIR_TEMPERATURE, G.VAR_WIND_VELOCITY, G.VAR_RELATIVE_HUMIDITY, G.VAR_SHORT_WAVE_RADIATION_DIRECT,
            G.VAR_SHORT_WAVE_RADIATION_DIFFUSE, G.VAR_LONG_WAVE_RADIATION, G.VAR_LEAF_AREA_INDEX, G.VAR_NET_RADIATION,
            G.VAR_SOIL_FLUX, G.VAR_ATMOSPHERIC_PRESSURE]
def outDb = HM.connectGeopackage(outGpkg)
double[] uptake = new double[KMAX]
double negSum = 0; int nNeg = 0
double cumP = 0, cumET = 0, cumE = 0, cumT = 0, maxErr = 0
int n = 0
def topIt = soilIn.iterateTimeseries("timeseries_topBC", startDate, endDate, 1000)
def botIt = soilIn.iterateTimeseries("timeseries_bottomBC", startDate, endDate, 1000)
def its = vars.collectEntries { v -> [(v): etIn.iterateTimeseries(v, startDate, endDate, 1000)] }
def soilOut = new Whetgeo1DOutputsHandler(outDb, 500)
def brokerOut = new BrokerGeoOutputsHandler(outDb, 500)
def etOut = new GeoetOutputsHandler(outDb, 500)
try {
    soilOut.describe(soilIn, TOP_COUPLED, BOTTOM_FREE_DRAINAGE)
    brokerOut.eta = soilIn.eta[0..<KREAL] as double[]
    while (topIt.next() && botIt.next() && its.values().every { it.next() }) {
        long ts = topIt.timestamp()
        double[] drv = null; double dew = 0
        if (model == "EXTERNAL") {
            drv = driver[HM.ts2str(ts).substring(0, 16)]
            assert drv != null : "driver has no row for " + HM.ts2str(ts)
            // negative E or T (condensation) is added to the soil surface input; the broker gets the positive parts
            dew = -Math.min(0.0, drv[1]) - Math.min(0.0, drv[2])
            richards.inTopBC = [(0): [drv[0] + dew] as double[]]
        } else {
        richards.inTopBC = [(0): topIt.values()]
        }
        richards.inBottomBC = [(0): botIt.values()]
        richards.inCurrentDate = HM.ts2str(ts)
        richards.stressedETs = uptake
        richards.solve()
        maxErr = Math.max(maxErr, Math.abs(richards.outErrorVolume))

        pre.inAirTemperature = [(0): its[G.VAR_AIR_TEMPERATURE].values()]
        pre.inWindVelocity = [(0): its[G.VAR_WIND_VELOCITY].values()]
        pre.inRelativeHumidity = [(0): its[G.VAR_RELATIVE_HUMIDITY].values()]
        pre.inShortWaveRadiationDirect = [(0): its[G.VAR_SHORT_WAVE_RADIATION_DIRECT].values()]
        pre.inShortWaveRadiationDiffuse = [(0): its[G.VAR_SHORT_WAVE_RADIATION_DIFFUSE].values()]
        pre.inLongWaveRadiation = [(0): its[G.VAR_LONG_WAVE_RADIATION].values()]
        pre.inLeafAreaIndex = [(0): its[G.VAR_LEAF_AREA_INDEX].values()]
        pre.inNetRadiation = [(0): its[G.VAR_NET_RADIATION].values()]
        pre.inSoilFlux = [(0): its[G.VAR_SOIL_FLUX].values()]
        pre.inAtmosphericPressure = [(0): its[G.VAR_ATMOSPHERIC_PRESSURE].values()]
        pre.process()
        roots.solve()
        jarvis.theta = richards.outWaterContent
        jarvis.solve()
        double etStep
        if (model == "PT") {
            et.stressFactor = jarvis.stressSun; et.process(); etStep = et.evapoTranspirationPT; bIn.transpiration = etStep
        } else if (model == "PM") {
            et.stressFactor = jarvis.stressSun; et.process(); etStep = et.evapoTranspirationPM
            // BrokerGEO's AverageWeightedMethod checks the split with a relative tolerance flux*(1 +/- 1e-8),
            // which always fails for a negative flux (dew). Negative ET is therefore not passed to the soil.
            if (etStep < 0) { nNeg++; negSum += etStep }
            bIn.transpiration = Math.max(0.0, etStep)
        } else if (model == "EXTERNAL") {
            bIn.transpiration = Math.max(0.0, drv[2]); bIn.evaporation = Math.max(0.0, drv[1]); bIn.GnE = jarvis.GnE
            etStep = drv[1] + drv[2]; cumE += drv[1]; cumT += drv[2]
        } else {
            et.stressSun = jarvis.stressSun; et.stressShade = jarvis.stressShade; et.process()
            soilE.evaporationStressWater = jarvis.evaporationStressWater; soilE.process()
            total.evaporation = soilE.evaporation; total.transpiration = et.transpiration; total.process()
            bIn.transpiration = et.transpiration; bIn.evaporation = soilE.evaporation; bIn.GnE = jarvis.GnE
            etStep = etVars.evapoTranspiration; cumE += soilE.evaporation; cumT += et.transpiration
        }
        bIn.rootDensity = roots.defRootDensity; bIn.GnT = jarvis.GnT; bIn.g = jarvis.g
        double unmetE = 0, unmetT = 0
        if (model == "EXTERNAL") {
            // The external surface model may ask for E (or T) from layers that WHETGEO has dried below the
            // wilting point; BrokerGEO then has zero weights and its mass check throws. The unmet flux is
            // dropped (recorded in the CSV); the next coupling iteration feeds the dry theta back to the surface model.
            try { broker.solve() } catch (RuntimeException ex1) {
                unmetE = bIn.evaporation; bIn.evaporation = 0.0
                try { broker.solve() } catch (RuntimeException ex2) {
                    unmetT = bIn.transpiration; bIn.transpiration = 0.0; broker.solve()
                }
            }
        } else
        try { broker.solve() } catch (Exception ex) {
            println "BROKER FAIL at " + HM.ts2str(ts) + " ET=" + etStep + " passed=" + bIn.transpiration + " evap=" + bIn.evaporation +
                " GnT=" + bIn.GnT + " g=" + bIn.g + " rootSum=" + (bIn.rootDensity as List).sum() + " stressSun=" + jarvis.stressSun
            throw ex }
        def sETs = twoFlux ? broker.StressedETs : broker.stressedETs
        uptake = Arrays.copyOf(sETs, KMAX)
        cumP += (model == "EXTERNAL" ? drv[0] + dew : topIt.values()[0]); cumET += etStep; n++

        boolean writeProfile = ((ts / 3600000L) % profileEvery) == 0
        if (writeProfile) {
        soilOut.timestamp = ts; soilOut.theta = richards.outWaterContent; soilOut.waterSuction = richards.outWaterSuctions
        soilOut.darcyVelocity = richards.outDarcyVelocity; soilOut.errorVolume = richards.outErrorVolume
        soilOut.topBC = richards.outTopBCValue; soilOut.bottomBC = richards.outBottomBCValue; soilOut.write()
        brokerOut.timestamp = ts; brokerOut.stressedETs = Arrays.copyOf(sETs, KREAL); brokerOut.writeStep()
        }
        etOut.timestamp = ts; etOut.evapoTranspiration = etStep
        if (model == "PROSPERO") {
            etOut.fluxEvapoTranspiration = etVars.fluxEvapoTranspiration; etOut.evaporation = etVars.evaporation
            etOut.fluxEvaporation = etVars.fluxEvaporation; etOut.transpiration = etVars.transpiration
            etOut.fluxTranspiration = etVars.fluxTranspiration
        } else if (model == "PM") {
            etOut.fluxEvapoTranspiration = etVars.fluxEvapoTranspirationPM
        }
        etOut.write()
        double s5 = 0, d5 = 0, srt = 0, drt = 0
        for (int i = 0; i < KREAL; i++) {
            double depth = -soilIn.eta[i]
            if (depth <= 0.05) { s5 += richards.outWaterContent[i] * soilIn.controlVolume[i]; d5 += soilIn.controlVolume[i] }
            if (depth <= Math.abs(rootDepth)) { srt += richards.outWaterContent[i] * soilIn.controlVolume[i]; drt += soilIn.controlVolume[i] }
        }
        double s10 = 0, d10 = 0, sr = 0
        for (int i = 0; i < KREAL; i++) {
            double depth = -soilIn.eta[i]
            if (depth <= 0.10) { s10 += richards.outWaterContent[i] * soilIn.controlVolume[i]; d10 += soilIn.controlVolume[i] }
            if (depth <= Math.abs(rootDepth)) sr += richards.outWaterContent[i] * soilIn.controlVolume[i] * 1000.0
        }
        double drain = -richards.outDarcyVelocity[0] * 3600.0 * 1000.0
        csv.println(String.format(Locale.ROOT, "%s,%.4f,%.5f,%.5f,%.5f,%.5f,%.3f,%.5f,%.5f,%.3e,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.8e", HM.ts2str(ts),
            model == "EXTERNAL" ? drv[0] + dew : topIt.values()[0], etStep,
            model == "PROSPERO" ? soilE.evaporation : (model == "EXTERNAL" ? drv[1] : Double.NaN),
            model == "PROSPERO" ? et.transpiration : (model == "EXTERNAL" ? drv[2] : Double.NaN),
            d10 > 0 ? s10 / d10 : Double.NaN, sr, drain, richards.outRunOff * 1000.0, richards.outErrorVolume, s5 / d5, srt / drt, dew, unmetE, unmetT, (sETs as List).take(KREAL).sum(), richards.outAppliedRootUptake == null ? Double.NaN : (richards.outAppliedRootUptake as List).take(KREAL).sum() * 1000.0))
        if (n % 2000 == 0) println "  " + HM.ts2str(ts) + "  P=" + String.format("%.0f", cumP) + " mm  ET=" + String.format("%.0f", cumET) + " mm"
    }
} finally {
    csv.close(); ([topIt, botIt] + its.values() + [soilOut, brokerOut, etOut, outDb, inDb]).each { try { it.close() } catch (e) {} }
}
if (nNeg > 0) println String.format("NOTE %s %s: %d hours of negative ET (%.2f mm) were not passed to the soil", station, model, nNeg, negSum)
println String.format("DONE %s %s steps=%d  P=%.1f mm  ET=%.1f mm  (E=%.1f T=%.1f)  max|water error|=%.2e  -> %s",
        station, model, n, cumP, cumET, cumE, cumT, maxErr, outGpkg)
