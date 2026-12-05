// Hour-by-hour two-way coupling: GEOET-Prospero of the EMS paper above ground, WHETGEO-1D + BrokerGEO below.
//
// The surface model runs month by month exactly as in the paper (same runner, configuration, forcing and
// surface/snow state chain). A SubsurfaceCoupler is installed in the runner: for every hour of the station cell
//   1. soilMoisture(): returns theta(0-5 cm) and theta(root zone) of the WHETGEO column after the previous hour;
//   2. the surface model solves the hour with them;
//   3. fluxes(): WHETGEO advances one hour (top input P - dSWE + condensation; root uptake of the previous
//      hour, as in GEOSPACE-1D), then BrokerGEO splits this hour's E and T over the column for the next step.
//
// usage: java -cp "<build>:<hortonmachine libs>/*" groovy.ui.GroovyMain run_coupled_hourly.groovy \
//        <station> <COUPLED|PASSTHROUGH> <forcingDir> <config> <initState|none> <outDir> <topbc.csv> <pftCache> <firstYear> <lastYear>
// PASSTHROUGH installs the coupler but returns NaN soil moisture: it must reproduce the stand-alone run.
import org.hortonmachine.HM
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler
import org.geoframe.whetgeo1d.io.Whetgeo1DOutputsHandler
import org.geoframe.whetgeo1d.solvers.RichardsSolverWithRootWaterUptake1D
import static org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.RichardsBoundaryConditionType.*
import org.geoframe.geoet.io.GeoetInputsHandler as G
import org.geoframe.geoet.io.InputPreprocessor
import org.geoframe.geoet.core.config.Parameters
import org.geoframe.geoet.core.state.ETCurrentStepInput
import org.geoframe.geoet.core.state.ETProblemQuantities
import org.geoframe.geoet.solvers.JarvisStressFactorSolver
import org.geoframe.geoet.solvers.RootDensitySolver
import org.geoframe.brokergeo.core.state.BGCurrentStepInput
import org.geoframe.brokergeo.core.state.BGProblemQuantities
import org.geoframe.brokergeo.core.fluxsplit.FluxSplitMethod
import org.geoframe.brokergeo.solvers.ETsBrokerTwoFluxesSolverMain
import org.geoframe.brokergeo.io.BrokerGeoOutputsHandler
import it.geoframe.blogspot.geoet.runner.ProsperoModelReadyNetcdfRunner as Runner
import it.geoframe.blogspot.geoet.runner.SubsurfaceCoupler
import org.joda.time.DateTime

def a = args as List
// Two ways to call it:
//  (1) GEOSPACE-1D style (csv station folder):  run_geoetp_coupled.groovy <station_folder> <geoetp_template.cfg> [firstYear lastYear]
//      inputs = the csv files of the folder (read in memory by the runner, no NetCDF), the folder's <station>.gpkg
//      (built by geospace_prepare_station.groovy), precipitation.csv (top boundary) and rootDepth.csv;
//      outputs in <station_folder>/geoetp_coupled/.  Main configuration: SPINUP_YEARS default 1, irrigation rule from
//      site_parameters.csv (irrigation_rule = deficit at the irrigated farms, none elsewhere); env variables override.
//  (2) original form (NetCDF forcing folder): <station> <COUPLED|PASSTHROUGH> <forcingDir> <config> <initState|none>
//      <outDir> <topbc.csv> <pftCache> <firstYear> <lastYear>
boolean csvMode = new File(a[0]).isDirectory()
def station, mode, forcingDir, cfg, initState, outDir, topbcCsv, pftCache, csvDir = null, site = [:]
int y0, y1
def readHm = { File f -> def m = [:]; f.eachLine { l -> if (l.startsWith(",") && l.length() > 17 && Character.isDigit(l.charAt(1))) { def p = l.split(",", -1); m[p[1].trim()] = p[2] as double } }; m }
if (csvMode) {
    csvDir = new File(a[0]).absoluteFile; station = csvDir.name; mode = "COUPLED"; forcingDir = csvDir.absolutePath; initState = "none"
    new File(csvDir, "site_parameters.csv").eachLine { l, i -> if (i > 1) { int c = l.indexOf(","); site[l.substring(0, c)] = l.substring(c + 1).replaceAll(/^"|"$/, "") } }
    y0 = a.size() > 3 ? (a[2] as int) : (site.period_start.substring(0, 4) as int)
    y1 = a.size() > 3 ? (a[3] as int) : (site.period_end.substring(0, 4) as int)
    outDir = (System.getenv("OUT_DIR") ?: new File(csvDir, "geoetp_coupled").absolutePath).toString(); new File(outDir).mkdirs()
    // configuration = template + this station's land-cover tiles
    cfg = "${outDir}/${station}_geoetp.cfg".toString()
    // file names in the template that are not absolute paths are taken relative to the template's folder
    def tdir = new File(a[1]).absoluteFile.parentFile
    def lines = new File(a[1]).readLines().collect { l ->
        def m = (l =~ /^(pft-tile-library|pft-parameter-library|land-cover-raster)\s*=\s*(.+)$/)
        if (m.matches() && !new File(m[0][2].trim()).isAbsolute()) "${m[0][1]} = ${new File(tdir, m[0][2].trim()).absolutePath}".toString() else l }
    new File(cfg).text = lines.join("\n") + "\npft-cell-override-file = " + new File(csvDir, "land_cover_tile_fractions.csv").absolutePath + "\n"
    // top boundary and root depth from the csv files (written in the format of the original topbc file)
    def q = readHm(new File(csvDir, "precipitation.csv")), rd = readHm(new File(csvDir, "rootDepth.csv"))
    topbcCsv = "${outDir}/${station}_topbc_from_csv.csv".toString()
    new File(topbcCsv).withPrintWriter { w -> w.println("datetime_utc,topBC_mm,root_depth_m"); q.each { k, v -> w.println("${k},${v},${rd[k]}") } }
    pftCache = "${outDir}/${station}_pft.bin".toString()
} else {
    (station, mode, forcingDir, cfg, initState, outDir, topbcCsv, pftCache) = a[0..7]
    y0 = a[8] as int; y1 = a[9] as int
}
boolean coupled = mode == "COUPLED"
// Surface storage cap (m): ponded water above it leaves as runoff after each hour, as WHETGEO does for TOP_DIRICHLET
// with maxPonding > 0 (in TOP_COUPLED it never does). env MAX_PONDING_M, default 0.005; <0 disables.
double maxPondM = (System.getenv("MAX_PONDING_M") ?: "0.005") as double
// Spin-up: number of repetitions of the first year before the run (env SPINUP_YEARS, default 0); outputs not written.
int spinupYears = (System.getenv("SPINUP_YEARS") ?: (csvMode ? "1" : "0")) as int
// Irrigation (env IRRIGATION_CSV: station,date): on each listed day the root-zone deficit to field capacity, computed at
// 00 UTC from the WHETGEO column, is applied uniformly over 24 h on top of P - dSWE. Volumes are not in the station
// files, so this "refill to FC" rule is an assumption.
// Optional third column volume_mm: a number = fixed depth applied that day; "ET" = model ET accumulated since the
// previous irrigation (drip replacement); empty/absent = refill to FC (previous rule).
def irrDates = [] as Set
def irrVol = [:]
// Generic irrigation rule (env IRR_RULE=deficit; 2026-11-20): no station information. At 00 UTC of each day in months
// IRR_MONTHS (default 4-9), if the root-zone available water (theta - WP)/(FC - WP) of the WHETGEO column is below
// 1 - IRR_MAD (FAO-56 depletion fraction p, default 0.5), the deficit to field capacity is applied over 24 h.
boolean irrRule = (System.getenv("IRR_RULE") != null ? System.getenv("IRR_RULE") : (csvMode ? (site.irrigation_rule ?: "none") : "")) == "deficit"
double irrMad = (System.getenv("IRR_MAD") ?: "0.5") as double
int irrM0 = ((System.getenv("IRR_MONTHS") ?: "4-9").split("-")[0]) as int, irrM1 = ((System.getenv("IRR_MONTHS") ?: "4-9").split("-")[1]) as int
if (System.getenv("IRRIGATION_CSV")) new File(System.getenv("IRRIGATION_CSV")).eachLine { l, i -> def f = l.split(",", -1); if (i > 1 && f[0] == station) { irrDates << f[1].trim(); if (f.size() > 2 && f[2].trim()) irrVol[f[1].trim()] = f[2].trim() } }
// Water table (env BOTTOM_HEAD_M): pressure head at the column base (m); replaces free drainage by a Dirichlet bottom.
String bottomHead = System.getenv("BOTTOM_HEAD_M")
def ST = System.getenv("STATIONS_DIR") ?: "stations"
new File(outDir).mkdirs()

// ---------------- WHETGEO-1D column + Jarvis (layer weights) + BrokerGEO, as in run_geospace.groovy ----------------
def inDb = HM.connectGeopackage(System.getenv("GPKG") ?: (csvMode ? new File(csvDir, "${station}.gpkg").absolutePath : "${ST}/${station}/${station}.gpkg"))
def soilIn = new Whetgeo1DInputsHandler(inDb); soilIn.read()
def etIn = new G(inDb); etIn.read()
def startDate = (System.getenv("TEST_START") ?: "${y0}-01-01 00:00").toString(), endDate = (System.getenv("TEST_END") ?: "${y1}-12-31 23:00").toString()
// TEST_START/TEST_END (optional, smoke tests only): the non-spin-up pass covers only this window; its forcing is read from
// TEST_FORCING_DIR (monthly files cut to the window). Without them the runner behaves exactly as before.
int testM0 = System.getenv("TEST_START") ? (startDate.substring(5, 7) as int) : 1, testM1 = System.getenv("TEST_END") ? (endDate.substring(5, 7) as int) : 12
int KMAX = soilIn.KMAX; int KREAL = KMAX - 1
double rootDepth = etIn.getParameterDouble(G.PARAM_ROOTS_DEPTH)
double etaE = etIn.getParameterDouble("jarvisEtaE")
def metaFile = new File("${ST}/${station}/station_meta.json")
int cell = (csvMode || !metaFile.exists()) ? 0 : new groovy.json.JsonSlurper().parse(metaFile).forcing_cell_index

def richards = new RichardsSolverWithRootWaterUptake1D()
soilIn.applyTo(richards)
richards.beta0 = -766.45; richards.referenceTemperatureSWRC = 293.15; richards.maxPonding = 0.0
richards.typeClosureEquation = ["Water Depth", "Van Genuchten"] as String[]
richards.typeEquationState = ["Water Depth", "Van Genuchten"] as String[]
richards.typeUHCModel = ["", "Mualem Van Genuchten"] as String[]
richards.typeUHCTemperatureModel = "notemperature"
richards.interfaceHydraulicConductivityModel = "max"
richards.topBCType = TOP_COUPLED; richards.bottomBCType = bottomHead ? BOTTOM_DIRICHLET : BOTTOM_FREE_DRAINAGE
richards.tTimeStep = 3600; richards.timeDelta = 3600; richards.delta = 0
richards.newtonTolerance = 1e-9; richards.nestedNewton = 1; richards.picardIteration = 1; richards.stationID = 0

// theta of the initial condition (van Genuchten, par1 = n, par2 = alpha) for the first hour before any Richards step
def thetaIC = { int i ->
    int pid = soilIn.parameterID[i]; double psi = soilIn.psi[i]
    double n = soilIn.par1SWRC[pid], al = soilIn.par2SWRC[pid], m = 1.0 - 1.0 / n
    psi >= 0 ? soilIn.thetaS[pid] : soilIn.thetaR[pid] + (soilIn.thetaS[pid] - soilIn.thetaR[pid]) * Math.pow(1.0 + Math.pow(al * Math.abs(psi), n), -m)
}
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
def jarvis = new JarvisStressFactorSolver()
jarvis.input = etInput; jarvis.variables = etVars
jarvis.thetaWp = soilIn.thetaWP; jarvis.thetaFc = soilIn.thetaFC
jarvis.z = richards.z; jarvis.deltaZ = soilIn.spaceDelta; jarvis.ID = soilIn.parameterID
jarvis.stressFactorModel = "LinearStressFactor"
jarvis.alpha = etIn.getParameterDouble(G.PARAM_ALPHA); jarvis.thetaR = etIn.getParameterDouble(G.PARAM_THETA)
jarvis.VPD0 = etIn.getParameterDouble(G.PARAM_VPD0); jarvis.T0 = etIn.getParameterDouble(G.PARAM_T0)
jarvis.Tl = etIn.getParameterDouble(G.PARAM_TL); jarvis.Th = etIn.getParameterDouble(G.PARAM_TH)
jarvis.useRadiationStress = true; jarvis.useTemperatureStress = true; jarvis.useVDPStress = true; jarvis.useWaterStress = true
jarvis.etaE = etaE
jarvis.representativeTranspirationSFModel = "RootDensityWeightedMethod"
jarvis.representativeEvaporationSFModel = "AverageMethod"
def bIn = new BGCurrentStepInput(); bIn.z = richards.z; bIn.deltaZ = soilIn.spaceDelta; bIn.etaR = rootDepth; bIn.etaE = etaE
def broker = new ETsBrokerTwoFluxesSolverMain(); broker.representativeEsModel = FluxSplitMethod.AVERAGE_WATER_WEIGHTED
broker.representativeTsModel = FluxSplitMethod.ROOT_WATER_WEIGHTED
broker.input = bIn; broker.variables = new BGProblemQuantities(); broker.useWaterStress = true

// top boundary (P - dSWE, mass consistent), hourly
def topbc = [:]; def rootSeries = [:]
new File(topbcCsv).eachLine { line, i -> if (i > 1) { def f = line.split(","); topbc[f[0].substring(0, 16)] = f[1] as double
    if (f.size() > 2) rootSeries[f[0].substring(0, 16)] = f[2] as double } }
// Root depth: the surface model's hourly root depth (column 3 of the top-boundary file, whole cm) when present, so that
// both components see the same root zone; otherwise the fixed GEOSPACE depth.
boolean dynamicRoots = !rootSeries.isEmpty() && System.getenv("DYNAMIC_ROOTS") != "0"
// Root depth is used in whole cm (cell faces of the 1-cm column). A depth that falls on a node (e.g. 0.125 m from the
// csv files) makes BrokerGEO return no uptake for that step.
def rootCm = { double r -> Math.max(0.02, Math.rint(r * 100.0) / 100.0) }
double rdNow = Math.abs(rootDepth)
// Root-zone theta handed to the surface model: "effective" (default) = WP_rz + (FC_rz - WP_rz) * mean over root-zone
// cells of clip((theta_i - WP_i)/(FC_i - WP_i), 0, 1), so cells below their own wilting point add no available water,
// as in WHETGEO's per-cell uptake limit; "mean" = thickness-weighted mean theta (previous behaviour).
String rootThetaMode = System.getenv("ROOT_THETA_MODE") ?: "effective"

def vars = [G.VAR_AIR_TEMPERATURE, G.VAR_WIND_VELOCITY, G.VAR_RELATIVE_HUMIDITY, G.VAR_SHORT_WAVE_RADIATION_DIRECT,
            G.VAR_SHORT_WAVE_RADIATION_DIFFUSE, G.VAR_LONG_WAVE_RADIATION, G.VAR_LEAF_AREA_INDEX, G.VAR_NET_RADIATION,
            G.VAR_SOIL_FLUX, G.VAR_ATMOSPHERIC_PRESSURE]
def openIts = { String a0, String a1 -> vars.collectEntries { v -> [(v): etIn.iterateTimeseries(v, a0, a1, 1000)] } }
def its = null
def outDb = HM.connectGeopackage("${outDir}/${station}_coupled_output.gpkg".toString())
def soilOut = new Whetgeo1DOutputsHandler(outDb, 500)
def brokerOut = new BrokerGeoOutputsHandler(outDb, 500)
soilOut.describe(soilIn, TOP_COUPLED, bottomHead ? BOTTOM_DIRICHLET : BOTTOM_FREE_DRAINAGE)
brokerOut.eta = soilIn.eta[0..<KREAL] as double[]
def csv = new File("${outDir}/${station}_hourly.csv").newPrintWriter()
csv.println("datetime_utc,precipitation_mm,ET_mm,E_mm,T_mm,theta_0_10cm,storage_0_root_mm,bottom_drainage_mm,runoff_mm,water_volume_error,theta_0_5cm,theta_root,dew_to_soil_mm,unmet_E_mm,unmet_T_mm,broker_uptake_mm,applied_uptake_mm,irrigation_mm")

double[] uptake = new double[KMAX]
def thetaNow = { ->
    double s5 = 0, d5 = 0, sr = 0, dr = 0, s10 = 0, d10 = 0, fc = 0, wp = 0, rel = 0
    double zr = Math.max(rdNow, 0.02)
    for (int i = 0; i < KREAL; i++) {
        double depth = -soilIn.eta[i], th = richards.outWaterContent != null ? richards.outWaterContent[i] : thetaIC(i)
        double dz = soilIn.controlVolume[i]; int pid = soilIn.parameterID[i]
        if (depth <= 0.05) { s5 += th * dz; d5 += dz }
        if (depth <= 0.10) { s10 += th * dz; d10 += dz }
        if (depth <= zr) {
            sr += th * dz; dr += dz; fc += soilIn.thetaFC[pid] * dz; wp += soilIn.thetaWP[pid] * dz
            rel += Math.min(1.0, Math.max(0.0, (th - soilIn.thetaWP[pid]) / (soilIn.thetaFC[pid] - soilIn.thetaWP[pid]))) * dz
        }
    }
    double thRoot = rootThetaMode == "mean" ? sr / dr : wp / dr + (fc / dr - wp / dr) * rel / dr
    [s5 / d5, thRoot, s10 / d10, sr * 1000.0]
}
// initial theta (hydrostatic IC) before the first Richards step: one zero-flux step would change it, so compute it
// from the IC with the van Genuchten curve via a dummy solve is avoided; instead the first hour uses the IC theta
// that WHETGEO reports after its first solve with zero fluxes is NOT used. We run the first hour with a tiny solve:
double[] firstTheta = null
int n = 0; double maxErr = 0, cumP = 0, cumE = 0, cumT = 0, cumUnmet = 0, cumRunoff = 0
boolean spinning = false
double irrToday = 0, cumIrr = 0, etSinceIrr = 0; int hoursSinceIrr = 1000000
def etBuf = new ArrayDeque<Double>()   // hourly ET of the last 240 h (drip replacement window)
String expected = null
def coupler = new SubsurfaceCoupler() {
    double[] soilMoisture(int sourceCell, DateTime date) {
        if (sourceCell != cell) return null
        if (!coupled) return [Double.NaN, Double.NaN] as double[]
        if (dynamicRoots) { Double r = rootSeries[date.toString("yyyy-MM-dd HH:mm")]; if (r != null) rdNow = rootCm(r) }
        def t = thetaNow(); return [t[0], t[1]] as double[]
    }
    void fluxes(int sourceCell, DateTime date, double E, double T, double ET) {
        if (sourceCell != cell) return
        String key = date.toString("yyyy-MM-dd HH:mm")
        Double q = topbc[key]; assert q != null : "no top boundary for " + key
        if (dynamicRoots) { rdNow = rootCm(rootSeries[key]); bIn.etaR = -rdNow }
        // WHETGEO hour: input + condensation, uptake of the previous hour
        double dew = -Math.min(0.0, E) - Math.min(0.0, T)
        if (key.endsWith("00:00")) {
            irrToday = 0
            boolean trig = irrDates.contains(key.substring(0, 10))
            if (!trig && irrRule) {
                int mo = key.substring(5, 7) as int
                if (mo >= irrM0 && mo <= irrM1) {
                    double num = 0, den = 0
                    for (int i = 0; i < KREAL; i++) if (-soilIn.eta[i] <= rdNow) {
                        double th = richards.outWaterContent != null ? richards.outWaterContent[i] : thetaIC(i)
                        int pid = soilIn.parameterID[i]; double dz = soilIn.controlVolume[i]
                        num += Math.max(0.0, th - soilIn.thetaWP[pid]) * dz; den += (soilIn.thetaFC[pid] - soilIn.thetaWP[pid]) * dz
                    }
                    if (den > 0 && num / den < 1.0 - irrMad) trig = true
                }
            }
            if (trig) {
                double def0 = 0
                for (int i = 0; i < KREAL; i++) if (-soilIn.eta[i] <= rdNow) {
                    double th = richards.outWaterContent != null ? richards.outWaterContent[i] : thetaIC(i)
                    def0 += Math.max(0.0, soilIn.thetaFC[soilIn.parameterID[i]] - th) * soilIn.controlVolume[i] * 1000.0
                }
                String dkey = key.substring(0, 10); String vs = irrVol[dkey]
                if (vs == null) irrToday = def0 / 24.0
                else if (vs.equalsIgnoreCase("ET")) irrToday = Math.min(etSinceIrr, (etBuf.sum() ?: 0.0) as double) / 24.0
                else irrToday = (vs as double) / 24.0
                etSinceIrr = 0
                hoursSinceIrr = 0
            }
        }
        richards.inTopBC = [(0): [q + dew + irrToday] as double[]]
        richards.inBottomBC = [(0): [bottomHead ? (bottomHead as double) : 0.0] as double[]]
        richards.inCurrentDate = key
        richards.stressedETs = uptake
        richards.solve()
        maxErr = Math.max(maxErr, Math.abs(richards.outErrorVolume))
        double runoff = 0
        if (maxPondM >= 0) {
            double[] ws = richards.@variables.waterSuctions
            // irrigated basins/furrows hold the water: on irrigation days the cap is MAX_PONDING_IRR_M (default 0.10 m)
            double cap = hoursSinceIrr < 48 ? ((System.getenv("MAX_PONDING_IRR_M") ?: "0.10") as double) : maxPondM
            if (ws[KMAX - 1] > cap) { runoff = (ws[KMAX - 1] - cap) * 1000.0; ws[KMAX - 1] = cap }
        }
        hoursSinceIrr++
        double etH = Math.max(0.0, E) + Math.max(0.0, T); etSinceIrr += etH; etBuf.addLast(etH); if (etBuf.size() > 240) etBuf.removeFirst()
        // Jarvis layer weights with this hour's meteorology, then the broker split of this hour's E and T
        its.values().each { assert it.next() }
        long ts = its[G.VAR_AIR_TEMPERATURE].timestamp()
        assert HM.ts2str(ts).substring(0, 16) == key : "met " + HM.ts2str(ts) + " vs surface " + key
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
        pre.process(); roots.solve()
        jarvis.theta = richards.outWaterContent; jarvis.solve()
        bIn.rootDensity = roots.defRootDensity; bIn.GnT = jarvis.GnT; bIn.GnE = jarvis.GnE; bIn.g = jarvis.g
        bIn.evaporation = Math.max(0.0, E); bIn.transpiration = Math.max(0.0, T)
        double unmetE = 0, unmetT = 0
        try { broker.solve() } catch (RuntimeException ex1) {
            unmetE = bIn.evaporation; bIn.evaporation = 0.0
            try { broker.solve() } catch (RuntimeException ex2) { unmetT = bIn.transpiration; bIn.transpiration = 0.0; broker.solve() }
        }
        uptake = Arrays.copyOf(broker.StressedETs, KMAX)
        if (spinning) { its.values(); return }
        def th = thetaNow()
        double drain = -richards.outDarcyVelocity[0] * 3600.0 * 1000.0
        double applied = richards.outAppliedRootUptake == null ? Double.NaN : (richards.outAppliedRootUptake as List).take(KREAL).sum() * 1000.0
        csv.println(String.format(Locale.ROOT, "%s:00,%.4f,%.5f,%.5f,%.5f,%.5f,%.3f,%.5f,%.5f,%.3e,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f",
            key, q + dew + irrToday, ET, E, T, th[2], th[3], drain, runoff, richards.outErrorVolume, th[0], th[1], dew,
            unmetE, unmetT, (broker.StressedETs as List).take(KREAL).sum(), applied, irrToday))
        if (((ts / 3600000L) % 24) == 0) {
            soilOut.timestamp = ts; soilOut.theta = richards.outWaterContent; soilOut.waterSuction = richards.outWaterSuctions
            soilOut.darcyVelocity = richards.outDarcyVelocity; soilOut.errorVolume = richards.outErrorVolume
            soilOut.topBC = richards.outTopBCValue; soilOut.bottomBC = richards.outBottomBCValue; soilOut.write()
            brokerOut.timestamp = ts; brokerOut.stressedETs = Arrays.copyOf(broker.StressedETs, KREAL); brokerOut.writeStep()
        }
        n++; cumP += q + dew; cumE += E; cumT += T; cumUnmet += unmetE + unmetT; cumRunoff += runoff; cumIrr += irrToday
    }
}
Runner.COUPLER = coupler

// csv mode: PFT fraction cache of this cell (land_cover_tile_fractions.csv), written once by a one-day dry run
if (csvMode && !new File(pftCache).exists()) {
    def tmp = new File(outDir, "pftcache_tmp"); tmp.mkdirs()
    def saved = Runner.COUPLER; Runner.COUPLER = null
    Runner.main((["--config", cfg, "--input", forcingDir, "--output", "${tmp}/c.nc", "--year", "${y0}", "--start-date", "${y0}-01-01T00:00",
                  "--output-interval", "daily", "--quiet-model-output", "true", "--surface-temperature-cold-start", "true",
                  "--surface-state-out", "${tmp}/s.csv", "--pft-fraction-cache", pftCache]).collect { it.toString() } as String[])
    Runner.COUPLER = saved; tmp.deleteDir()
}
// PREPARE_ONLY=1 (csv mode): stop after writing the configuration, top-boundary file and PFT cache (used by the conversion route)
if (csvMode && System.getenv("PREPARE_ONLY")) { println "PREPARED ${station}: ${cfg}, ${pftCache}"; csv.close(); outDb.close(); inDb.close(); return }
// ---------------- surface model, month by month, same chain as the paper ----------------
String prev = initState == "none" ? null : initState
// (1..0) is a two-element reverse range in Groovy, so build the spin-up list explicitly
def passes = ((0..<spinupYears).collect { [y0, true] }) + (y0..y1).collect { [it, false] }
int lastSpinYear = -1
for (pass in passes) {
    int y = pass[0]; spinning = pass[1]
    if (spinning || y == y0) { if (its != null) its.values().each { it.close() }
        its = spinning ? openIts("${y0}-01-01 00:00".toString(), "${y0}-12-31 23:00".toString()) : openIts(startDate, endDate) }
    for (int m = (spinning ? 1 : testM0); m <= (spinning ? 12 : testM1); m++) {
        def mm = String.format("%02d", m)
        def fdir = (!spinning && System.getenv("TEST_FORCING_DIR")) ? System.getenv("TEST_FORCING_DIR") : forcingDir
        def sub = spinning ? "spinup/" : ""
        def o = "${outDir}/${sub}surface/${y}/prospero_${y}_${mm}_hourly.nc"; new File(o).parentFile.mkdirs()
        def so = "${outDir}/${sub}surface/state_${y}_${mm}.csv"
        def rargs = ["--config", cfg, "--pft-fraction-cache", pftCache, "--pft-cache-read-only", "true",
                     "--input", csvMode ? forcingDir : "${fdir}/y${y}/prospero_hourly_${y}_${mm}.nc", "--output", o, "--year", "${y}",
                     "--start-date", (!spinning && System.getenv("TEST_START") && m == testM0) ? startDate.replace(" ", "T") : "${y}-${mm}-01T00:00", "--surface-state-out", so]
        if (prev != null) rargs += ["--surface-state-in", prev]
        Runner.main(rargs.collect { it.toString() } as String[])
        prev = so
    }
    System.err.println("  ${station} ${mode} year ${y}${spinning ? ' (spin-up)' : ''} done, hours ${n}")
}
csv.close(); soilOut.close(); brokerOut.close(); outDb.close(); its.values().each { it.close() }; inDb.close()
println String.format(Locale.ROOT, "DONE %s %s hours=%d P_in=%.1f E=%.1f T=%.1f unmet=%.1f runoff=%.1f irrigation=%.1f spinup=%d bottomHead=%s max|water error|=%.2e",
        station, mode, n, cumP, cumE, cumT, cumUnmet, cumRunoff, cumIrr, spinupYears, bottomHead ?: "free", maxErr)
