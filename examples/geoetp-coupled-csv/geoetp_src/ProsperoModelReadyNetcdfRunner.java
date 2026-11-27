package it.geoframe.blogspot.geoet.runner;

import it.geoframe.blogspot.geoet.data.Parameters;
import it.geoframe.blogspot.geoet.data.ProblemQuantities;
import it.geoframe.blogspot.geoet.inout.InputTimeSeries;
import it.geoframe.blogspot.geoet.soilevaporation.solver.PMEvaporationFromSoilCanopySolverMain;
import it.geoframe.blogspot.geoet.stressfactor.solver.ProsperoPMStressFactorSolverMain;
import it.geoframe.blogspot.geoet.stressfactor.methods.FaoWaterStress;
import it.geoframe.blogspot.geoet.totalEvapoTranspiration.TotalEvapoTranspirationSolverMain;
import it.geoframe.blogspot.geoet.transpiration.data.ComputeQuantitiesProspero;
import it.geoframe.blogspot.geoet.transpiration.data.Leaf;
import it.geoframe.blogspot.geoet.transpiration.methods.PressureMethods;
import it.geoframe.blogspot.geoet.transpiration.solver.ProsperoSolverMain;
import java.io.OutputStream;
import java.io.PrintStream;
import java.io.BufferedReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.joda.time.LocalDateTime;
import org.joda.time.DateTime;
import org.joda.time.DateTimeZone;
import ucar.ma2.Array;
import ucar.ma2.ArrayFloat;
import ucar.ma2.ArrayInt;
import ucar.ma2.DataType;
import ucar.ma2.Index;
import ucar.nc2.Attribute;
import ucar.nc2.Dimension;
import ucar.nc2.NetcdfFile;
import ucar.nc2.NetcdfFileWriter;
import ucar.nc2.NetcdfFiles;
import ucar.nc2.Variable;
import ucar.nc2.time.CalendarDate;
import ucar.nc2.time.CalendarDateUnit;

public class ProsperoModelReadyNetcdfRunner {

    private static final float FILL = -9999.0f;

    private static final String[] INPUT_NAMES = {
        "air_temperature",
        "wind_velocity",
        "relative_humidity",
        "shortwave_direct_radiation",
        "shortwave_diffuse_radiation",
        "longwave_radiation",
        "net_radiation",
        "leaf_area_index",
        "atmospheric_pressure",
        "soil_moisture",
        "soil_heat_flux",
        "root_depth",
        "canopy_height",
        "snow_water_equivalent",
        "surface_albedo",
        "precipitation",
        "soil_reference_temperature",
        "soil_thermal_conductivity_dynamic",
        "soil_volumetric_heat_capacity_dynamic",
        "snow_thermal_resistance",
        "root_zone_soil_moisture"
    };

    private static final Map<String,String> REQUIRED_INPUT_UNITS = new LinkedHashMap<String,String>();
    static {
        REQUIRED_INPUT_UNITS.put("air_temperature", "K");
        REQUIRED_INPUT_UNITS.put("wind_velocity", "m s-1");
        REQUIRED_INPUT_UNITS.put("relative_humidity", "%");
        REQUIRED_INPUT_UNITS.put("shortwave_direct_radiation", "W m-2");
        REQUIRED_INPUT_UNITS.put("shortwave_diffuse_radiation", "W m-2");
        REQUIRED_INPUT_UNITS.put("longwave_radiation", "W m-2");
        REQUIRED_INPUT_UNITS.put("net_radiation", "W m-2");
        REQUIRED_INPUT_UNITS.put("leaf_area_index", "1");
        REQUIRED_INPUT_UNITS.put("atmospheric_pressure", "Pa");
        REQUIRED_INPUT_UNITS.put("soil_moisture", "m3 m-3");
        REQUIRED_INPUT_UNITS.put("soil_heat_flux", "W m-2");
        REQUIRED_INPUT_UNITS.put("root_depth", "m");
        REQUIRED_INPUT_UNITS.put("canopy_height", "m");
        REQUIRED_INPUT_UNITS.put("surface_albedo", "1");
        REQUIRED_INPUT_UNITS.put("soil_reference_temperature", "K");
        REQUIRED_INPUT_UNITS.put("soil_thermal_conductivity_dynamic", "W m-1 K-1");
        REQUIRED_INPUT_UNITS.put("soil_volumetric_heat_capacity_dynamic", "J m-3 K-1");
        REQUIRED_INPUT_UNITS.put("snow_thermal_resistance", "m2 K W-1");
        REQUIRED_INPUT_UNITS.put("root_zone_soil_moisture", "m3 m-3");
    }

    /** Optional hour-by-hour subsurface coupling (see SubsurfaceCoupler); null = stand-alone model. */
    public static volatile SubsurfaceCoupler COUPLER = null;
    /** Root-zone soil moisture handed over by the coupler for the cell-hour being solved; NaN = none. */
    private static double couplerRootZone = Double.NaN;

    public static void main(String[] rawArgs) throws Exception {
        Args args = Args.parse(rawArgs);
        run(args);
    }

    public static void run(Args args) throws Exception {
        InputBundle inputs = InputBundle.open(args);
        NetcdfFile nc = inputs.primary;
        NetcdfFileWriter writer = null;
        PrintStream originalOut = System.out;
        try {
            int timeLen = dimension(nc, args.timeDimension);
            int cellLen = dimension(nc, args.cellDimension);
            int year = args.year != null ? args.year : yearFromPath(args.input);
            DateTime configuredStart = args.startDate != null ? args.startDate : new DateTime(year, 1, 1, 0, 0, DateTimeZone.UTC);
            TimeAxis timeAxis = inputs.validateCoordinates(args, timeLen, cellLen, configuredStart);
            DateTime start = timeAxis.dates[0];
            SpatialAxis spatialAxis = SpatialAxis.read(inputs, args, cellLen);
            Map<String, Variable> variables = requireVariables(inputs, args, timeLen, cellLen);
            StaticCells staticCells = readStaticCells(inputs, args, cellLen);
            double[] urbanHoldoutAlpha = loadUrbanHoldoutAlpha(args.urbanHoldoutAlphaFile, cellLen);
            PrognosticSoilWater[] soilWater = args.usePrognosticSoilWater
                    ? PrognosticSoilWater.load(args.prognosticStateIn, cellLen) : null;
            /*
             * The state file now carries two independent things: the prognostic surface
             * temperature of Experiment 2 and the layered snow profile of Experiment 3B.
             * Either one alone is a reason to create it.  When only the snow profile is
             * wanted the surface temperature is not used at all, so a missing pair is not
             * an error there and the loader is told so - the strictness exists to stop a
             * surface temperature cold-starting and emitting a storage pulse that looks
             * like physics, and that pulse cannot happen when the capacity is off.
             */
            SurfaceTemperatureState surfaceState =
                    (args.prognosticSurfaceTemperature || args.snowHeatStorage)
                    ? SurfaceTemperatureState.load(args.surfaceStateIn, cellLen,
                            args.surfaceTemperatureColdStart || !args.prognosticSurfaceTemperature)
                    : null;
            double[] reservoirDepth = args.usePrognosticSoilWater
                    ? loadReservoirDepth(args.prognosticReservoirDepthFile, cellLen) : null;
            if (args.useFractionalPft && new java.io.File(args.input).isDirectory()
                    && (args.pftCellOverrideFile == null || args.pftCellOverrideFile.trim().isEmpty()))
                throw new IllegalArgumentException("csv station input needs pft-cell-override-file = <station>/land_cover_tile_fractions.csv");
            PftTileGrid pft = args.useFractionalPft
                    ? PftTileGrid.load(args.input, args.landCoverRaster,
                            args.pftTileLibrary, args.pftParameterLibrary,
                            args.activePftClasses, args.pftFractionCache,
                            args.pftCellIdVariable, args.pftXVariable, args.pftYVariable,
                            !args.pftCacheReadOnly, args.urbanZeroTileFallback)
                            .withCellTileOverrides(args.pftCellOverrideFile)
                    : null;
            int[] retained = retainedCells(cellLen, pft);
            int stepsPerDay = dailySteps(args, timeLen);
            int outputTimeLen = "daily".equals(args.outputInterval)
                    ? (timeLen + stepsPerDay - 1) / stepsPerDay : timeLen;
            List<OutputSpec> outputSpecs = OutputSpec.select(args.outputProfile, args.outputVariables);
            if(args.validateOnly){
                System.out.println("PREFLIGHT OK: "+args.input+"; "+timeLen+" time steps, "+cellLen
                        +" coordinate points, units/grid/time validated.");
                return;
            }

            writer = createWriter(args.output, outputTimeLen, retained.length, start, args, outputSpecs,
                    timeAxis, spatialAxis);
            OutputVars out = OutputVars.find(writer);
            writeCoordinates(writer,out,timeAxis,spatialAxis,retained,stepsPerDay,args.outputInterval);

            if (args.quietModelOutput) {
                System.setOut(new PrintStream(OutputStream.nullOutputStream()));
            }

            int outputOffset = 0;
            int blockSize = Math.min(args.cellBlock, cellLen);
            for (int source0 = 0; source0 < cellLen; source0 += blockSize) {
                int sourceCount = Math.min(blockSize, cellLen - source0);
                DynamicBlock block = DynamicBlock.read(variables, timeLen, source0, sourceCount);
                List<Integer> sourceInBlock = new ArrayList<Integer>();
                for (int c = 0; c < sourceCount; c++) {
                    if (pft == null || pft.cells[source0 + c].pft.length > 0) sourceInBlock.add(c);
                }
                if (sourceInBlock.isEmpty()) continue;
                Map<OutputSpec, ArrayFloat.D2> arrays = new LinkedHashMap<OutputSpec, ArrayFloat.D2>();
                for (OutputSpec spec : outputSpecs) {
                    ArrayFloat.D2 values = new ArrayFloat.D2(outputTimeLen, sourceInBlock.size());
                    for (int row = 0; row < outputTimeLen; row++) {
                        for (int column = 0; column < sourceInBlock.size(); column++) values.set(row, column, FILL);
                    }
                    arrays.put(spec, values);
                }

                for (int outCell = 0; outCell < sourceInBlock.size(); outCell++) {
                    int local = sourceInBlock.get(outCell);
                    int sourceCell = source0 + local;
                    Map<OutputSpec, int[]> validCounts = new LinkedHashMap<OutputSpec, int[]>();
                    for (OutputSpec spec : outputSpecs) validCounts.put(spec, new int[outputTimeLen]);
                    /*
                     * The cell loop is outer and the time loop inner, so the prognostic reservoir
                     * integrates forward within this invocation with a plain local state. Across
                     * invocations — one monthly forcing file each — continuity is carried by the
                     * state file.
                     */
                    PrognosticSoilWater water = soilWater != null ? soilWater[sourceCell] : null;
                    double previousEvapoTranspiration = 0.0;
                    for (int t = 0; t < timeLen; t++) {
                        DateTime date = timeAxis.dates[t];
                        double prognosticSoilMoisture = Double.NaN;
                        if (water != null) {
                            if (!water.initialised()) {
                                double seed = args.inputValue("soil_moisture", block, t, local);
                                water.initialise(isMissing(seed)
                                        ? Parameters.getInstance().defaultSoilMoisture : seed);
                            }
                            double[] limits = cellSoilWaterLimits(staticCells, sourceCell, args);
                            double saturation = staticCells.soilThetaSaturation != null
                                    && Double.isFinite(staticCells.soilThetaSaturation[sourceCell])
                                    && staticCells.soilThetaSaturation[sourceCell] > limits[0]
                                    ? staticCells.soilThetaSaturation[sourceCell]
                                    : limits[0] * 1.25;
                            /*
                             * Reservoir thickness. The dynamic root depth is the default so the
                             * original behaviour is reproducible, but at the cells whose root
                             * depth follows a growth curve it falls to 0.04 m, which shrinks the
                             * bucket to 40 mm of water and makes theta hyper-responsive. Supplying
                             * a per-cell mature depth makes the soil column a fixed physical
                             * property while uptake stays seasonal.
                             */
                            double zr = defaultIfMissing(
                                    args.inputValue("root_depth", block, t, local),
                                    Parameters.getInstance().defaultRootDepth);
                            if (reservoirDepth != null
                                    && Double.isFinite(reservoirDepth[sourceCell])
                                    && reservoirDepth[sourceCell] > 0.0) {
                                zr = reservoirDepth[sourceCell];
                            }
                            prognosticSoilMoisture = water.step(
                                    args.inputValue("precipitation", block, t, local),
                                    args.inputValue("snow_water_equivalent", block, t, local),
                                    args.inputValue("air_temperature", block, t, local),
                                    previousEvapoTranspiration,
                                    limits[0], limits[1], saturation, zr,
                                    args.prognosticDrainageTauHours, args.prognosticMeltTauHours,
                                    args.prognosticSnowThresholdMm,
                                    args.prognosticResidualFraction);
                        }
                        couplerRootZone = Double.NaN;
                        SubsurfaceCoupler coupler = COUPLER;
                        double[] coupledTheta = coupler != null ? coupler.soilMoisture(sourceCell, date) : null;
                        if (coupledTheta != null) {
                            if (Double.isFinite(coupledTheta[0])) prognosticSoilMoisture = coupledTheta[0];
                            if (coupledTheta.length > 1) couplerRootZone = coupledTheta[1];
                        }
                        Result result = runCell(block, t, local, staticCells, sourceCell,
                                date, args, pft, urbanHoldoutAlpha, prognosticSoilMoisture,
                                surfaceState);
                        if (coupledTheta != null) {
                            coupler.fluxes(sourceCell, date, result.evaporation, result.transpiration,
                                    result.evapoTranspiration);
                        }
                        if (water != null) {
                            previousEvapoTranspiration = result.evapoTranspiration;
                        }
                        int outputRow = "daily".equals(args.outputInterval) ? t / stepsPerDay : t;
                        for (OutputSpec spec : outputSpecs) {
                            double value = spec.value(result);
                            if (!Double.isFinite(value)) continue;
                            ArrayFloat.D2 array = arrays.get(spec);
                            float previous = array.get(outputRow, outCell);
                            array.set(outputRow, outCell,
                                    (previous == FILL ? 0.0f : previous) + (float) value);
                            validCounts.get(spec)[outputRow]++;
                        }
                    }
                    if ("daily".equals(args.outputInterval)) {
                        for (int row = 0; row < outputTimeLen; row++) {
                            for (OutputSpec spec : outputSpecs) if (!spec.sum
                                    && validCounts.get(spec)[row] > 0) {
                                ArrayFloat.D2 array = arrays.get(spec);
                                array.set(row, outCell, array.get(row, outCell) / validCounts.get(spec)[row]);
                            }
                        }
                    }
                }

                System.setOut(originalOut);
                writeBlock(writer, out, outputOffset, arrays);
                outputOffset += sourceInBlock.size();
                System.err.printf("wrote %d of %d retained cells%n", outputOffset, retained.length);
                long soilHours = soilCellHours();
                if (soilHours > 0 && (soilLimitsFallbackCellHours() > 0 || soilBelowWiltingCellHours() > 0)) {
                    System.err.printf(
                        "SOIL-WATER DIAGNOSTIC %d of %d cell-hours used the scalar root-zone "
                        + "limits fallback (%.1f %%); %d of %d had soil moisture below the "
                        + "wilting point in use (%.1f %%), where the FAO water stress is zero "
                        + "and the leaf has no latent sink.%n",
                        soilLimitsFallbackCellHours(), soilHours,
                        100.0*soilLimitsFallbackCellHours()/soilHours,
                        soilBelowWiltingCellHours(), soilHours,
                        100.0*soilBelowWiltingCellHours()/soilHours);
                }
                // Leaf energy balance bracket failures. Previously silent: the bisection
                // converged to an endpoint and left the residual unclosed with no signal.
                // Reported, not repaired - widening the bracket would close the budget at a
                // leaf temperature ~100 K above air. See NonlinearLeafEnergyBalanceSolver.
                long leafBracketFailures = it.geoframe.blogspot.geoet.transpiration.methods
                        .NonlinearLeafEnergyBalanceSolver.bracketFailureCount();
                if (leafBracketFailures > 0) {
                    System.err.printf(
                        "WARNING leaf energy balance bracket failed in %d solves; "
                        + "worst unclosed residual %.3f W m-2. Leaf temperature is a bracket "
                        + "endpoint there, not a solution, and that energy is in no term.%n",
                        leafBracketFailures, it.geoframe.blogspot.geoet.transpiration.methods
                            .NonlinearLeafEnergyBalanceSolver.worstUnclosedResidual());
                } else {
                    System.err.println("leaf energy balance bracket contained a root in every solve");
                }
                // Soil surface energy balance. Same question as the leaf, asked of the other
                // branch: its bracket is Ta +/- 60 K with a loop that widens to +/- 220 K
                // rather than reporting, so a returned temperature may be an endpoint of a
                // widened bracket. Counting only; nothing here changes a value.
                long soilSolves = it.geoframe.blogspot.geoet.soilevaporation.methods
                        .SoilEnergyBalanceSolver.soilSolveCount();
                if (soilSolves > 0) {
                    long expansions = it.geoframe.blogspot.geoet.soilevaporation.methods
                            .SoilEnergyBalanceSolver.soilBracketExpansionCount();
                    long unconverged = it.geoframe.blogspot.geoet.soilevaporation.methods
                            .SoilEnergyBalanceSolver.soilUnconvergedCount();
                    System.err.printf(
                        "SOIL-ENERGY DIAGNOSTIC %d solves; %d widened the bracket beyond "
                        + "Ta +/- 60 K (widest half-bracket %.1f K); %d ended above the 0.01 "
                        + "W m-2 tolerance (worst |balance| %.4f W m-2).%n",
                        soilSolves, expansions, it.geoframe.blogspot.geoet.soilevaporation.methods
                            .SoilEnergyBalanceSolver.soilWidestBracketK(),
                        unconverged, it.geoframe.blogspot.geoet.soilevaporation.methods
                            .SoilEnergyBalanceSolver.soilWorstUnconvergedResidual());
                }
                if (args.quietModelOutput) {
                    System.setOut(new PrintStream(OutputStream.nullOutputStream()));
                }
            }
            /*
             * End state plus the flux totals accumulated over this invocation. The totals are the
             * water-balance audit: storage change must equal infiltration minus evapotranspiration,
             * drainage, runoff and the floor residual.
             */
            if (soilWater != null) {
                PrognosticSoilWater.save(args.prognosticStateOut, soilWater);
            }
            if (surfaceState != null) {
                // Completeness is checked once the first timestep has established which
                // cell/PFT pairs this run actually uses; pairs left in the file that this
                // run does not use are counted and reported rather than dropped silently.
                surfaceState.noteUnused();
                surfaceState.save(args.surfaceStateOut);
                System.err.println("[surface state] pairs=" + surfaceState.pairs()
                        + " snow_packs=" + surfaceState.snowPairs()
                        + " cold_started=" + surfaceState.coldStartedPairs()
                        + " unused_in_file=" + surfaceState.droppedPairs());
            }
        } finally {
            System.setOut(originalOut);
            if (writer != null) {
                writer.close();
            }
            inputs.close();
        }
    }

    private static int dailySteps(Args args, int timeLen) {
        if (!"daily".equals(args.outputInterval)) return 1;
        if (1440 % args.timeStepMinutes != 0) {
            throw new IllegalArgumentException("Daily output requires timeStepMinutes to divide 1440");
        }
        return 1440 / args.timeStepMinutes;
    }

    private static int[] retainedCells(int cellLen, PftTileGrid pft) {
        if (pft == null) { int[] all=new int[cellLen]; for(int i=0;i<cellLen;i++)all[i]=i; return all; }
        int count=0; for(PftTileGrid.CellTiles cell:pft.cells)if(cell.pft.length>0)count++;
        int[] out=new int[count]; int j=0; for(int i=0;i<cellLen;i++)if(pft.cells[i].pft.length>0)out[j++]=i;
        return out;
    }

    /** Urban surface-water store handed into runOne (mm) and the updated store handed back. */
    private static final ThreadLocal<double[]> URBAN_STORE = ThreadLocal.withInitial(() -> new double[]{0.0, 0.0});

    private static Result runCell(DynamicBlock block, int t, int local,
            StaticCells staticCells, int sourceCell, DateTime date, Args args,
            PftTileGrid pft, double[] urbanHoldoutAlpha, double prognosticSoilMoisture,
            SurfaceTemperatureState surfaceState)
            throws Exception {
        /*
         * The surface temperature is a PER-TILE state: every tile solves its own surface,
         * so a per-cell carry would mix them.  The key is the PFT class NAME and not the
         * tile index, because indices are positions in whichever library the run was given
         * and a reordered library would silently re-attach each stored temperature to the
         * wrong tile.  With no tile grid there is one surface, keyed ALL.
         */
        if (pft == null) {
            final double prevAll = surfaceState == null
                    ? Double.NaN : surfaceState.get(sourceCell, "ALL");
            Result single = runOne(block,t,local,staticCells,sourceCell,date,args,null,
                    prognosticSoilMoisture, prevAll,
                    surfaceState == null ? null : surfaceState.snowMass(sourceCell, "ALL"),
                    surfaceState == null ? null : surfaceState.snowTemperature(sourceCell, "ALL"));
            if (surfaceState != null) {
                surfaceState.put(sourceCell, "ALL", single.soilTemperature);
                surfaceState.putSnow(sourceCell, "ALL",
                        single.snowLayerMass, single.snowLayerTemperature);
            }
            if (urbanHoldoutAlpha != null) single.applyUrbanHoldout(urbanHoldoutAlpha[sourceCell]);
            return single;
        }
        PftTileGrid.CellTiles tiles=pft.cells[sourceCell];
        Result total=new Result();
        for(int i=0;i<tiles.pft.length;i++){
            PftTileGrid.PftClass cls=pft.classes[tiles.pft[i]];
            TileOverride override=new TileOverride(
                    pft.laiScale(sourceCell,i,date.getMonthOfYear()-1),
                    cls.leafMultiplier,cls.minimumStomatalResistance,
                    cls.nightStomatalFactor,pft.leafLength(sourceCell,i,date.getMonthOfYear()-1),cls.snowSensitive,cls.kind,
                    cls.jarvis);
            final double prev = surfaceState == null
                    ? Double.NaN : surfaceState.get(sourceCell, cls.name);
            if (cls.kind == PftTileGrid.URBAN) {
                URBAN_STORE.get()[0] = surfaceState == null ? 0.0 : surfaceState.getStore(sourceCell, cls.name);
            }
            Result one = runOne(block,t,local,staticCells,sourceCell,date,args,override,
                    prognosticSoilMoisture, prev,
                    surfaceState == null ? null : surfaceState.snowMass(sourceCell, cls.name),
                    surfaceState == null ? null : surfaceState.snowTemperature(sourceCell, cls.name));
            if (surfaceState != null) {
                surfaceState.put(sourceCell, cls.name, one.soilTemperature);
                surfaceState.putSnow(sourceCell, cls.name,
                        one.snowLayerMass, one.snowLayerTemperature);
                if (cls.kind == PftTileGrid.URBAN) surfaceState.putStore(sourceCell, cls.name, URBAN_STORE.get()[1]);
            }
            total.add(one,tiles.weight[i]);
        }
        if (urbanHoldoutAlpha != null) total.applyUrbanHoldout(urbanHoldoutAlpha[sourceCell]);
        return total;
    }

    /**
     * Per-cell soil column thickness for the prognostic balance, as {@code cell,depth_m} rows.
     * Absent cells fall back to the dynamic root depth.
     */
    private static double[] loadReservoirDepth(String file, int cellLen) throws Exception {
        if (file == null || file.trim().isEmpty()) return null;
        Path path = Paths.get(file.trim());
        if (!Files.isReadable(path)) {
            throw new IllegalArgumentException("Unreadable reservoir depth file: " + path);
        }
        double[] depth = new double[cellLen];
        Arrays.fill(depth, Double.NaN);
        try (BufferedReader reader = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            String line;
            while ((line = reader.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty() || line.startsWith("#") || line.startsWith("cell")) continue;
                String[] p = line.split(",", -1);
                if (p.length < 2) {
                    throw new IllegalArgumentException("Invalid reservoir depth row: " + line);
                }
                int index = Integer.parseInt(p[0].trim());
                double value = Double.parseDouble(p[1].trim());
                if (index < 0 || index >= depth.length || !Double.isFinite(value)
                        || value <= 0.0 || value > 20.0) {
                    throw new IllegalArgumentException("Invalid reservoir depth row: " + line);
                }
                depth[index] = value;
            }
        }
        return depth;
    }

    private static double[] loadUrbanHoldoutAlpha(String file, int cellLen) throws Exception {
        if (file == null || file.trim().isEmpty()) return null;
        Path path = Paths.get(file);
        if (!Files.isReadable(path)) throw new IllegalArgumentException("Unreadable urban alpha file: " + path);
        double[] alpha = new double[cellLen];
        Arrays.fill(alpha, Double.NaN);
        try (BufferedReader reader = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            String line;
            while ((line = reader.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty() || line.startsWith("#") || line.startsWith("source_index")) continue;
                String[] p = line.split(",", -1);
                if (p.length != 3) throw new IllegalArgumentException("Invalid urban alpha row: " + line);
                int index = Integer.parseInt(p[0].trim());
                Integer.parseInt(p[1].trim()); // retained for external audit; model alignment is source_index.
                double value = Double.parseDouble(p[2].trim());
                if (index < 0 || index >= alpha.length
                        || !Double.isFinite(value) || value < 0.0 || value > 1.0 || Double.isFinite(alpha[index]))
                    throw new IllegalArgumentException("Invalid urban alpha row: " + line);
                alpha[index] = value;
            }
        }
        for (int i = 0; i < alpha.length; i++) if (!Double.isFinite(alpha[i]))
            throw new IllegalArgumentException("Urban alpha file missing source index " + i);
        return alpha;
    }

    /**
     * Root-zone field capacity and wilting point for one cell: the per-cell rasters when they are
     * enabled and valid, otherwise the scalar arguments. Extracted so the stress solve and the
     * prognostic water balance cannot drift apart in which limits they use.
     */
    /*
     * Soil-water diagnostic.  Counting only: nothing below feeds back into any flux, so
     * every written value is unchanged.  Two conditions are worth seeing in every run.
     *   - The per-cell root-zone limits were absent or invalid and the scalar fallback
     *     pair was used instead.  The fallback itself is not a defect; using it on a cell
     *     whose soil-moisture product was built on a different basis is.
     *   - The soil moisture lies below the wilting point actually in use, which sets the
     *     FAO water stress to exactly zero.  Transpiration then vanishes, the leaf energy
     *     balance loses its latent sink, and the solved leaf temperature can exceed any
     *     survivable value.  That was previously invisible: the budget still closes and
     *     nothing in the output identified the affected cells.
     */
    private static final java.util.concurrent.atomic.AtomicLong SOIL_CELL_HOURS =
            new java.util.concurrent.atomic.AtomicLong();
    private static final java.util.concurrent.atomic.AtomicLong SOIL_LIMITS_FALLBACK =
            new java.util.concurrent.atomic.AtomicLong();
    private static final java.util.concurrent.atomic.AtomicLong SOIL_BELOW_WILTING =
            new java.util.concurrent.atomic.AtomicLong();
    public static long soilCellHours() { return SOIL_CELL_HOURS.get(); }
    public static long soilLimitsFallbackCellHours() { return SOIL_LIMITS_FALLBACK.get(); }
    public static long soilBelowWiltingCellHours() { return SOIL_BELOW_WILTING.get(); }

    private static double[] cellSoilWaterLimits(StaticCells staticCells, int cell, Args args) {
        double cellFieldCapacity = args.waterFieldCapacity;
        double cellWiltingPoint = args.waterWiltingPoint;
        if (args.usePerCellSoilWaterLimits
                && staticCells.soilFieldCapacity != null
                && staticCells.soilWiltingPoint != null) {
            double fc = staticCells.soilFieldCapacity[cell];
            double wp = staticCells.soilWiltingPoint[cell];
            if (validSoilWaterLimits(fc, wp)) {
                cellFieldCapacity = fc;
                cellWiltingPoint = wp;
            }
        }
        return new double[] {cellFieldCapacity, cellWiltingPoint};
    }

    private static Result runOne(DynamicBlock block, int t, int c, StaticCells staticCells,
            int cell, DateTime date, Args args, TileOverride tile, double prognosticSoilMoisture)
            throws Exception {
        return runOne(block, t, c, staticCells, cell, date, args, tile, prognosticSoilMoisture,
                Double.NaN);
    }

    private static Result runOne(DynamicBlock block, int t, int c, StaticCells staticCells,
            int cell, DateTime date, Args args, TileOverride tile, double prognosticSoilMoisture,
            double previousSurfaceTemperature)
            throws Exception {
        return runOne(block, t, c, staticCells, cell, date, args, tile, prognosticSoilMoisture,
                previousSurfaceTemperature, null, null);
    }

    private static Result runOne(DynamicBlock block, int t, int c, StaticCells staticCells,
            int cell, DateTime date, Args args, TileOverride tile, double prognosticSoilMoisture,
            double previousSurfaceTemperature,
            double[] previousSnowLayerMass, double[] previousSnowLayerTemperature)
            throws Exception {
        InputTimeSeries input = InputTimeSeries.getInstance();
        ProblemQuantities quantities = ProblemQuantities.getInstance();
        Parameters parameters = Parameters.getInstance();
        Leaf leaf = Leaf.getInstance();
        // Optional PFT leaf geometry.  A missing/invalid JSON value deliberately
        // restores the historical global 0.25 m value for byte-compatible legacy runs.
        leaf.leafLength = (tile != null && Double.isFinite(tile.leafCharacteristicLength)
                && tile.leafCharacteristicLength > 0.0)
                ? tile.leafCharacteristicLength : 0.25;
        PressureMethods pressure = new PressureMethods();

        input.ID = staticCells.cellIds[cell];
        input.time = args.timeStepMinutes * 60;
        input.elevation = staticCells.elevation[cell];
        input.latitude = Math.toRadians(staticCells.latitude[cell]);
        input.longitude = staticCells.longitude[cell];
        input.airTemperature = defaultIfMissing(
                args.inputValue("air_temperature", block, t, c), parameters.defaultAirTemperature);
        input.windVelocity = defaultIfMissing(
                args.inputValue("wind_velocity", block, t, c), parameters.defaultWindVelocity);
        if (input.windVelocity == 0) {
            input.windVelocity = parameters.defaultWindVelocity;
        }
        /*
         * REFERENCE-HEIGHT CONVERSION OF THE FORCING WIND.
         *
         * WindProfile.computeWindProfile's first argument is named windSpeed2m and its
         * body is FAO-56 eq.47 run in the up-scaling direction,
         *   u_h = u_2 log(67.8 h - 5.42) / 4.87,
         * so the value handed to it must be a 2 m wind speed.  No conversion is applied
         * anywhere else in the source: a grep for 4.87 and 67.8 returns only that
         * function body and the comment below.  The forcing, however, supplies a 10 m
         * wind - the domain ERA5-Land override records wind_reference_height_m = 10.0
         * with an identity transform, and the station forcing's aet_wind_status records
         * ERA5 u10/v10 converted to speed and interpolated.  Treating a 10 m wind as a
         * 2 m wind overestimates the reference wind by 1/0.7480 = 1.337, and because the
         * profile relation is a pure multiplier in its first argument that factor
         * propagates unchanged to every height it is later evaluated at, the canopy wind
         * and the 0.2 m soil wind alike.
         *
         * Setting this option applies the inverse of eq.47 once, at read time, using the
         * height the forcing itself declares.  Left unset (NaN) the forcing value is
         * passed through, which is the historical behaviour, so a run without this flag
         * reproduces the previous result value for value.
         *
         * NOTE for anyone substituting tower wind: the tower override files in
         * forcing_towerMET_overrides/wind ALREADY carry this conversion (their source
         * attribute records factor 0.9548 at IT-Tor for a 2.5 m sensor and 0.6689 at
         * IT-TrF for a 21.5 m sensor), so this option must NOT be combined with them or
         * the conversion is applied twice.
         */
        /*
         * The NATIVE wind and its height are kept before the conversion above touches
         * windVelocity, because the roughness-based resistance must use the forcing wind
         * at its own measurement height.  Converting a 10 m wind to 2 m with the FAO
         * grass profile and then applying a snow resistance to it puts a grass wind
         * profile above a snow surface: the self-consistent 10-to-2 m factor is
         * ln(2/z0m)/ln(10/z0m) = 0.8069 for snow and 0.7670 for bare soil, not the
         * 0.7480 of FAO-56 eq. 47.  Option OFF keeps the legacy chain exactly.
         */
        input.windVelocityNative = input.windVelocity;
        input.windMeasurementHeight = args.windReferenceHeightM;
        if (Double.isFinite(args.windReferenceHeightM)
                && args.windReferenceHeightM > 5.42 / 67.8) {
            input.windVelocity *= 4.87 / Math.log(67.8 * args.windReferenceHeightM - 5.42);
        }
        input.relativeHumidity = defaultIfMissing(
                args.inputValue("relative_humidity", block, t, c), parameters.defaultRelativeHumidity);
        input.leafAreaIndex = defaultIfMissing(
                args.inputValue("leaf_area_index", block, t, c), parameters.defaultLeafAreaIndex);
        if (tile != null) input.leafAreaIndex *= tile.laiScale;
        // LAI sensitivity scaling (vegetated-only by construction: LAI == 0 on
        // water/bare-soil tiles stays 0). Clamped non-negative per the rule
        // LAI_scaled = max(0, LAI_original * laiMultiplier).
        if (args.laiMultiplier != 1.0) {
            input.leafAreaIndex = Math.max(0.0, input.leafAreaIndex * args.laiMultiplier);
        }

        input.shortWaveRadiationDirect = defaultIfMissing(
                args.inputValue("shortwave_direct_radiation", block, t, c), parameters.defaultShortWaveRadiationDirect);
        input.shortWaveRadiationDiffuse = args.inputValue("shortwave_diffuse_radiation", block, t, c);
        if (isMissing(input.shortWaveRadiationDiffuse)) {
            input.shortWaveRadiationDiffuse = 0.159 * input.shortWaveRadiationDirect;
        }
        input.longWaveRadiation = args.inputValue("longwave_radiation", block, t, c);
        if (isMissing(input.longWaveRadiation)) {
            input.longWaveRadiation = leaf.longWaveEmittance * parameters.stefanBoltzmannConstant
                    * Math.pow(input.airTemperature, 4);
        }
        input.netRadiation = defaultIfMissing(
                args.inputValue("net_radiation", block, t, c), args.defaultNetRadiation);
        input.atmosphericPressure = args.inputValue("atmospheric_pressure", block, t, c);
        if (isMissing(input.atmosphericPressure)) {
            input.atmosphericPressure = pressure.computePressure(
                    parameters.defaultAtmosphericPressure,
                    parameters.massAirMolecule,
                    parameters.gravityConstant,
                    input.elevation,
                    parameters.boltzmannConstant,
                    input.airTemperature);
        }
        input.soilMoisture = defaultIfMissing(
                args.inputValue("soil_moisture", block, t, c), parameters.defaultSoilMoisture);
        /*
         * The FAO-56 stress reads soil moisture from this shared input singleton, so replacing the
         * field here routes the whole stress chain — transpiration stress and the soil-evaporation
         * stress alike — through the prognostic root-zone value without touching the solver. A
         * non-finite value means the prognostic balance is off and the prescribed field stands.
         */
        if (Double.isFinite(prognosticSoilMoisture)) {
            input.soilMoisture = prognosticSoilMoisture;
        }
        /*
         * Optional root-zone soil moisture (2026-11-17, coupling with WHETGEO-1D). When the input is
         * present, soil_moisture is the surface layer (0-5 cm) that drives soil evaporation and this
         * value drives the transpiration stress. When it is absent the value is NaN and the model
         * behaves exactly as before.
         */
        double rootZoneValue = Double.isFinite(couplerRootZone) ? couplerRootZone
                : args.inputValue("root_zone_soil_moisture", block, t, c);
        input.rootZoneSoilMoisture = (Double.isFinite(rootZoneValue) && rootZoneValue != FILL && rootZoneValue >= 0.0)
                ? rootZoneValue : Double.NaN;
        input.soilFlux = defaultIfMissing(
                args.inputValue("soil_heat_flux", block, t, c), parameters.defaultSoilFlux);
        input.soilReferenceTemperature = args.conductiveGroundHeatFlux
                ? defaultIfMissing(args.inputValue("soil_reference_temperature", block, t, c), Double.NaN)
                : Double.NaN;
        input.soilThermalConductivityDynamic = args.conductiveGroundHeatFlux
                ? defaultIfMissing(args.inputValue("soil_thermal_conductivity_dynamic", block, t, c), Double.NaN)
                : Double.NaN;
        input.soilVolumetricHeatCapacityDynamic = args.prognosticSurfaceTemperature
                ? defaultIfMissing(args.inputValue("soil_volumetric_heat_capacity_dynamic", block, t, c), Double.NaN)
                : Double.NaN;
        /*
         * The snowpack thermal resistance is BOTH the physical parameter and the
         * diagnostic activation mask: finite and positive means snow-covered this hour.
         * It is prepared outside the model - nothing here turns a snow water equivalent
         * into a depth or a conductivity.
         */
        input.snowThermalResistance = args.snowSurfaceBranch
                ? defaultIfMissing(args.inputValue("snow_thermal_resistance", block, t, c), Double.NaN)
                : Double.NaN;
        input.rootDepth = defaultIfMissing(
                args.inputValue("root_depth", block, t, c), parameters.defaultRootDepth);
        input.canopyHeight = defaultIfMissing(
                args.inputValue("canopy_height", block, t, c), parameters.defaultCanopyHeigth);
        double snowWaterEquivalent = args.inputValue("snow_water_equivalent", block, t, c);
        // The layered pack of Experiment 3B is solved in mass coordinate, so it needs the
        // pack MASS.  Carried only when that option is on, so no other arm sees a change.
        input.snowWaterEquivalent = (args.snowHeatStorage || args.roughnessAerodynamicResistance)
                ? snowWaterEquivalent : Double.NaN;

        quantities.date = date;
        quantities.rootDepth = input.rootDepth;
        /*
         * WindProfile uses the FAO-56 logarithmic conversion
         *   u_h = u_2 log(67.8 h - 5.42) / 4.87
         * whose real-valued domain starts at h > 5.42/67.8 = 0.07994 m.
         * The crop-height forcing contains 0.05 m during dormant/early-season
         * months. Passing 0.05 m produced NaN boundary-layer conductance and
         * aborted explicit-PFT runs (Jan-Jul and Dec 2013). Keep the observed
         * height for all supported values and use 0.10 m only below the
         * equation's valid range.
         */
        quantities.canopyHeight = Math.max(input.canopyHeight, 0.10);
        quantities.leafTemperatureSun = input.airTemperature;
        quantities.leafTemperatureShade = input.airTemperature;
        parameters.lowSunSineThreshold = args.lowSunSineThreshold;
        parameters.solarClockUtcOffsetHours = args.solarClockUtcOffsetHours;
        parameters.maxBeamNormalIrradiance = args.maxBeamNormalIrradiance;
        parameters.freeConvectionSensibleHeat = args.freeConvectionSensibleHeat;
        parameters.canopyAerodynamicResistance = args.canopyAerodynamicResistance;
        if (args.canopyAerodynamicResistance && !args.useNonlinearLeafEnergyBalance)
            throw new IllegalArgumentException("--canopy-aerodynamic-resistance requires --use-nonlinear-leaf-energy-balance");
        parameters.freeConvectionSoilSensibleHeat = args.freeConvectionSoilSensibleHeat;
        parameters.openWaterSkinAtAirTemperature = args.openWaterSkinAtAirTemperature;
        parameters.snowSurfaceEnergyDiagnostic = args.snowSurfaceEnergyDiagnostic;
        parameters.snowSurfaceBranch = args.snowSurfaceBranch;
        parameters.snowSurfaceBranchStrict = args.snowSurfaceBranchStrict;
        parameters.snowEmissivity = args.snowEmissivity;
        parameters.snowMeltSurfaceLiquid = args.snowMeltSurfaceLiquid;
        parameters.snowHeatStorage = args.snowHeatStorage;
        parameters.snowSpecificHeat = args.snowSpecificHeat;
        parameters.roughnessAerodynamicResistance = args.roughnessAerodynamicResistance;
        parameters.groundRoughnessMomentumSoil = args.groundRoughnessMomentumSoil;
        parameters.groundRoughnessMomentumSnow = args.groundRoughnessMomentumSnow;
        parameters.vonKarmanConstant = args.vonKarmanConstant;
        parameters.stabilityCorrection = args.stabilityCorrection;
        parameters.stabilityRichardsonCap = args.stabilityRichardsonCap;
        parameters.stabilityStableSideOnly = args.stabilityStableSideOnly;
        parameters.freeConvectionOneSided = args.freeConvectionOneSided;
        parameters.soilResistanceAtReferenceWind = args.soilResistanceAtReferenceWind;
        parameters.conductiveGroundHeatFlux = args.conductiveGroundHeatFlux;
        parameters.conductiveGroundHeatFluxStrict = args.conductiveGroundHeatFluxStrict;
        parameters.prognosticSurfaceTemperature = args.prognosticSurfaceTemperature;
        parameters.surfaceThermalLayerThickness = args.surfaceThermalLayerThickness;
        parameters.consistentCanopySoilLongwave = args.consistentCanopySoilLongwave;
        parameters.cuticularStressFloor = args.cuticularStressFloor;
        parameters.stomatalTemperatureAtLeafTemperature = args.stomatalTemperatureAtLeafTemperature;
        /*
         * Observed broadband blue-sky albedo (MCD43A3) for this cell and time step.
         * Left as NaN when the flag is off or the value is missing, in which case
         * ComputeQuantitiesProspero skips the shortwave reflection correction and
         * the historical all-absorbing behaviour is reproduced exactly.
         */
        parameters.useObservedAlbedo = args.useObservedAlbedo;
        if (args.useObservedAlbedo) {
            double albedo = args.inputValue("surface_albedo", block, t, c);
            quantities.surfaceAlbedo = isMissing(albedo) ? Double.NaN : albedo;
        } else {
            quantities.surfaceAlbedo = Double.NaN;
        }
        parameters.useNonlinearLeafEnergyBalance = args.useNonlinearLeafEnergyBalance;
        parameters.useCanopyLongwaveAttenuation = args.useCanopyLongwaveAttenuation;
        parameters.longwaveExtinctionCoefficient = args.longwaveExtinctionCoefficient;
        parameters.stressOnStomatalConductance = args.stressOnStomatalConductance;

        double[] rootZoneLimits = cellSoilWaterLimits(staticCells, cell, args);
        // Diagnostic only - see the counters above.
        SOIL_CELL_HOURS.incrementAndGet();
        boolean perCellRootZoneLimitsValid = args.usePerCellSoilWaterLimits
                && staticCells.soilFieldCapacity != null
                && staticCells.soilWiltingPoint != null
                && validSoilWaterLimits(staticCells.soilFieldCapacity[cell],
                                        staticCells.soilWiltingPoint[cell]);
        if (!perCellRootZoneLimitsValid) SOIL_LIMITS_FALLBACK.incrementAndGet();
        if (Double.isFinite(input.soilMoisture) && input.soilMoisture < rootZoneLimits[1]) {
            SOIL_BELOW_WILTING.incrementAndGet();
        }
        double cellFieldCapacity = rootZoneLimits[0];
        double cellWiltingPoint = rootZoneLimits[1];

        /*
         * Radiation and VPD stress are functions of ProblemQuantities
         * (absorbed sun/shade radiation and vapour-pressure deficit).  Those
         * quantities belong to THIS cell/timestep, not the preceding one held
         * in the singleton.  Prepare them before calculating stress.  The
         * Prospero solver prepares the same deterministic quantities again
         * before solving the leaf energy balance; the duplicate preparation is
         * deliberate and avoids changing the solver's public API.
         */
        new ComputeQuantitiesProspero().computeQuantitiesProspero(
                input.windVelocity, quantities.canopyHeight, input.airTemperature,
                input.relativeHumidity, input.atmosphericPressure, quantities.date,
                input.latitude, input.longitude, input.time, input.leafAreaIndex,
                args.typeOfCanopy, input.shortWaveRadiationDirect,
                input.shortWaveRadiationDiffuse, input.netRadiation);

        ProsperoPMStressFactorSolverMain stress = args.newStressSolver(
                input.rootDepth, cellFieldCapacity, cellWiltingPoint);
        /*
         * Per-PFT Jarvis stress parameters. The stress response of a larch, a beech and
         * a pasture differ in the field, but the solver was given one global set of six
         * scalars for every tile. Where the parameter library supplies a value for this
         * tile's PFT it replaces the scalar; where it does not, the scalar stands, so a
         * library without the columns reproduces the previous behaviour exactly.
         */
        if (tile != null && tile.jarvis != null) {
            if (Double.isFinite(tile.jarvis[0])) stress.alpha = tile.jarvis[0];
            if (Double.isFinite(tile.jarvis[1])) stress.theta = tile.jarvis[1];
            if (Double.isFinite(tile.jarvis[2])) stress.VPD0  = tile.jarvis[2];
            if (Double.isFinite(tile.jarvis[3])) stress.T0    = tile.jarvis[3];
            if (Double.isFinite(tile.jarvis[4])) stress.Tl    = tile.jarvis[4];
            if (Double.isFinite(tile.jarvis[5])) stress.Th    = tile.jarvis[5];
        }
        double surfaceSoilMoisture = input.soilMoisture;
        if (Double.isFinite(input.rootZoneSoilMoisture)) {
            input.soilMoisture = input.rootZoneSoilMoisture;   // transpiration stress reads the root zone
        }
        stress.solve();
        input.soilMoisture = surfaceSoilMoisture;               // soil evaporation reads the surface layer
        if (args.useWaterStress && args.usePerCellSoilWaterLimits
                && staticCells.soilFieldCapacityTopsoil != null
                && staticCells.soilWiltingPointTopsoil != null) {
            double fcTopsoil = staticCells.soilFieldCapacityTopsoil[cell];
            double wpTopsoil = staticCells.soilWiltingPointTopsoil[cell];
            if (validSoilWaterLimits(fcTopsoil, wpTopsoil)) {
                stress.evaporationStress = new FaoWaterStress().computeFAOWaterStress(
                        input.soilMoisture, fcTopsoil, wpTopsoil,
                        args.evaporationDepth, args.depletionFraction);
            }
        }

        ProsperoSolverMain prospero = new ProsperoSolverMain();
        prospero.typeOfCanopy = args.typeOfCanopy;
        prospero.stressSun = stress.stressSun;
        // Mirror the Jarvis temperature limits the stress solver just used, so the
        // solver-side re-evaluation at leaf temperature cannot diverge from it.
        parameters.jarvisTl = stress.Tl;
        parameters.jarvisT0 = stress.T0;
        parameters.jarvisTh = stress.Th;
        prospero.stressShade = stress.stressShade;
        double cellLeafMult = args.leafResistanceMultiplier;
        if (tile != null) {
            cellLeafMult = tile.leafResistanceMultiplier;
        } else if (args.usePerCellLeafResistance && staticCells.leafResistanceMultiplier != null) {
            double v = staticCells.leafResistanceMultiplier[cell];
            if (Double.isFinite(v) && v > 0.0) {
                cellLeafMult = v;
            }
        }
        prospero.leafResistanceMultiplier = cellLeafMult;
        // Per-cell resistance mode: a finite, positive minimum_stomatal_resistance
        // activates the explicit PFT pathway for THIS cell only; otherwise the cell
        // falls back to the legacy multiplier (byte-identical to prior behaviour).
        double cellRsMin = Double.NaN;
        if (tile != null) {
            cellRsMin = tile.minimumStomatalResistance;
        } else if (staticCells.minimumStomatalResistance != null) {
            cellRsMin = staticCells.minimumStomatalResistance[cell];
        }
        if (Double.isFinite(cellRsMin) && cellRsMin > 0.0) {
            prospero.leafResistanceMode = "explicit_pft";
            prospero.minimumStomatalResistanceSM = cellRsMin;
        } else {
            prospero.leafResistanceMode = "legacy_multiplier";
        }
        // Nighttime stomatal-conductance gate: night is defined by incoming
        // short-wave radiation (direct + diffuse) at or below the threshold.
        // Set on the Parameters singleton that LatentHeatMethods reads; it acts
        // on stomatal conductance only, for tiles that reach the transpiration
        // solver (vegetated). Bare-soil / open-water tiles never enter this
        // pathway, so their E and T=0 are untouched. A factor of 1.0 (or a
        // non-finite / out-of-(0,1) value) leaves conductance unchanged.
        double swDownForNight = input.shortWaveRadiationDirect + input.shortWaveRadiationDiffuse;
        parameters.isNight = Double.isFinite(swDownForNight)
                && swDownForNight <= args.nightShortwaveThreshold;
        // A valid PFT CSV value overrides the historical global factor only
        // for vegetated tiles. Missing values retain the global fallback.
        double cellNightFactor = args.nightStomatalFactor;
        if (tile != null && tile.kind == PftTileGrid.VEG
                && Double.isFinite(tile.nightStomatalFactor)
                && tile.nightStomatalFactor > 0.0 && tile.nightStomatalFactor < 1.0) {
            cellNightFactor = tile.nightStomatalFactor;
        }
        parameters.nightStomatalFactor = cellNightFactor;
        // Lever A: override the Beer-Lambert diffuse extinction coefficient on
        // the shared Parameters singleton so RadiationMethod attenuates more
        // short-wave before it reaches the under-canopy soil. NaN leaves the
        // built-in 0.719 untouched; the override is vegetated-only by
        // construction (exp(-k_d*LAI), LAI=0 on bare soil/water).
        if (Double.isFinite(args.diffuseExtinctionCoefficient)) {
            parameters.diffuseExtinctionCoefficient = args.diffuseExtinctionCoefficient;
        }
        // SWE is an observed hydrological state.  A snow-sensitive vegetation
        // tile is dormant under persistent snow; bare soil and water retain
        // their own energy balance and are therefore not gated here.
        //
        // The gate condition is evaluated BEFORE the canopy solve so that the
        // pre-solve variant can remove the latent pathway inside the leaf energy
        // balance instead of after it.
        //
        // snowGateMaxAirTemperatureC adds an optional second condition: the gate
        // fires only when the air is at or below that temperature.  Rationale
        // (system_energy_residual_attribution.md, sections 8-9): over 2004-2020 at
        // IT-Tor and IT-TrF the SWE-only condition fires in hours whose mean air
        // temperature is +6.8 C and whose maximum is +23.1 C, where the towers
        // measure 135-140 W m-2 of latent heat, so the canopy is demonstrably not
        // snow-covered.  Below 0 C the pre-gate canopy solution is already
        // 0.05-0.07 W m-2, i.e. 0.2 mm yr-1, so the condition removes essentially
        // nothing where the gate is physically justified.  NaN = unconditional,
        // which is the historical behaviour.
        boolean snowGateActive = args.useSnowGate && tile != null && tile.snowSensitive
                && Double.isFinite(snowWaterEquivalent)
                && snowWaterEquivalent >= args.snowGateThresholdMm
                && (!Double.isFinite(args.snowGateMaxAirTemperatureC)
                        || input.airTemperature - 273.15 <= args.snowGateMaxAirTemperatureC);

        /*
         * Surface snow state for the soil branch.  Deliberately NOT gated by
         * tile.snowSensitive, which is a property of the CANOPY - whether the
         * vegetation can be buried.  Snow lies on the ground under a tall canopy too,
         * so the surface cap is decided by the forcing snow water equivalent alone.
         * That is also what makes the grassland/forest comparison a real test: at a
         * 20 m forest tile the ground is snow-covered while the canopy is not.
         */
        parameters.snowSurfaceActive = args.snowSurfaceEnergyDiagnostic
                && Double.isFinite(snowWaterEquivalent)
                && snowWaterEquivalent >= args.snowSurfaceThresholdMm;

        // Pre-solve gate.  stressSun/stressShade multiply the latent term both in
        // the leaf-temperature solution (SurfaceTemperatureMethods, and the
        // bisection in NonlinearLeafEnergyBalanceSolver) and in the latent flux
        // itself, so zeroing them suppresses transpiration BEFORE the balance is
        // closed: the absorbed radiation is then taken up by sensible heat and
        // longwave emission.  Zeroing the fluxes after the solve instead (the
        // historical path below) leaves that energy in neither term, which is the
        // canopy branch of system_energy_balance_residual.
        parameters.snowGateSuppressesLatent = snowGateActive && args.snowGatePreSolve;
        if (snowGateActive && args.snowGatePreSolve) {
            prospero.stressSun = 0.0;
            prospero.stressShade = 0.0;
        }

        prospero.process();

        if (snowGateActive && !args.snowGatePreSolve) {
            prospero.transpiration = 0.0;
            quantities.fluxTranspiration = 0.0;
            quantities.latentHeatFluxSun = 0.0;
            quantities.latentHeatFluxShade = 0.0;
        }

        PMEvaporationFromSoilCanopySolverMain soil = new PMEvaporationFromSoilCanopySolverMain();
        soil.evaporationStressWater = stress.evaporationStress;
        soil.soilEvaporationResistanceMultiplier = args.soilEvaporationResistanceMultiplier;
        if (Double.isFinite(args.underCanopySoilWindFactor)) {
            soil.underCanopySoilWindFactor = args.underCanopySoilWindFactor;
        }
        soil.useSellersSoilResistance = args.useSellersSoilResistance;
        soil.supplyLimitedSoilEvaporation = args.supplyLimitedSoilEvaporation;
        soil.supplyBetaReplacesSellers = args.supplyBetaReplacesSellers;
        soil.allowStackedSupplyLimitation = args.allowStackedSupplyLimitation;
        soil.surfaceEvaporativeLayerThickness = args.surfaceEvaporativeLayerThickness;
        if (staticCells.soilFieldCapacityTopsoil != null) {
            // Already per cell from the Wosten pipeline, a single constant per cell: the
            // CLM efficiency needs no new forcing field, exactly as the mass coordinate of
            // Commit 5 needed none.
            final double fc = staticCells.soilFieldCapacityTopsoil[cell];
            if (Double.isFinite(fc) && fc > 0.0) {
                soil.soilFieldCapacityTopsoil = fc;
            }
        }
		soil.sellersResistanceCoupling = args.sellersResistanceCoupling;
        soil.frostGateSoilEvaporation = args.frostGateSoilEvaporation;
        soil.frostGatePreSolve = args.frostGatePreSolve;
        soil.useSoilEnergyBalance = args.useSoilEnergyBalance;
        soil.allowSoilCondensation = args.allowSoilCondensation;
        soil.openWaterTile = (tile != null && tile.kind == PftTileGrid.WATER);
        soil.bareTile = (tile != null && tile.kind == PftTileGrid.BARE);
        final boolean urbanTile = tile != null && tile.kind == PftTileGrid.URBAN;
        double urbanAvailable = 0.0, urbanRain = 0.0;
        if (urbanTile) {
            // Liquid rain this step lands on the store; below 0 C it is left to the snow forcing.
            final double p = args.inputValue("precipitation", block, t, c);
            final double ta = args.inputValue("air_temperature", block, t, c);
            urbanRain = (Double.isFinite(p) && p > 0.0 && p < 1.0e3 && !(Double.isFinite(ta) && ta <= 273.15)) ? p : 0.0;
            urbanAvailable = URBAN_STORE.get()[0] + urbanRain;
            soil.urbanTile = true;
            soil.urbanStoreMm = urbanAvailable;
            soil.urbanRoughnessMomentum = args.urbanRoughnessM;
            soil.urbanThermalConductivity = args.urbanThermalConductivity;
        }
        if ((tile == null || tile.kind != PftTileGrid.WATER)
                && staticCells.soilThetaSaturation != null) {
            double ts = staticCells.soilThetaSaturation[cell];
            if (Double.isFinite(ts) && ts > 0.0) {
                soil.soilThetaSaturation = ts;
            }
        }
        if (args.conductiveGroundHeatFlux) {
            if (staticCells.soilReferenceDepth != null) soil.soilReferenceDepth = staticCells.soilReferenceDepth[cell];
            if (staticCells.soilThermalConductivity != null) soil.soilThermalConductivity = staticCells.soilThermalConductivity[cell];
        }
        if (args.prognosticSurfaceTemperature) {
            if (staticCells.soilVolumetricHeatCapacity != null) {
                soil.soilVolumetricHeatCapacity = staticCells.soilVolumetricHeatCapacity[cell];
            }
            soil.previousSurfaceTemperature = previousSurfaceTemperature;
        }
        // The carried snowpack belongs to --snow-heat-storage, NOT to the prognostic
        // surface layer.  Handing it over inside the block above made the profile
        // invisible to the solver in every 3B run, which cold-started the pack every
        // hour: the whole 251 kg m-2 pack then followed the air temperature with a
        // diurnal amplitude of 2.6 K, and the ground-flux amplitude came out three times
        // LARGER than Experiment 3A instead of four orders smaller.
        if (args.snowHeatStorage) {
            soil.previousSnowLayerMass = previousSnowLayerMass;
            soil.previousSnowLayerTemperature = previousSnowLayerTemperature;
        }
        soil.process();
        if (urbanTile) {
            // Store update: rain in, evaporation out (dew in), the excess over the capacity runs off.
            final double e = Double.isFinite(soil.evaporation) ? soil.evaporation : 0.0;
            URBAN_STORE.get()[1] = Math.min(args.urbanStoreCapacityMm, Math.max(0.0, urbanAvailable - e));
        }

        TotalEvapoTranspirationSolverMain total = new TotalEvapoTranspirationSolverMain();
        total.transpiration = prospero.transpiration;
        total.evaporation = soil.evaporation;
        total.process();

        double waterStressCoefficient = 1.0;
        if (args.cropCoefficient > 0.0
                && (args.useWaterStress || args.cropCoefficientIndependentOfWaterStress)) {
            waterStressCoefficient = clamp01(quantities.stressWater / args.cropCoefficient);
        }

        Result result = new Result();
        result.evapoTranspiration=total.evapoTranspiration;
        result.transpiration=prospero.transpiration;
        result.evaporation=soil.evaporation;
        result.soilEvaporationRaw=quantities.evaporationRaw;
        result.soilCondensationPotential=quantities.condensationPotential;
        result.soilNetRadiation=quantities.soilNetRadiation;
        result.soilSensibleHeat=quantities.soilSensibleHeat;
        result.soilTemperature=quantities.soilTemperature;
        result.soilEnergyResidual=quantities.soilEnergyResidual;
        result.soilSurfaceMinusReference=quantities.soilSurfaceMinusReference;
        result.soilGroundConductance=quantities.soilGroundConductance;
        result.soilSurfaceHeatStorage=quantities.soilSurfaceHeatStorage;
        result.soilSurfaceTemperaturePrevious=quantities.soilSurfaceTemperaturePrevious;
        result.snowSurfaceTemperature=quantities.snowSurfaceTemperature;
        result.snowPackHeatFlux=quantities.snowPackHeatFlux;
        result.snowThermalResistanceUsed=quantities.snowThermalResistanceUsed;
        result.snowLatentHeatFlux=quantities.snowLatentHeatFlux;
        result.snowStorageFlux=quantities.snowStorageFlux;
        result.snowBaseHeatFlux=quantities.snowBaseHeatFlux;
        result.snowLayerCount=quantities.snowLayerCount;
        result.snowSubSteps=quantities.snowSubSteps;
        result.surfaceAerodynamicResistance=quantities.surfaceAerodynamicResistance;
        result.surfaceRoughnessMomentum=quantities.surfaceRoughnessMomentum;
        result.surfaceRoughnessHeat=quantities.surfaceRoughnessHeat;
        result.surfaceFrictionVelocity=quantities.surfaceFrictionVelocity;
        result.aerodynamicRegime=quantities.aerodynamicRegime;
        result.soilSurfaceResistance=quantities.soilSurfaceResistance;
        result.soilSupplyResistance=quantities.soilSupplyResistance;
        result.soilSupplyBeta=quantities.soilSupplyBeta;
        result.soilSupplyStorage=quantities.soilSupplyStorage;
        result.soilSupplyMassLimited=quantities.soilSupplyMassLimited;
        result.surfaceAerodynamicResistanceNeutral=quantities.surfaceAerodynamicResistanceNeutral;
        result.surfaceBulkRichardson=quantities.surfaceBulkRichardson;
        result.surfaceStabilityFactor=quantities.surfaceStabilityFactor;
        result.snowSublimationMm=quantities.snowSublimationMm;
        result.snowEnthalpy=quantities.snowEnthalpy;
        result.snowLayerMass=quantities.snowLayerMass;
        result.snowLayerTemperature=quantities.snowLayerTemperature;
        // Water equivalent of the melting-point surplus: Qm [W m-2] * dt [s] divided by
        // the latent heat of fusion times the density of water, expressed in mm.  Pure
        // diagnostic - nothing reads it back, and no snow store is decremented.
        result.soilMeltEnergy=quantities.soilMeltEnergy;
        result.soilMeltWater=quantities.soilMeltEnergy*input.time/(3.34e5*1000.0)*1000.0;
        result.soilStorageFlux=Double.isFinite(quantities.soilStorageFlux)
                ? quantities.soilStorageFlux : input.soilFlux;
        result.fluxEvapoTranspiration=total.fluxEvapoTranspiration;
        result.fluxTranspiration=quantities.fluxTranspiration;
        result.fluxEvaporation=quantities.fluxEvaporation;
        result.latentHeatSun=quantities.latentHeatFluxSun;
        result.latentHeatShade=quantities.latentHeatFluxShade;
        result.sensibleHeatSun=quantities.sensibleHeatFluxSun;
        result.sensibleHeatShade=quantities.sensibleHeatFluxShade;
        result.leafTemperatureSun=quantities.leafTemperatureSun;
        result.leafTemperatureShade=quantities.leafTemperatureShade;
        result.radiationSun=quantities.shortwaveCanopySun;
        result.radiationShade=quantities.shortwaveCanopyShade;
        result.radiationSoil=quantities.incidentSolarRadiationSoil;
        result.canopySun=quantities.areaCanopySun;
        result.vapourPressureDeficit=quantities.vapourPressureDeficit;
        result.radiationStressSun=quantities.stressRadiationSun;
        result.radiationStressShade=quantities.stressRadiationShade;
        result.vpdStress=quantities.stressVPD;
        result.stressSun=stress.stressSun;
        result.stressShade=stress.stressShade;
        result.waterStress=waterStressCoefficient;
        result.temperatureStress=clamp01(quantities.stressTemperature);
        result.evaporationWaterStress=clamp01(stress.evaporationStress);
        result.energyResidualSun=quantities.energyBalanceResidualSun;
        result.energyResidualShade=quantities.energyBalanceResidualShade;
        // Read-only diagnostics: these expose the solved, tile-level physics
        // after PFT weighting, without changing the transpiration arithmetic.
        result.convectiveTransferCoefficient=quantities.convectiveTransferCoefficient;
        result.sensibleHeatTransferCoefficient=quantities.sensibleHeatTransferCoefficient;
        result.latentHeatTransferCoefficient=quantities.latentHeatTransferCoefficient;
        result.netLongwaveSun=quantities.netLongWaveRadiationSun;
        result.netLongwaveShade=quantities.netLongWaveRadiationShade;
        // System-energy diagnostics, calculated only from the already solved
        // component fluxes.  These assignments do not alter the water or
        // energy solvers; they make the exact accounting available to users.
        result.netShortwave = result.radiationSun + result.radiationShade + result.radiationSoil;
        result.outgoingShortwave = input.shortWaveRadiationDirect + input.shortWaveRadiationDiffuse - result.netShortwave;
        result.netLongwave = result.soilNetRadiation - result.radiationSoil
                - result.netLongwaveSun - result.netLongwaveShade;
        result.outgoingLongwave = input.longWaveRadiation - result.netLongwave;
        result.netRadiation = result.netShortwave + result.netLongwave;
        // soilMeltEnergy is a SINK of the surface budget, not a residual: when the
        // snow-surface diagnostic holds the surface at 0 C it is exactly the energy the
        // warmer free solution would have disposed of through sensible heat and longwave
        // emission.  Subtracting it here is what keeps this identity closed; omitting it
        // would reopen the gap the diagnostic exists to close.  It is identically zero
        // when the diagnostic is off, so this term cannot change a historical run.
        // The surface-layer storage is a SINK of the system budget for the same reason
        // soilMeltEnergy is: with a capacitive surface the closed identity is
        // Rn - G - H - LE - S_H = 0, and leaving S_H out would open a gap exactly the
        // size of the new term.  It is missing, and therefore treated as zero here,
        // whenever the prognostic surface temperature is off, so this cannot change a
        // historical run.
        final double surfaceStorage = Double.isFinite(result.soilSurfaceHeatStorage)
                ? result.soilSurfaceHeatStorage : 0.0;
        // The snowpack storage is a SINK of the system budget for exactly the reason the
        // surface-layer storage is: with a capacitive pack the closed identity reads
        // Rn - G - H - LE - S_surface - S_snow = 0, and the flux the surface balance
        // subtracted was the pack's TOP flux, which already contains G and S_surface.
        // Missing, and therefore zero, whenever the layered pack is off, so this term
        // cannot change a historical run.
        final double snowStorage = Double.isFinite(result.snowStorageFlux)
                ? result.snowStorageFlux : 0.0;
        result.systemEnergyResidual = result.netRadiation - result.soilStorageFlux
                - result.sensibleHeatSun - result.sensibleHeatShade - result.soilSensibleHeat
                - result.latentHeatSun - result.latentHeatShade - result.fluxEvaporation
                - result.soilMeltEnergy - surfaceStorage - snowStorage;
        result.leafVpdSun=saturationVaporPressure(quantities.leafTemperatureSun, parameters)-quantities.vaporPressure;
        result.leafVpdShade=saturationVaporPressure(quantities.leafTemperatureShade, parameters)-quantities.vaporPressure;
        result.windInCanopy=quantities.windInCanopy;
        if (parameters.isNight) {
            result.transpirationNight=prospero.transpiration;
            result.evaporationNight=soil.evaporation;
            result.evapoTranspirationNight=total.evapoTranspiration;
        }
        if(tile==null||tile.kind==PftTileGrid.VEG)result.evaporationUnderCanopy=soil.evaporation;
        else if(tile.kind==PftTileGrid.BARE)result.evaporationBareSoil=soil.evaporation;
        else if(tile.kind==PftTileGrid.WATER)result.evaporationOpenWater=soil.evaporation;
        return result;
    }

    private static double saturationVaporPressure(double temperature, Parameters parameters) {
        return 611.0 * Math.exp((parameters.waterMolarMass * parameters.latentHeatEvaporation
                / parameters.molarGasConstant) * (1.0 / 273.15 - 1.0 / temperature));
    }

    private static boolean validSoilWaterLimits(double fieldCapacity, double wiltingPoint) {
        return Double.isFinite(fieldCapacity) && Double.isFinite(wiltingPoint)
                && wiltingPoint >= 0.0 && fieldCapacity > wiltingPoint && fieldCapacity <= 1.0;
    }

    private static double clamp01(double value) {
        if (!Double.isFinite(value)) {
            return 1.0;
        }
        return Math.max(0.0, Math.min(1.0, value));
    }

    private static boolean isMissing(double value) {
        return value <= -9000.0 || Double.isNaN(value);
    }

    private static double defaultIfMissing(double value, double defaultValue) {
        return isMissing(value) ? defaultValue : value;
    }

    private static NetcdfFileWriter createWriter(String path, int timeLen, int cellLen,
            DateTime start, Args args, List<OutputSpec> specs,TimeAxis timeAxis,
            SpatialAxis spatialAxis)
            throws Exception {
        NetcdfFileWriter writer = NetcdfFileWriter.createNew(NetcdfFileWriter.Version.netcdf3, path);
        writer.setLargeFile(true);
        Dimension time = writer.addDimension(null, "time", timeLen);
        Dimension cell = writer.addDimension(null, "point", cellLen);

        Variable timeVar = writer.addVariable(null, "time", DataType.DOUBLE, Arrays.asList(time));
        writer.addVariableAttribute(timeVar, new Attribute("units", timeAxis.units));
        writer.addVariableAttribute(timeVar, new Attribute("calendar", timeAxis.calendar));

        Variable xVar=writer.addVariable(null,spatialAxis.xName,DataType.DOUBLE,Arrays.asList(cell));
        Variable yVar=writer.addVariable(null,spatialAxis.yName,DataType.DOUBLE,Arrays.asList(cell));
        for(Attribute attribute:spatialAxis.xAttributes)writer.addVariableAttribute(xVar,attribute);
        for(Attribute attribute:spatialAxis.yAttributes)writer.addVariableAttribute(yVar,attribute);
        Variable crsVar=null;
        if(spatialAxis.gridMappingName!=null){
            crsVar=writer.addVariable(null,spatialAxis.gridMappingName,DataType.INT,new ArrayList<Dimension>());
            for(Attribute attribute:spatialAxis.gridMappingAttributes)if(!attribute.getDataType().isUnsigned())
                writer.addVariableAttribute(crsVar,attribute);
        }

        for(OutputSpec spec:specs){
            String units=("daily".equals(args.outputInterval)&&spec.sum)?"mm day-1":spec.units;
            addOutput(writer,spec.variable,units,spec.longName,time,cell);
            Variable variable=writer.findVariable(spec.variable);
            writer.addVariableAttribute(variable,new Attribute("coordinates",spatialAxis.xName+" "+spatialAxis.yName));
            if(spatialAxis.gridMappingName!=null)writer.addVariableAttribute(variable,new Attribute("grid_mapping",spatialAxis.gridMappingName));
            writer.addVariableAttribute(variable,new Attribute("original_oms_output",spec.originalName));
            writer.addVariableAttribute(variable,new Attribute("temporal_aggregation",
                    "daily".equals(args.outputInterval)?(spec.sum?"daily_sum":"daily_mean"):"native_timestep"));
        }

        writer.addGroupAttribute(null, new Attribute("title", "Prospero NetCDF output"));
        writer.addGroupAttribute(null, new Attribute("source", "ProsperoModelReadyNetcdfRunner"));
        writer.addGroupAttribute(null, new Attribute("model_configuration_version",
                "java-native-fractional-pft-full-output-2026-08-06"));
        writer.addGroupAttribute(null, new Attribute("time_step_minutes", args.timeStepMinutes));
		writer.addGroupAttribute(null, new Attribute("input_file", args.input));
		writer.addGroupAttribute(null, new Attribute("configuration_file", args.configFile == null ? "none (all options on the command line)" : args.configFile));
		writer.addGroupAttribute(null, new Attribute("configuration_file_sha256", args.configSha256 == null ? "" : args.configSha256));
		writer.addGroupAttribute(null, new Attribute("configuration_file_text", args.configText == null ? "" : args.configText));
		writer.addGroupAttribute(null, new Attribute("type_of_canopy", args.typeOfCanopy));
		writer.addGroupAttribute(null, new Attribute("root_type", args.rootType));
		writer.addGroupAttribute(null, new Attribute("canopy_height_type", args.canopyHeightType));
		writer.addGroupAttribute(null, new Attribute("use_water_stress", Boolean.toString(args.useWaterStress)));
		writer.addGroupAttribute(null, new Attribute("crop_coefficient", Double.valueOf(args.cropCoefficient)));
		writer.addGroupAttribute(null, new Attribute("crop_coefficient_independent_of_water_stress",
				Boolean.toString(args.cropCoefficientIndependentOfWaterStress)));
		/*
		 * The snow gate settings had to be re-established experimentally when reproducing the
		 * accepted baseline because no build wrote them. Record every prognostic setting so the
		 * same reconstruction is never needed for this feature.
		 */
		writer.addGroupAttribute(null, new Attribute("use_prognostic_soil_water",
				Boolean.toString(args.usePrognosticSoilWater)));
		if (args.usePrognosticSoilWater) {
			writer.addGroupAttribute(null, new Attribute("prognostic_drainage_tau_hours",
					Double.toString(args.prognosticDrainageTauHours)));
			writer.addGroupAttribute(null, new Attribute("prognostic_melt_tau_hours",
					Double.toString(args.prognosticMeltTauHours)));
			writer.addGroupAttribute(null, new Attribute("prognostic_snow_threshold_mm",
					Double.toString(args.prognosticSnowThresholdMm)));
			writer.addGroupAttribute(null, new Attribute("prognostic_residual_fraction",
					Double.toString(args.prognosticResidualFraction)));
			writer.addGroupAttribute(null, new Attribute("prognostic_reservoir_depth_file",
					args.prognosticReservoirDepthFile));
		}
		writer.addGroupAttribute(null, new Attribute("use_per_cell_soil_water_limits", Boolean.toString(args.usePerCellSoilWaterLimits)));
		writer.addGroupAttribute(null, new Attribute("water_field_capacity_fallback", args.waterFieldCapacity));
		writer.addGroupAttribute(null, new Attribute("water_wilting_point_fallback", args.waterWiltingPoint));
		writer.addGroupAttribute(null, new Attribute("use_radiation_stress", Boolean.toString(args.useRadiationStress)));
		writer.addGroupAttribute(null, new Attribute("use_temperature_stress", Boolean.toString(args.useTemperatureStress)));
		writer.addGroupAttribute(null, new Attribute("use_vpd_stress", Boolean.toString(args.useVdpStress)));
		writer.addGroupAttribute(null, new Attribute("radiation_stress_alpha", args.alpha));
		writer.addGroupAttribute(null, new Attribute("radiation_stress_theta", args.theta));
		writer.addGroupAttribute(null, new Attribute("vpd_stress_vpd0_kpa", args.vpd0));
		writer.addGroupAttribute(null, new Attribute("temperature_stress_tl_c", args.tl));
		writer.addGroupAttribute(null, new Attribute("temperature_stress_t0_c", args.t0));
		writer.addGroupAttribute(null, new Attribute("temperature_stress_th_c", args.th));
		writer.addGroupAttribute(null, new Attribute("suppress_night_transpiration", Boolean.toString(args.suppressNightTranspiration)));
		writer.addGroupAttribute(null, new Attribute("night_transpiration_stress", args.nightTranspirationStress));
		writer.addGroupAttribute(null, new Attribute("neutralize_radiation_stress_at_night", Boolean.toString(args.neutralizeRadiationStressAtNight)));
		writer.addGroupAttribute(null, new Attribute("leaf_resistance_multiplier_fallback", args.leafResistanceMultiplier));
		writer.addGroupAttribute(null, new Attribute("use_per_cell_leaf_resistance", Boolean.toString(args.usePerCellLeafResistance)));
		writer.addGroupAttribute(null, new Attribute("soil_evaporation_resistance_multiplier", args.soilEvaporationResistanceMultiplier));
		writer.addGroupAttribute(null, new Attribute("under_canopy_soil_wind_factor", Double.isFinite(args.underCanopySoilWindFactor) ? args.underCanopySoilWindFactor : 1.0));
		writer.addGroupAttribute(null, new Attribute("night_stomatal_factor", args.nightStomatalFactor));
		writer.addGroupAttribute(null, new Attribute("night_stomatal_factor_mode",
				"PFT CSV night_stomatal_factor for vegetated tiles; global fallback otherwise"));
		writer.addGroupAttribute(null, new Attribute("night_shortwave_threshold", args.nightShortwaveThreshold));
		writer.addGroupAttribute(null, new Attribute("lai_multiplier", args.laiMultiplier));
		writer.addGroupAttribute(null, new Attribute("low_sun_sine_threshold", args.lowSunSineThreshold));
		writer.addGroupAttribute(null, new Attribute("solar_clock_utc_offset_hours", args.solarClockUtcOffsetHours));
		// A variable supplied through --input-files silently replaces the one in the
		// main input file, so a run is not self-describing unless the map is recorded.
		writer.addGroupAttribute(null, new Attribute("input_file_overrides",
				args.inputFiles.isEmpty() ? "none" : args.inputFiles.toString()));
		writer.addGroupAttribute(null, new Attribute("max_beam_normal_irradiance", args.maxBeamNormalIrradiance));
		writer.addGroupAttribute(null, new Attribute("free_convection_sensible_heat", String.valueOf(args.freeConvectionSensibleHeat)));
		writer.addGroupAttribute(null, new Attribute("canopy_aerodynamic_resistance", String.valueOf(args.canopyAerodynamicResistance)));
		writer.addGroupAttribute(null, new Attribute("free_convection_soil_sensible_heat", String.valueOf(args.freeConvectionSoilSensibleHeat)));
		writer.addGroupAttribute(null, new Attribute("open_water_skin_at_air_temperature", String.valueOf(args.openWaterSkinAtAirTemperature)));
		writer.addGroupAttribute(null, new Attribute("snow_surface_energy_diagnostic", String.valueOf(args.snowSurfaceEnergyDiagnostic)));
		writer.addGroupAttribute(null, new Attribute("snow_surface_branch", String.valueOf(args.snowSurfaceBranch)));
		writer.addGroupAttribute(null, new Attribute("snow_surface_branch_strict", String.valueOf(args.snowSurfaceBranchStrict)));
		writer.addGroupAttribute(null, new Attribute("snow_emissivity", args.snowEmissivity));
		writer.addGroupAttribute(null, new Attribute("snow_melt_surface_liquid", String.valueOf(args.snowMeltSurfaceLiquid)));
		writer.addGroupAttribute(null, new Attribute("snow_heat_storage", String.valueOf(args.snowHeatStorage)));
		writer.addGroupAttribute(null, new Attribute("snow_specific_heat", args.snowSpecificHeat));
		writer.addGroupAttribute(null, new Attribute("roughness_aerodynamic_resistance", String.valueOf(args.roughnessAerodynamicResistance)));
		writer.addGroupAttribute(null, new Attribute("supply_limited_soil_evaporation", String.valueOf(args.supplyLimitedSoilEvaporation)));
		if (args.supplyLimitedSoilEvaporation) {
			writer.addGroupAttribute(null, new Attribute("supply_beta_replaces_sellers", String.valueOf(args.supplyBetaReplacesSellers)));
			writer.addGroupAttribute(null, new Attribute("allow_stacked_supply_limitation", String.valueOf(args.allowStackedSupplyLimitation)));
			writer.addGroupAttribute(null, new Attribute("surface_evaporative_layer_thickness_m", args.surfaceEvaporativeLayerThickness));
			writer.addGroupAttribute(null, new Attribute("supply_storage_source", "diagnosed as theta L1 from the prescribed soil moisture, capped at saturation; NOT integrated, so the layer's water balance is an availability bound and not a conservation statement"));
			writer.addGroupAttribute(null, new Attribute("supply_combination_rule", "max(r_beta, r_mass), never a sum"));
			writer.addGroupAttribute(null, new Attribute("supply_arm", args.allowStackedSupplyLimitation ? "5C stacked, a documented error" : (args.supplyBetaReplacesSellers ? "5A CLM beta in place of Sellers" : "5B mass bound only, Sellers retained")));
		}
		writer.addGroupAttribute(null, new Attribute("ground_roughness_momentum_soil_m", args.groundRoughnessMomentumSoil));
		writer.addGroupAttribute(null, new Attribute("ground_roughness_momentum_snow_m", args.groundRoughnessMomentumSnow));
		writer.addGroupAttribute(null, new Attribute("von_karman_constant", args.vonKarmanConstant));
		writer.addGroupAttribute(null, new Attribute("stability_correction", String.valueOf(args.stabilityCorrection)));
		writer.addGroupAttribute(null, new Attribute("stability_richardson_cap", args.stabilityRichardsonCap));
		writer.addGroupAttribute(null, new Attribute("stability_stable_side_only", String.valueOf(args.stabilityStableSideOnly)));
		writer.addGroupAttribute(null, new Attribute("free_convection_one_sided", String.valueOf(args.freeConvectionOneSided || args.stabilityCorrection)));
		writer.addGroupAttribute(null, new Attribute("stability_source", "Louis (1979) BLM 17:187-202 eqs (14)-(15) on the bulk "
				+ "Richardson number Ri_b = g z_t (Ta - Ts)/(Ta u(z_t)^2) over the layer [0, z_t], z_t the air-temperature reference height, "
				+ "u(z_t) the forcing wind at z_u interpolated along the neutral log profile ln(z_t/z0m)/ln(z_u/z0m); evaluated "
				+ "at the trial surface temperature inside the surface energy balance; stable side capped at stability_richardson_cap; "
				+ "applied only where aerodynamic_regime is 1 or 2; with the correction on, the free-convection floor of the soil sensible heat acts on the unstable side (Ts > Ta) only"));
		writer.addGroupAttribute(null, new Attribute("snow_mass_diagnostics", "soil_melt_water_equivalent = melt energy * dt / 3.34e5 J kg-1 (pre-existing); "
				+ "snow_sublimation_mm = snow-branch latent flux * dt / latent heat used (commit 8); diagnostics only, nothing is decremented"));
		writer.addGroupAttribute(null, new Attribute("air_temperature_reference_height_m", Parameters.getInstance().airTemperatureReferenceHeight));
		writer.addGroupAttribute(null, new Attribute("snow_burial_density_ceiling", Parameters.getInstance().snowBurialDensityCeiling));
		writer.addGroupAttribute(null, new Attribute("roughness_source", "CLM 4.5 Tech Note sec 5.2 pre-eq(5.79); z_0h from eq (5.79) after Zilitinkevich (1970)"));
		writer.addGroupAttribute(null, new Attribute("snow_surface_threshold_mm", args.snowSurfaceThresholdMm));
		writer.addGroupAttribute(null, new Attribute("soil_resistance_at_reference_wind", String.valueOf(args.soilResistanceAtReferenceWind)));
		writer.addGroupAttribute(null, new Attribute("conductive_ground_heat_flux", String.valueOf(args.conductiveGroundHeatFlux)));
		writer.addGroupAttribute(null, new Attribute("conductive_ground_heat_flux_strict", String.valueOf(args.conductiveGroundHeatFluxStrict)));
		writer.addGroupAttribute(null, new Attribute("prognostic_surface_temperature", String.valueOf(args.prognosticSurfaceTemperature)));
		writer.addGroupAttribute(null, new Attribute("surface_thermal_layer_thickness_m", String.valueOf(args.surfaceThermalLayerThickness)));
		writer.addGroupAttribute(null, new Attribute("surface_temperature_cold_start", String.valueOf(args.surfaceTemperatureColdStart)));
		writer.addGroupAttribute(null, new Attribute("consistent_canopy_soil_longwave", String.valueOf(args.consistentCanopySoilLongwave)));
		writer.addGroupAttribute(null, new Attribute("wind_reference_height_m", args.windReferenceHeightM));
		writer.addGroupAttribute(null, new Attribute("wind_reference_height_factor",
				Double.isFinite(args.windReferenceHeightM) && args.windReferenceHeightM > 5.42 / 67.8
				? 4.87 / Math.log(67.8 * args.windReferenceHeightM - 5.42) : 1.0));
		writer.addGroupAttribute(null, new Attribute("cuticular_stress_floor", args.cuticularStressFloor));
		writer.addGroupAttribute(null, new Attribute("stomatal_temperature_at_leaf_temperature", String.valueOf(args.stomatalTemperatureAtLeafTemperature)));
		writer.addGroupAttribute(null, new Attribute("use_observed_albedo", Boolean.toString(args.useObservedAlbedo)));
		writer.addGroupAttribute(null, new Attribute("diffuse_extinction_coefficient",
				Double.isFinite(args.diffuseExtinctionCoefficient) ? args.diffuseExtinctionCoefficient : 0.719));
		writer.addGroupAttribute(null, new Attribute("use_sellers_soil_resistance", Boolean.toString(args.useSellersSoilResistance)));
		writer.addGroupAttribute(null, new Attribute("sellers_resistance_coupling", args.sellersResistanceCoupling));
		writer.addGroupAttribute(null, new Attribute("frost_gate_soil_evaporation", Boolean.toString(args.frostGateSoilEvaporation)));
		writer.addGroupAttribute(null, new Attribute("frost_gate_pre_solve", Boolean.toString(args.frostGatePreSolve)));
		writer.addGroupAttribute(null, new Attribute("use_soil_energy_balance", Boolean.toString(args.useSoilEnergyBalance)));
		writer.addGroupAttribute(null, new Attribute("snow_gate_max_air_temperature_c", Double.toString(args.snowGateMaxAirTemperatureC)));
		writer.addGroupAttribute(null, new Attribute("snow_gate_pre_solve", Boolean.toString(args.snowGatePreSolve)));
		writer.addGroupAttribute(null, new Attribute("allow_soil_condensation", Boolean.toString(args.allowSoilCondensation)));
		/*
		 * Recorded so a run self-documents which leaf energy balance produced it.
		 * false is the legacy linearisation in RadiationMethod, which is only the
		 * radiative-feedback term about air temperature and admits no sky longwave
		 * at all; true is the exact Stefan--Boltzmann solve that uses the forcing's
		 * downward longwave.  Read from the same environment variable the
		 * per-timestep assignment reads, so the attribute cannot disagree with the
		 * physics that actually ran.
		 */
		writer.addGroupAttribute(null, new Attribute("use_nonlinear_leaf_energy_balance",
				Boolean.toString(args.useNonlinearLeafEnergyBalance)));
		writer.addGroupAttribute(null, new Attribute("use_canopy_longwave_attenuation",
				Boolean.toString(args.useCanopyLongwaveAttenuation)));
		writer.addGroupAttribute(null, new Attribute("longwave_extinction_coefficient",
				Double.toString(args.longwaveExtinctionCoefficient)));
		writer.addGroupAttribute(null, new Attribute("stress_on_stomatal_conductance", String.valueOf(args.stressOnStomatalConductance)));
		writer.addGroupAttribute(null, new Attribute("stress_placement", args.stressOnStomatalConductance
				? "Jarvis (1976): f scales the stomatal conductance only, g_tot = 1/(r_s/f + r_b) (commit 9)"
				: "historical: f scales the series total g_tot = 1/(r_s + r_b), i.e. the boundary layer too"));
		writer.addGroupAttribute(null, new Attribute("urban_holdout_alpha_file", args.urbanHoldoutAlphaFile));
		writer.addGroupAttribute(null, new Attribute("urban_zero_tile_fallback", Boolean.toString(args.urbanZeroTileFallback)));
        writer.addGroupAttribute(null,new Attribute("output_interval",args.outputInterval));
        writer.addGroupAttribute(null,new Attribute("spatial_alignment","strict coordinate equality; no reprojection or resampling"));
        writer.addGroupAttribute(null,new Attribute("cell_id_used_for_alignment","false"));
        writer.addGroupAttribute(null,new Attribute("input_unit_conversion","none; required units validated before execution"));
        writer.addGroupAttribute(null,new Attribute("coordinate_reference_system","preserved from configured reference coordinates"));
        writer.addGroupAttribute(null,new Attribute("fractional_pft",Boolean.toString(args.useFractionalPft)));
        if(args.useFractionalPft){
            writer.addGroupAttribute(null,new Attribute("pft_tile_library",args.pftTileLibrary));
            writer.addGroupAttribute(null,new Attribute("pft_parameter_library",args.pftParameterLibrary));
            if (args.pftCellOverrideFile != null && !args.pftCellOverrideFile.trim().isEmpty()) writer.addGroupAttribute(null,
                    new Attribute("pft_cell_override_file",args.pftCellOverrideFile));
            writer.addGroupAttribute(null,new Attribute("pft_land_cover",args.landCoverRaster));
            writer.addGroupAttribute(null,new Attribute("pft_aggregation","sum(pft_fraction * tile_value) in Java"));
        }
        writer.create();
        return writer;
    }

    private static void addOutput(NetcdfFileWriter writer, String name, String units, String longName,
            Dimension time, Dimension cell) {
        Variable variable = writer.addVariable(null, name, DataType.FLOAT, Arrays.asList(time, cell));
        writer.addVariableAttribute(variable, new Attribute("units", units));
        writer.addVariableAttribute(variable, new Attribute("long_name", longName));
        writer.addVariableAttribute(variable, new Attribute("_FillValue", FILL));
    }

    private static void writeCoordinates(NetcdfFileWriter writer,OutputVars vars,TimeAxis timeAxis,
            SpatialAxis spatialAxis,int[] retained,int stepsPerDay,String interval)
            throws Exception {
        int timeLen="daily".equals(interval)?(timeAxis.raw.length+stepsPerDay-1)/stepsPerDay:timeAxis.raw.length;
        ucar.ma2.ArrayDouble.D1 time=new ucar.ma2.ArrayDouble.D1(timeLen);
        for(int i=0;i<timeLen;i++)time.set(i,timeAxis.raw["daily".equals(interval)?i*stepsPerDay:i]);
        ucar.ma2.ArrayDouble.D1 x=new ucar.ma2.ArrayDouble.D1(retained.length);
        ucar.ma2.ArrayDouble.D1 y=new ucar.ma2.ArrayDouble.D1(retained.length);
        for(int i=0;i<retained.length;i++){x.set(i,spatialAxis.x[retained[i]]);y.set(i,spatialAxis.y[retained[i]]);}
        writer.write(vars.time, time);
        writer.write(vars.x,x);writer.write(vars.y,y);
    }

    private static void writeBlock(NetcdfFileWriter writer, OutputVars out, int c0,
            Map<OutputSpec,ArrayFloat.D2> arrays) throws Exception {
        int[] origin = {0, c0};
        for(Map.Entry<OutputSpec,ArrayFloat.D2> entry:arrays.entrySet()){
            writer.write(out.data.get(entry.getKey()),origin,entry.getValue());
        }
    }

    private static int dimension(NetcdfFile nc, String name) {
        Dimension dimension = nc.findDimension(name);
        if (dimension == null) {
            throw new IllegalArgumentException("Missing dimension: " + name);
        }
        return dimension.getLength();
    }

    private static Map<String, Variable> requireVariables(InputBundle inputs, Args args,
            int timeLen, int cellLen) {
        Map<String, Variable> out = new HashMap<>();
        for (String name : INPUT_NAMES) {
            if (!args.isDynamicInput(name)) {
                continue;
            }
            Variable variable = inputs.variable(name, args);
            if (variable == null) {
                if ("soil_heat_flux".equals(name)
                        || ("snow_water_equivalent".equals(name) && !args.useSnowGate)
                        || ("surface_albedo".equals(name) && !args.useObservedAlbedo)
                        || ("precipitation".equals(name) && !args.usePrognosticSoilWater)
                        || ("soil_reference_temperature".equals(name) && !args.conductiveGroundHeatFlux)
                        || "soil_thermal_conductivity_dynamic".equals(name)
                        || "soil_volumetric_heat_capacity_dynamic".equals(name)
                        || ("snow_thermal_resistance".equals(name) && !args.snowSurfaceBranch)
                        || "root_zone_soil_moisture".equals(name)) {
                    continue;
                }
                throw new IllegalArgumentException("Missing required dynamic variable: " + name);
            }
            if (variable.getRank() != 2 || variable.getShape(0) != timeLen
                    || variable.getShape(1) != cellLen) {
                throw new IllegalArgumentException("Input " + name + " (" + variable.getFullName()
                        + ") must have shape [" + args.timeDimension + "," + args.cellDimension
                        + "] = [" + timeLen + "," + cellLen + "] but is "
                        + Arrays.toString(variable.getShape()));
            }
            String requiredUnits = REQUIRED_INPUT_UNITS.get(name);
            if (requiredUnits != null) {
                String actualUnits = variable.findAttributeString("units", null);
                if (actualUnits == null || !normalizeUnits(requiredUnits).equals(normalizeUnits(actualUnits))) {
                    throw new IllegalArgumentException("Input " + name + " must have units '"
                            + requiredUnits + "' but " + variable.getFullName() + " declares '"
                            + actualUnits + "'. Prospero does not convert input units.");
                }
            }
            out.put(name, variable);
        }
        return out;
    }

    private static String normalizeUnits(String value) {
        return value == null ? "" : value.trim().replaceAll("\\s+", " ");
    }

    private static StaticCells readStaticCells(InputBundle inputs, Args args, int cellLen) throws Exception {
        // IDs are internal sequential indices only. Input alignment is exclusively x/y/time based.
        int[] cellIds = readInt1d(null, cellLen);
        double[] elevation = readDouble1d(inputs.requiredVariable("elevation", args), cellLen);
        double[] latitude = readDouble1d(inputs.requiredVariable("latitude", args), cellLen);
        double[] longitude = readDouble1d(inputs.requiredVariable("longitude", args), cellLen);
        double[] leafResistanceMultiplier =
                readOptionalDouble1d(inputs.variable("leaf_resistance_multiplier", args), cellLen);
        double[] minimumStomatalResistance =
                readOptionalDouble1d(inputs.variable("minimum_stomatal_resistance", args), cellLen);
        double[] soilThetaSaturation =
                readOptionalDouble1d(inputs.variable("soil_theta_s", args), cellLen);
        double[] soilFieldCapacity =
                readOptionalDouble1d(inputs.variable("soil_field_capacity_rootzone", args), cellLen);
        double[] soilWiltingPoint =
                readOptionalDouble1d(inputs.variable("soil_wilting_point_rootzone", args), cellLen);
        double[] soilFieldCapacityTopsoil =
                readOptionalDouble1d(inputs.variable("soil_field_capacity_topsoil", args), cellLen);
        double[] soilWiltingPointTopsoil =
                readOptionalDouble1d(inputs.variable("soil_wilting_point_topsoil", args), cellLen);
        double[] soilReferenceDepth =
                readOptionalDouble1d(inputs.variable("soil_reference_depth", args), cellLen);
        double[] soilThermalConductivity =
                readOptionalDouble1d(inputs.variable("soil_thermal_conductivity", args), cellLen);
        double[] soilVolumetricHeatCapacity =
                readOptionalDouble1d(inputs.variable("soil_volumetric_heat_capacity", args), cellLen);
        return new StaticCells(cellIds, elevation, latitude, longitude,
                leafResistanceMultiplier, minimumStomatalResistance,
                soilThetaSaturation, soilFieldCapacity, soilWiltingPoint,
                soilFieldCapacityTopsoil, soilWiltingPointTopsoil,
                soilReferenceDepth, soilThermalConductivity, soilVolumetricHeatCapacity);
    }

    private static final class SpatialAxis{
        final String xName,yName,gridMappingName;final List<Attribute> xAttributes,yAttributes,gridMappingAttributes;final double[] x,y;
        SpatialAxis(String xn,String yn,List<Attribute> xa,List<Attribute> ya,double[] x,double[] y,String gm,List<Attribute> ga){
            this.xName=xn;this.yName=yn;this.xAttributes=xa;this.yAttributes=ya;this.x=x;this.y=y;
            this.gridMappingName=gm;this.gridMappingAttributes=ga;
        }
        static SpatialAxis read(InputBundle inputs,Args args,int length)throws Exception{
            String[] names=args.inputCoordinateVariables.get("air_temperature");
            if(names==null)throw new IllegalArgumentException("air_temperature must define reference x/y/time coordinates");
            NetcdfFile reference=inputs.file("air_temperature",args);
            Variable xv=reference.findVariable(names[0]),yv=reference.findVariable(names[1]);
            if(xv==null||yv==null)throw new IllegalArgumentException("Reference x/y coordinate variables are missing");
            String xn=xv.getShortName(),yn=yv.getShortName();
            if(xn.equals(yn))throw new IllegalArgumentException("Spatial x/y coordinate variable names must differ");
            Variable data=inputs.variable("air_temperature",args);NetcdfFile source=inputs.file("air_temperature",args);
            String gm=data==null?null:data.findAttributeString("grid_mapping",null);Variable crs=gm==null?null:source.findVariable(gm);
            return new SpatialAxis(xn,yn,safeAttributes(xv),safeAttributes(yv),
                    InputBundle.vector(xv,length),InputBundle.vector(yv,length),gm,
                    crs==null?new ArrayList<Attribute>():new ArrayList<Attribute>(crs.getAttributes()));
        }
        private static List<Attribute> safeAttributes(Variable variable){
            List<Attribute> out=new ArrayList<Attribute>();
            for(String name:Arrays.asList("units","long_name","standard_name","axis","positive")){
                Attribute attribute=variable.findAttribute(name);if(attribute!=null)out.add(attribute);
            }
            return out;
        }
    }

    private static final class TimeAxis {
        final double[] raw;
        final double[] millis;
        final DateTime[] dates;
        final String units;
        final String calendar;
        TimeAxis(double[] raw,double[] millis,DateTime[] dates,String units,String calendar){
            this.raw=raw;this.millis=millis;this.dates=dates;this.units=units;this.calendar=calendar;
        }
        static TimeAxis read(Variable variable,int expectedStepMinutes)throws Exception{
            String units=variable.findAttributeString("units",null);
            String calendar=variable.findAttributeString("calendar","gregorian");
            if(units==null||!units.toLowerCase(Locale.ROOT).contains(" since "))
                throw new IllegalArgumentException("Time variable "+variable.getFullName()+" requires CF units such as 'hours since YYYY-MM-DD HH:mm:ss'");
            CalendarDateUnit dateUnit=CalendarDateUnit.of(calendar,units);
            double[] raw=InputBundle.vector(variable,variable.getShape(0));double[] millis=new double[raw.length];DateTime[] dates=new DateTime[raw.length];
            for(int i=0;i<raw.length;i++){
                CalendarDate date=dateUnit.makeCalendarDate(raw[i]);millis[i]=date.getMillis();
                dates[i]=new DateTime(date.getMillis(),DateTimeZone.UTC);
                if(i>0){
                    long delta=dates[i].getMillis()-dates[i-1].getMillis();
                    if(delta!=expectedStepMinutes*60000L)throw new IllegalArgumentException("Irregular time axis in "+variable.getFullName()
                            +" at index "+i+": expected "+expectedStepMinutes+" minutes, found "+(delta/60000.0));
                }
            }
            return new TimeAxis(raw,millis,dates,units,calendar);
        }
    }

    /** Opens each distinct NetCDF once and resolves logical inputs to file/variable names. */
    private static final class InputBundle implements AutoCloseable {
        final NetcdfFile primary;
        final Map<String, NetcdfFile> files = new LinkedHashMap<String, NetcdfFile>();

        private InputBundle(NetcdfFile primary) { this.primary = primary; }

        static InputBundle open(Args args) throws Exception {
            // --input may be a GEOSPACE-1D style station csv folder: the month containing --start-date is built in memory
            NetcdfFile primary = new java.io.File(args.input).isDirectory()
                    ? CsvStationInput.open(args.input, args.startDate) : NetcdfFiles.open(args.input);
            InputBundle bundle = new InputBundle(primary);
            bundle.files.put(args.input, primary);
            try {
                for (String path : args.inputFiles.values()) {
                    if (!bundle.files.containsKey(path)) bundle.files.put(path, NetcdfFiles.open(path));
                }
                return bundle;
            } catch (Exception ex) {
                bundle.close();
                throw ex;
            }
        }

        Variable variable(String logicalName, Args args) {
            String path = args.inputFiles.containsKey(logicalName)
                    ? args.inputFiles.get(logicalName) : args.input;
            NetcdfFile file = files.get(path);
            if (file == null) return null;
            String actual = args.inputVariables.containsKey(logicalName)
                    ? args.inputVariables.get(logicalName) : defaultVariableName(logicalName);
            return file.findVariable(actual);
        }
        NetcdfFile file(String logicalName,Args args){
            return files.get(args.inputFiles.getOrDefault(logicalName,args.input));
        }

        Variable requiredVariable(String logicalName, Args args) {
            Variable variable = variable(logicalName, args);
            if (variable == null) throw new IllegalArgumentException("Missing input " + logicalName
                    + "; configured variable=" + args.inputVariables.get(logicalName)
                    + ", file=" + args.inputFiles.get(logicalName));
            return variable;
        }

        TimeAxis validateCoordinates(Args args, int timeLen, int cellLen, DateTime modelStart) throws Exception {
            Variable masterTime = requiredVariable("time", args);
            requireVector(masterTime, timeLen, "time");
            TimeAxis masterAxis = TimeAxis.read(masterTime, args.timeStepMinutes);
            String[] referenceCoordinates=args.inputCoordinateVariables.get("air_temperature");
            if(referenceCoordinates==null)throw new IllegalArgumentException("air_temperature defines the reference spatial grid");
            NetcdfFile referenceFile=file("air_temperature",args);
            Variable referenceX=referenceFile.findVariable(referenceCoordinates[0]);
            Variable referenceY=referenceFile.findVariable(referenceCoordinates[1]);
            if(referenceX==null||referenceY==null)throw new IllegalArgumentException("Reference x/y coordinates are missing");
            double[] expectedLongitude = vector(referenceX,cellLen);
            double[] expectedLatitude = vector(referenceY,cellLen);
            String expectedCrs=crsSignature(file("air_temperature",args),variable("air_temperature",args));
            if(Math.abs(masterAxis.dates[0].getMillis()-modelStart.getMillis())>1000L)
                throw new IllegalArgumentException("Configured model start "+modelStart
                        +" does not match NetCDF time axis start "+masterAxis.dates[0]);
            for (String logical : INPUT_NAMES) {
                if(!args.isDynamicInput(logical))continue;
                String path=args.inputFiles.getOrDefault(logical,args.input);
                NetcdfFile source=files.get(path);
                String[] coordinates=args.inputCoordinateVariables.get(logical);
                if(coordinates==null){
                    /*
                     * Optional dynamic inputs carry no coordinate specification when
                     * their feature is switched off; they are skipped in
                     * requireVariables for the same reason.
                     */
                    if("soil_heat_flux".equals(logical)
                            ||("snow_water_equivalent".equals(logical)&&!args.useSnowGate)
                            ||("surface_albedo".equals(logical)&&!args.useObservedAlbedo)
                            ||("precipitation".equals(logical)&&!args.usePrognosticSoilWater)
                            ||("soil_reference_temperature".equals(logical)&&!args.conductiveGroundHeatFlux)
                            ||"soil_thermal_conductivity_dynamic".equals(logical)
                            ||"soil_volumetric_heat_capacity_dynamic".equals(logical)
                            ||("snow_thermal_resistance".equals(logical)&&!args.snowSurfaceBranch)
                            ||"root_zone_soil_moisture".equals(logical))continue;
                    throw new IllegalArgumentException("Missing coordinate specification for "+logical);
                }
                Variable longitude=source.findVariable(coordinates[0]);
                Variable latitude=source.findVariable(coordinates[1]);
                Variable time=source.findVariable(coordinates[2]);
                if(longitude==null||latitude==null||time==null)
                    throw new IllegalArgumentException("Input "+logical+" must contain configured x/y/time variables in "+path);
                requireVector(longitude,cellLen,"x coordinate for "+logical);
                requireVector(latitude,cellLen,"y coordinate for "+logical);
                requireVector(time,timeLen,"time for "+logical);
                compare(expectedLongitude,vector(longitude,cellLen),"x coordinate for "+logical,path,1e-10);
                compare(expectedLatitude,vector(latitude,cellLen),"y coordinate for "+logical,path,1e-10);
                TimeAxis axis=TimeAxis.read(time,args.timeStepMinutes);
                compare(masterAxis.millis,axis.millis,"decoded time for "+logical,path,0.5);
                String actualCrs=crsSignature(source,variable(logical,args));
                if(!expectedCrs.equals(actualCrs))throw new IllegalArgumentException("CRS/grid-mapping mismatch for "+logical+" in "+path);
                String configuredStart=args.inputStartTimes.get(logical);
                if(configuredStart!=null&&!configuredStart.trim().isEmpty()){
                    DateTime inputStart=Args.parseStartDate(configuredStart);
                    if(Math.abs(inputStart.getMillis()-axis.dates[0].getMillis())>1000L)
                        throw new IllegalArgumentException("Start time mismatch for "+logical
                            +": configured "+inputStart+", NetCDF starts "+axis.dates[0]);
                }
            }
            return masterAxis;
        }

        private static String crsSignature(NetcdfFile file,Variable data){
            if(file==null||data==null)return "";String mapping=data.findAttributeString("grid_mapping","");
            if(mapping.isEmpty())return "";Variable crs=file.findVariable(mapping);if(crs==null)return "missing:"+mapping;
            StringBuilder text=new StringBuilder(mapping);
            for(Attribute attribute:crs.getAttributes())text.append('|').append(attribute.toString());
            return text.toString();
        }

        private static void requireVector(Variable variable,int length,String label) {
            if(variable.getRank()!=1||variable.getShape(0)!=length)
                throw new IllegalArgumentException(label+" must be a vector of length "+length);
        }
        private static double[] vector(Variable variable,int length)throws Exception{
            Array array=variable.read();Index index=array.getIndex();double[] values=new double[length];
            for(int i=0;i<length;i++)values[i]=array.getDouble(index.set(i));return values;
        }
        private static void compare(double[] expected,double[] actual,String label,String path,double tolerance){
            for(int i=0;i<expected.length;i++)if(Math.abs(expected[i]-actual[i])>tolerance)
                throw new IllegalArgumentException(label+" mismatch at index "+i+" in "+path
                        +": expected "+expected[i]+", found "+actual[i]);
        }

        private static String defaultVariableName(String logicalName) {
            if ("elevation".equals(logicalName)) return "elevation_m";
            return logicalName;
        }

        public void close() {
            for (NetcdfFile file : new LinkedHashSet<NetcdfFile>(files.values())) {
                try { file.close(); } catch (Exception ignored) { }
            }
        }
    }

    private static Variable requiredAny(NetcdfFile nc, String... names) {
        for (String name : names) {
            Variable variable = nc.findVariable(name);
            if (variable != null) {
                return variable;
            }
        }
        throw new IllegalArgumentException("Missing one of: " + String.join(", ", names));
    }

    private static int[] readInt1d(Variable variable, int len) throws Exception {
        int[] values = new int[len];
        if (variable == null) {
            for (int i = 0; i < len; i++) {
                values[i] = i;
            }
            return values;
        }
        Array data = variable.read(new int[] {0}, new int[] {len});
        Index index = data.getIndex();
        for (int i = 0; i < len; i++) {
            values[i] = data.getInt(index.set(i));
        }
        return values;
    }

    private static double[] readOptionalDouble1d(Variable variable, int len) throws Exception {
        if (variable == null) {
            return null;
        }
        return readDouble1d(variable, len);
    }

    private static double[] readDouble1d(Variable variable, int len) throws Exception {
        double[] values = new double[len];
        Array data = variable.read(new int[] {0}, new int[] {len});
        Index index = data.getIndex();
        for (int i = 0; i < len; i++) {
            values[i] = data.getDouble(index.set(i));
        }
        return values;
    }

    private static int yearFromPath(String path) {
        Matcher matcher = Pattern.compile("(\\d{4})\\.nc$").matcher(path);
        if (!matcher.find()) {
            throw new IllegalArgumentException("Cannot infer year from filename. Pass --year.");
        }
        return Integer.parseInt(matcher.group(1));
    }

    private static final class DynamicBlock {
        private final Map<String, Array> data;

        private DynamicBlock(Map<String, Array> data) {
            this.data = data;
        }

        static DynamicBlock read(Map<String, Variable> variables, int timeLen, int c0, int count) throws Exception {
            Map<String, Array> data = new HashMap<>();
            int[] origin = {0, c0};
            int[] shape = {timeLen, count};
            for (Map.Entry<String, Variable> entry : variables.entrySet()) {
                data.put(entry.getKey(), entry.getValue().read(origin, shape));
            }
            return new DynamicBlock(data);
        }

        double get(String name, int t, int c) {
            Array values = data.get(name);
            if (values == null) {
                throw new IllegalArgumentException("Variable not loaded: " + name);
            }
            double value = values.getDouble(values.getIndex().set(t, c));
            return value <= -9000.0 || Double.isNaN(value) ? FILL : value;
        }

        double getOrDefault(String name, int t, int c, double defaultValue) {
            Array values = data.get(name);
            if (values == null) {
                return defaultValue;
            }
            double value = values.getDouble(values.getIndex().set(t, c));
            return value <= -9000.0 || Double.isNaN(value) ? defaultValue : value;
        }
    }

    private static final class StaticCells {
        final int[] cellIds;
        final double[] elevation;
        final double[] latitude;
        final double[] longitude;
        final double[] leafResistanceMultiplier;
        final double[] minimumStomatalResistance;
        final double[] soilThetaSaturation;
        final double[] soilFieldCapacity;
        final double[] soilWiltingPoint;
        final double[] soilFieldCapacityTopsoil;
        final double[] soilWiltingPointTopsoil;
        final double[] soilReferenceDepth;
        final double[] soilThermalConductivity;
        final double[] soilVolumetricHeatCapacity;

        StaticCells(int[] cellIds, double[] elevation, double[] latitude, double[] longitude,
                double[] leafResistanceMultiplier, double[] minimumStomatalResistance,
                double[] soilThetaSaturation,
                double[] soilFieldCapacity, double[] soilWiltingPoint,
                double[] soilFieldCapacityTopsoil, double[] soilWiltingPointTopsoil,
                double[] soilReferenceDepth, double[] soilThermalConductivity,
                double[] soilVolumetricHeatCapacity) {
            this.cellIds = cellIds;
            this.elevation = elevation;
            this.latitude = latitude;
            this.longitude = longitude;
            this.leafResistanceMultiplier = leafResistanceMultiplier;
            this.minimumStomatalResistance = minimumStomatalResistance;
            this.soilThetaSaturation = soilThetaSaturation;
            this.soilFieldCapacity = soilFieldCapacity;
            this.soilWiltingPoint = soilWiltingPoint;
            this.soilFieldCapacityTopsoil = soilFieldCapacityTopsoil;
            this.soilWiltingPointTopsoil = soilWiltingPointTopsoil;
            this.soilReferenceDepth = soilReferenceDepth;
            this.soilThermalConductivity = soilThermalConductivity;
            this.soilVolumetricHeatCapacity = soilVolumetricHeatCapacity;
        }
    }

    private static final class OutputVars {
        final Variable time;
        final Variable x,y;
        final Map<OutputSpec,Variable> data=new LinkedHashMap<OutputSpec,Variable>();

        private OutputVars(NetcdfFileWriter writer) {
            time = writer.findVariable("time");
            Variable foundX=null,foundY=null;
            for(Variable variable:writer.getNetcdfFile().getVariables()){
                if(variable.getRank()==1&&variable.getDimension(0).getShortName().equals("point")){
                    if(foundX==null)foundX=variable;else if(foundY==null)foundY=variable;
                }
            }
            x=foundX;y=foundY;
            for(OutputSpec spec:OutputSpec.values()){
                Variable variable=writer.findVariable(spec.variable);
                if(variable!=null)data.put(spec,variable);
            }
        }

        static OutputVars find(NetcdfFileWriter writer) {
            return new OutputVars(writer);
        }
    }

    private static final class Result {
        double latentHeatSun,latentHeatShade,evapoTranspiration,fluxTranspiration,
            transpiration,fluxEvapoTranspiration,fluxEvaporation,evaporation,
            sensibleHeatSun,sensibleHeatShade,leafTemperatureSun,leafTemperatureShade,
            radiationSun,radiationShade,radiationSoil,canopySun,vapourPressureDeficit,
            radiationStressSun,radiationStressShade,vpdStress,stressSun,stressShade,
            waterStress,temperatureStress,evaporationWaterStress,energyResidualSun,energyResidualShade,
            transpirationNight,evaporationNight,evapoTranspirationNight,
            evaporationBareSoil,evaporationOpenWater,evaporationUnderCanopy,
            soilEvaporationRaw,soilCondensationPotential,soilNetRadiation,
            soilSensibleHeat,soilTemperature,soilEnergyResidual,
            soilSurfaceMinusReference,soilGroundConductance,
            soilSurfaceHeatStorage,soilSurfaceTemperaturePrevious,
            snowSurfaceTemperature,snowPackHeatFlux,snowThermalResistanceUsed,snowLatentHeatFlux,
            snowStorageFlux,snowBaseHeatFlux,snowLayerCount,snowSubSteps,snowEnthalpy,
            surfaceAerodynamicResistance,surfaceRoughnessMomentum,surfaceRoughnessHeat,
            surfaceFrictionVelocity,aerodynamicRegime,
            soilSurfaceResistance,soilSupplyResistance,soilSupplyBeta,soilSupplyStorage,
            soilSupplyMassLimited,
            surfaceAerodynamicResistanceNeutral,surfaceBulkRichardson,surfaceStabilityFactor,
            snowSublimationMm,
            convectiveTransferCoefficient,sensibleHeatTransferCoefficient,latentHeatTransferCoefficient,
            netLongwaveSun,netLongwaveShade,leafVpdSun,leafVpdShade,windInCanopy;
            double netShortwave,outgoingShortwave,netLongwave,outgoingLongwave,netRadiation,systemEnergyResidual,soilStorageFlux;
            /** Melting-point surplus, W m-2, and its water equivalent, mm per timestep. */
            double soilMeltEnergy,soilMeltWater;
            /**
             * The layered pack at the END of this step.  NOT aggregated across tiles - it
             * is per-tile state, stored by the caller against the tile's own key, and a
             * weighted mean of two grids would be meaningless.
             */
            double[] snowLayerMass, snowLayerTemperature;
        void add(Result r,double w){
            latentHeatSun+=w*r.latentHeatSun;latentHeatShade+=w*r.latentHeatShade;
            evapoTranspiration+=w*r.evapoTranspiration;fluxTranspiration+=w*r.fluxTranspiration;
            transpiration+=w*r.transpiration;fluxEvapoTranspiration+=w*r.fluxEvapoTranspiration;
            fluxEvaporation+=w*r.fluxEvaporation;evaporation+=w*r.evaporation;
            sensibleHeatSun+=w*r.sensibleHeatSun;sensibleHeatShade+=w*r.sensibleHeatShade;
            leafTemperatureSun+=w*r.leafTemperatureSun;leafTemperatureShade+=w*r.leafTemperatureShade;
            radiationSun+=w*r.radiationSun;radiationShade+=w*r.radiationShade;
            radiationSoil+=w*r.radiationSoil;canopySun+=w*r.canopySun;
            vapourPressureDeficit+=w*r.vapourPressureDeficit;
            radiationStressSun+=w*r.radiationStressSun;radiationStressShade+=w*r.radiationStressShade;
            vpdStress+=w*r.vpdStress;stressSun+=w*r.stressSun;
            stressShade+=w*r.stressShade;waterStress+=w*r.waterStress;
            temperatureStress+=w*r.temperatureStress;evaporationWaterStress+=w*r.evaporationWaterStress;
            energyResidualSun+=w*r.energyResidualSun;energyResidualShade+=w*r.energyResidualShade;
            transpirationNight+=w*r.transpirationNight;evaporationNight+=w*r.evaporationNight;
            evapoTranspirationNight+=w*r.evapoTranspirationNight;evaporationBareSoil+=w*r.evaporationBareSoil;
            evaporationOpenWater+=w*r.evaporationOpenWater;evaporationUnderCanopy+=w*r.evaporationUnderCanopy;
            soilEvaporationRaw+=w*r.soilEvaporationRaw;soilCondensationPotential+=w*r.soilCondensationPotential;
            soilNetRadiation+=w*r.soilNetRadiation;soilSensibleHeat+=w*r.soilSensibleHeat;
            soilTemperature+=w*r.soilTemperature;soilEnergyResidual+=w*r.soilEnergyResidual;
            soilMeltEnergy+=w*r.soilMeltEnergy;soilMeltWater+=w*r.soilMeltWater;
            // Without this the tile-weighted aggregate keeps its zero initialiser,
            // so a fractional-PFT run would report a ground heat flux of exactly
            // zero on every cell.  systemEnergyResidual is unaffected: it is formed
            // per tile before aggregation and accumulated separately below.
            soilStorageFlux+=w*r.soilStorageFlux;
            soilSurfaceMinusReference+=w*r.soilSurfaceMinusReference;
            soilGroundConductance+=w*r.soilGroundConductance;
            soilSurfaceHeatStorage+=w*r.soilSurfaceHeatStorage;
            soilSurfaceTemperaturePrevious+=w*r.soilSurfaceTemperaturePrevious;
            snowSurfaceTemperature+=w*r.snowSurfaceTemperature;
            snowPackHeatFlux+=w*r.snowPackHeatFlux;
            snowThermalResistanceUsed+=w*r.snowThermalResistanceUsed;
            snowLatentHeatFlux+=w*r.snowLatentHeatFlux;
            snowStorageFlux+=w*r.snowStorageFlux;
            snowBaseHeatFlux+=w*r.snowBaseHeatFlux;
            snowLayerCount+=w*r.snowLayerCount;
            snowSubSteps+=w*r.snowSubSteps;
            surfaceAerodynamicResistance+=w*r.surfaceAerodynamicResistance;
            surfaceRoughnessMomentum+=w*r.surfaceRoughnessMomentum;
            surfaceRoughnessHeat+=w*r.surfaceRoughnessHeat;
            surfaceFrictionVelocity+=w*r.surfaceFrictionVelocity;
            aerodynamicRegime+=w*r.aerodynamicRegime;
            soilSurfaceResistance+=w*r.soilSurfaceResistance;
            soilSupplyResistance+=w*r.soilSupplyResistance;
            soilSupplyBeta+=w*r.soilSupplyBeta;
            soilSupplyStorage+=w*r.soilSupplyStorage;
            soilSupplyMassLimited+=w*r.soilSupplyMassLimited;
            surfaceAerodynamicResistanceNeutral+=w*r.surfaceAerodynamicResistanceNeutral;
            surfaceBulkRichardson+=w*r.surfaceBulkRichardson;
            surfaceStabilityFactor+=w*r.surfaceStabilityFactor;
            snowSublimationMm+=w*r.snowSublimationMm;
            snowEnthalpy+=w*r.snowEnthalpy;
            convectiveTransferCoefficient+=w*r.convectiveTransferCoefficient;
            sensibleHeatTransferCoefficient+=w*r.sensibleHeatTransferCoefficient;
            latentHeatTransferCoefficient+=w*r.latentHeatTransferCoefficient;
            netLongwaveSun+=w*r.netLongwaveSun;netLongwaveShade+=w*r.netLongwaveShade;
            netShortwave+=w*r.netShortwave;outgoingShortwave+=w*r.outgoingShortwave;
            netLongwave+=w*r.netLongwave;outgoingLongwave+=w*r.outgoingLongwave;
            netRadiation+=w*r.netRadiation;systemEnergyResidual+=w*r.systemEnergyResidual;
            leafVpdSun+=w*r.leafVpdSun;leafVpdShade+=w*r.leafVpdShade;windInCanopy+=w*r.windInCanopy;
        }
        void applyUrbanHoldout(double a){
            evapoTranspiration*=a; transpiration*=a; evaporation*=a;
            fluxEvapoTranspiration*=a; fluxTranspiration*=a; fluxEvaporation*=a;
            transpirationNight*=a; evaporationNight*=a; evapoTranspirationNight*=a;
            evaporationBareSoil*=a; evaporationOpenWater*=a; evaporationUnderCanopy*=a;
            soilEvaporationRaw*=a; soilCondensationPotential*=a;
        }
    }

    private static final class TileOverride{
        final double laiScale,leafResistanceMultiplier,minimumStomatalResistance,nightStomatalFactor,leafCharacteristicLength;final boolean snowSensitive;final byte kind;
        /** Per-PFT Jarvis stress parameters {alpha,theta,VPD0,T0,Tl,Th}; NaN = use the global scalar. */
        final double[] jarvis;
        TileOverride(double lai,double multiplier,double rs,double night,double leafLength,boolean snowSensitive,byte kind){
            this(lai,multiplier,rs,night,leafLength,snowSensitive,kind,PftTileGrid.noJarvis());
        }
        TileOverride(double lai,double multiplier,double rs,double night,double leafLength,boolean snowSensitive,byte kind,double[] jarvis){
            this.laiScale=lai;this.leafResistanceMultiplier=multiplier;
            this.minimumStomatalResistance=rs;this.nightStomatalFactor=night;
            this.leafCharacteristicLength=leafLength;this.snowSensitive=snowSensitive;this.kind=kind;
            this.jarvis=(jarvis!=null&&jarvis.length==PftTileGrid.JARVIS_COLUMNS.length)?jarvis:PftTileGrid.noJarvis();
        }
    }

    private enum OutputSpec{
        LATENT_SUN("latent_heat_flux_sunlit","outLatentHeatSun","W m-2","latent heat flux from sunlit canopy",false),
        LATENT_SHADE("latent_heat_flux_shaded","outLatentHeatShade","W m-2","latent heat flux from shaded canopy",false),
        ET("evapotranspiration","outEvapoTranspiration","mm time-1","evapotranspiration",true),
        FLUX_T("transpiration_flux","outFluxTranspiration","W m-2","transpiration flux",false),
        T("transpiration","outTranspiration","mm time-1","transpiration",true),
        FLUX_ET("evapotranspiration_flux","outFluxEvapoTranspiration","W m-2","evapotranspiration flux",false),
        FLUX_E("evaporation_flux","outFluxEvaporation","W m-2","evaporation flux",false),
        E("evaporation","outEvaporation","mm time-1","evaporation",true),
        SENSIBLE_SUN("sensible_heat_flux_sunlit","outSensibleHeat","W m-2","sensible heat flux from sunlit canopy",false),
        SENSIBLE_SHADE("sensible_heat_flux_shaded","outSensibleHeatShade","W m-2","sensible heat flux from shaded canopy",false),
        LEAF_T_SUN("leaf_temperature_sunlit","outLeafTemperature","K","sunlit leaf temperature",false),
        LEAF_T_SHADE("leaf_temperature_shaded","outLeafTemperatureShade","K","shaded leaf temperature",false),
        RADIATION_SUN("absorbed_shortwave_radiation_sunlit","outRadiation","W m-2","shortwave radiation absorbed by sunlit canopy",false),
        RADIATION_SHADE("absorbed_shortwave_radiation_shaded","outRadiationShade","W m-2","shortwave radiation absorbed by shaded canopy",false),
        RADIATION_SOIL("soil_surface_shortwave_radiation","outRadiationSoil","W m-2","incident solar radiation at soil",false),
        CANOPY("sunlit_canopy_fraction","outCanopy","1","sunlit canopy fraction",false),
        VPD("vapour_pressure_deficit","outVapourPressureDeficit","kPa","vapour pressure deficit",false),
        RADIATION_STRESS_SUN("radiation_stress_sunlit","radiation_stress_sunlit","1","sunlit radiation stress coefficient",false),
        RADIATION_STRESS_SHADE("radiation_stress_shaded","radiation_stress_shaded","1","shaded radiation stress coefficient",false),
        VPD_STRESS("vpd_stress_coefficient","vpd_stress_coefficient","1","vapour-pressure stress coefficient",false),
        STRESS_SUN("stress_sun","stress_sun","1","sunlit canopy stress",false),
        STRESS_SHADE("stress_shade","stress_shade","1","shaded canopy stress",false),
        WATER_STRESS("water_stress_coefficient","water_stress_coefficient","1","FAO water stress coefficient",false),
        TEMPERATURE_STRESS("temperature_stress_coefficient","temperature_stress_coefficient","1","temperature stress coefficient",false),
        EVAP_WATER_STRESS("evaporation_water_stress_coefficient","evaporation_water_stress_coefficient","1","soil evaporation water stress",false),
        ENERGY_RESIDUAL_SUN("energy_balance_residual_sunlit","energy_balance_residual_sunlit","W m-2","linearised leaf energy-balance residual for sunlit canopy",false),
        ENERGY_RESIDUAL_SHADE("energy_balance_residual_shaded","energy_balance_residual_shaded","W m-2","linearised leaf energy-balance residual for shaded canopy",false),
        NIGHT_ET("evapotranspiration_night","evapotranspiration_night","mm time-1","night evapotranspiration",true),
        NIGHT_T("transpiration_night","transpiration_night","mm time-1","night transpiration",true),
        NIGHT_E("evaporation_night","evaporation_night","mm time-1","night evaporation",true),
        BARE_E("evaporation_bare_soil","evaporation_bare_soil","mm time-1","bare-soil evaporation contribution",true),
        WATER_E("evaporation_open_water","evaporation_open_water","mm time-1","open-water evaporation contribution",true),
        CANOPY_E("evaporation_under_canopy","evaporation_under_canopy","mm time-1","under-canopy evaporation contribution",true),
        SOIL_E_RAW("soil_evaporation_pm_raw","soil_evaporation_pm_raw","mm time-1","signed raw Penman-Monteith soil-water flux; negative is condensation potential",true),
        SOIL_CONDENSATION("soil_condensation_potential","soil_condensation_potential","mm time-1","positive magnitude of negative raw Penman-Monteith soil-water flux",true),
        SOIL_RN("soil_net_radiation","soil_net_radiation","W m-2","solved soil net radiation",false),
        SOIL_H("soil_sensible_heat_flux","soil_sensible_heat_flux","W m-2","solved soil sensible heat flux",false),
        SOIL_TS("soil_surface_temperature","soil_surface_temperature","K","solved soil surface temperature",false),
        SOIL_RESIDUAL("soil_energy_balance_residual","soil_energy_balance_residual","W m-2","soil energy-balance residual",false),
        SOIL_MELT_ENERGY("soil_melt_energy","soil_melt_energy","W m-2","melting-point surplus at the snow-covered surface, zero unless the snow-surface diagnostic fired",false),
        SOIL_MELT_WATER("soil_melt_water_equivalent","soil_melt_water_equivalent","mm","water equivalent of the melting-point surplus, diagnostic only",true),
        SOIL_G("ground_heat_flux","ground_heat_flux","W m-2","ground heat flux used in the surface balance and subtracted in the system residual, positive downward",false),
        SOIL_DT("soil_surface_minus_reference_temperature","soil_surface_minus_reference_temperature","K","solved surface temperature minus the soil temperature at the conduction reference depth; missing unless the conductive option is on",false),
        SOIL_CS("soil_ground_conductance","soil_ground_conductance","W m-2 K-1","conduction coefficient K/L; missing unless the conductive option is on",false),
        SOIL_SH("soil_surface_heat_storage_flux","soil_surface_heat_storage_flux","W m-2","heat stored in the prognostic surface layer, positive when it warms; NOT part of the ground heat flux; missing unless the prognostic surface temperature is on",false),
        SOIL_TSPREV("soil_surface_temperature_previous","soil_surface_temperature_previous","K","surface temperature carried in from the previous step; missing on a cold start or when the option is off",false),
        SNOW_TS("snow_surface_temperature","snow_surface_temperature","K","snow-surface temperature; THIS is the temperature the surface energy balance was solved for wherever it is present, and soil_surface_temperature is then the snow base; missing where the snow branch is inactive",false),
        SNOW_GPACK("snow_pack_heat_flux","snow_pack_heat_flux","W m-2","heat flux through the snowpack, positive downward; an INTERNAL flux equal to ground_heat_flux + soil_surface_heat_storage_flux, so it must not be subtracted again when reconstructing the system budget; missing where the snow branch is inactive",false),
        SNOW_R("snow_thermal_resistance","snow_thermal_resistance","m2 K W-1","snowpack thermal resistance actually used; its presence IS the diagnostic snow mask for the cell-hour",false),
        SNOW_LE("snow_latent_heat_flux","snow_latent_heat_flux","W m-2","latent heat flux at the snow surface, reported separately because it shares the single soil latent slot of the system budget and would otherwise be indistinguishable from soil evaporation; missing where the snow branch is inactive",false),
        CONVECTIVE_COEFF("convective_transfer_coefficient","convective_transfer_coefficient","W m-2 K-1","PFT-weighted leaf convective transfer coefficient",false),
        SENSIBLE_COEFF("sensible_heat_transfer_coefficient","sensible_heat_transfer_coefficient","W m-2 K-1","PFT-weighted leaf sensible-heat transfer coefficient",false),
        LATENT_COEFF("latent_heat_transfer_coefficient","latent_heat_transfer_coefficient","W m-2 Pa-1","PFT-weighted leaf latent-heat transfer coefficient",false),
        NET_LW_SUN("net_longwave_flux_sunlit","net_longwave_flux_sunlit","W m-2","PFT-weighted sunlit net longwave loss",false),
        NET_LW_SHADE("net_longwave_flux_shaded","net_longwave_flux_shaded","W m-2","PFT-weighted shaded net longwave loss",false),
        NET_SW_SYSTEM("net_shortwave_radiation_system","net_shortwave_radiation_system","W m-2","system net shortwave reconstructed from solved canopy and soil streams",false),
        OUT_SW_SYSTEM("outgoing_shortwave_radiation_system","outgoing_shortwave_radiation_system","W m-2","system outgoing shortwave reconstructed from incoming minus solved net shortwave",false),
        NET_LW_SYSTEM("net_longwave_radiation_system","net_longwave_radiation_system","W m-2","system net longwave reconstructed from solved canopy and soil streams",false),
        OUT_LW_SYSTEM("outgoing_longwave_radiation_system","outgoing_longwave_radiation_system","W m-2","system outgoing longwave reconstructed from incoming minus system net longwave",false),
        NET_RN_SYSTEM("net_radiation_system","net_radiation_system","W m-2","system net radiation reconstructed from solved component streams",false),
        SYSTEM_ENERGY_RESIDUAL("system_energy_balance_residual","system_energy_balance_residual","W m-2","system Rn - G - H - LE - surface storage residual reconstructed from solved component streams",false),
        LEAF_VPD_SUN("leaf_vapour_pressure_deficit_sunlit","leaf_vapour_pressure_deficit_sunlit","Pa","PFT-weighted sunlit leaf-to-air vapour-pressure difference",false),
        LEAF_VPD_SHADE("leaf_vapour_pressure_deficit_shaded","leaf_vapour_pressure_deficit_shaded","Pa","PFT-weighted shaded leaf-to-air vapour-pressure difference",false),
        SNOW_STORE("snow_heat_storage_flux","snow_heat_storage_flux","W m-2","heat stored in the snowpack, positive when the pack warms; missing without the layered pack",false),
        SNOW_GBASE("snow_base_heat_flux","snow_base_heat_flux","W m-2","flux out of the base of the snowpack into the soil surface; missing without the layered pack",false),
        SNOW_NLAYER("snow_layer_count","snow_layer_count","1","layers used by the snowpack solve; missing without the layered pack",false),
        SNOW_NSUB("snow_sub_steps","snow_sub_steps","1","sub-steps the snowpack solve used inside the model step; missing without the layered pack",false),
        SNOW_ENTHALPY("snow_heat_content","snow_heat_content","J m-2","heat content of the snowpack at the end of the step; missing without the layered pack",false),
        SURF_RA("surface_aerodynamic_resistance","surface_aerodynamic_resistance","s m-1","aerodynamic resistance used by the soil or snow surface energy balance, whichever law produced it",false),
        SURF_Z0M("surface_roughness_momentum","surface_roughness_momentum","m","momentum roughness length of the surface; missing on the legacy 208/u path, which has none",false),
        SURF_Z0H("surface_roughness_heat","surface_roughness_heat","m","thermal roughness length from CLM eq. (5.79) after Zilitinkevich (1970); missing on the legacy path",false),
        SURF_USTAR("surface_friction_velocity","surface_friction_velocity","m s-1","neutral friction velocity; missing on the legacy path",false),
        AERO_REGIME("aerodynamic_regime","aerodynamic_regime","1","which law produced the resistance: 0 legacy 208/u, 1 exposed bare ground, 2 exposed snow. PFT-weighted, so a fractional value means a mixed cell",false),
        SOIL_RSS("soil_surface_resistance","soil_surface_resistance","s m-1","Sellers (1992) soil surface resistance exp(8.206 - 4.255 theta/theta_s) actually used; missing where the law is off or replaced by the CLM efficiency",false),
        SOIL_RSUP("soil_supply_resistance","soil_supply_resistance","s m-1","extra resistance the supply limitation imposed at the converged surface temperature, max(r_beta, r_mass); missing with the option off",false),
        SOIL_BETA("soil_supply_beta","soil_supply_beta","1","CLM 4.5 eq. (5.76) soil evaporation efficiency; exactly one in the accepted configuration, where the supply limitation is the mass bound alone",false),
        SOIL_SE("soil_supply_storage","soil_supply_storage","mm","water the evaporating surface layer holds, theta L1 with theta capped at saturation; diagnosed from the prescribed moisture, not integrated",false),
        SOIL_MASSLIM("soil_supply_mass_limited","soil_supply_mass_limited","1","whether the hard mass bound governed the flux. PFT-weighted, so a fractional value means only some tiles were bound",false),
        SURF_RA_NEUTRAL("surface_aerodynamic_resistance_neutral","surface_aerodynamic_resistance_neutral","s m-1","neutral-stratification aerodynamic resistance before the Louis (1979) correction; equals surface_aerodynamic_resistance when stability_correction is off",false),
        SURF_RIB("surface_bulk_richardson","surface_bulk_richardson","1","bulk Richardson number g z (Ta - Ts)/(Ta u^2) at the solved surface temperature, positive stable; missing where the stability correction did not act",false),
        SURF_FSTAB("surface_stability_factor","surface_stability_factor","1","Louis (1979) factor F at the solved surface temperature, r_a = r_a,neutral / F; missing where the correction did not act",false),
        SNOW_SUBL_MM("snow_sublimation_mm","snow_sublimation_mm","mm","snow-branch latent flux as water per step, positive sublimation, negative deposition; diagnostic; missing off the snow branch",true),
        WIND_IN_CANOPY("wind_speed_in_canopy","wind_speed_in_canopy","m s-1","PFT-weighted wind speed in canopy",false);
        final String variable,originalName,units,longName;final boolean sum;
        OutputSpec(String variable,String originalName,String units,String longName,boolean sum){
            this.variable=variable;this.originalName=originalName;this.units=units;this.longName=longName;this.sum=sum;
        }
        double value(Result r){switch(this){
            case LATENT_SUN:return r.latentHeatSun;case LATENT_SHADE:return r.latentHeatShade;
            case ET:return r.evapoTranspiration;case FLUX_T:return r.fluxTranspiration;case T:return r.transpiration;
            case FLUX_ET:return r.fluxEvapoTranspiration;case FLUX_E:return r.fluxEvaporation;case E:return r.evaporation;
            case SENSIBLE_SUN:return r.sensibleHeatSun;case SENSIBLE_SHADE:return r.sensibleHeatShade;
            case LEAF_T_SUN:return r.leafTemperatureSun;case LEAF_T_SHADE:return r.leafTemperatureShade;
            case RADIATION_SUN:return r.radiationSun;case RADIATION_SHADE:return r.radiationShade;
            case RADIATION_SOIL:return r.radiationSoil;case CANOPY:return r.canopySun;case VPD:return r.vapourPressureDeficit;
            case RADIATION_STRESS_SUN:return r.radiationStressSun;case RADIATION_STRESS_SHADE:return r.radiationStressShade;
            case VPD_STRESS:return r.vpdStress;
            case STRESS_SUN:return r.stressSun;case STRESS_SHADE:return r.stressShade;case WATER_STRESS:return r.waterStress;
            case TEMPERATURE_STRESS:return r.temperatureStress;case EVAP_WATER_STRESS:return r.evaporationWaterStress;
            case ENERGY_RESIDUAL_SUN:return r.energyResidualSun;case ENERGY_RESIDUAL_SHADE:return r.energyResidualShade;
            case NIGHT_ET:return r.evapoTranspirationNight;case NIGHT_T:return r.transpirationNight;
            case NIGHT_E:return r.evaporationNight;case BARE_E:return r.evaporationBareSoil;
            case WATER_E:return r.evaporationOpenWater;case CANOPY_E:return r.evaporationUnderCanopy;
            case SOIL_E_RAW:return r.soilEvaporationRaw;case SOIL_CONDENSATION:return r.soilCondensationPotential;
            case SOIL_RN:return r.soilNetRadiation;case SOIL_H:return r.soilSensibleHeat;
            case SOIL_TS:return r.soilTemperature;case SOIL_RESIDUAL:return r.soilEnergyResidual;
            case SOIL_MELT_ENERGY:return r.soilMeltEnergy;case SOIL_MELT_WATER:return r.soilMeltWater;
            case SOIL_G:return r.soilStorageFlux;
            case SOIL_DT:return r.soilSurfaceMinusReference;
            case SOIL_CS:return r.soilGroundConductance;
            case SOIL_SH:return r.soilSurfaceHeatStorage;
            case SOIL_TSPREV:return r.soilSurfaceTemperaturePrevious;
            case SNOW_TS:return r.snowSurfaceTemperature;
            case SNOW_GPACK:return r.snowPackHeatFlux;
            case SNOW_R:return r.snowThermalResistanceUsed;
            case SNOW_LE:return r.snowLatentHeatFlux;
            case SNOW_STORE:return r.snowStorageFlux;
            case SNOW_GBASE:return r.snowBaseHeatFlux;
            case SNOW_NLAYER:return r.snowLayerCount;
            case SNOW_NSUB:return r.snowSubSteps;
            case SNOW_ENTHALPY:return r.snowEnthalpy;
            case SURF_RA:return r.surfaceAerodynamicResistance;
            case SURF_Z0M:return r.surfaceRoughnessMomentum;
            case SURF_Z0H:return r.surfaceRoughnessHeat;
            case SURF_USTAR:return r.surfaceFrictionVelocity;
            case AERO_REGIME:return r.aerodynamicRegime;
            case SOIL_RSS:return r.soilSurfaceResistance;
            case SOIL_RSUP:return r.soilSupplyResistance;
            case SOIL_BETA:return r.soilSupplyBeta;
            case SOIL_SE:return r.soilSupplyStorage;
            case SOIL_MASSLIM:return r.soilSupplyMassLimited;
            case SURF_RA_NEUTRAL:return r.surfaceAerodynamicResistanceNeutral;
            case SURF_RIB:return r.surfaceBulkRichardson;
            case SURF_FSTAB:return r.surfaceStabilityFactor;
            case SNOW_SUBL_MM:return r.snowSublimationMm;
            case CONVECTIVE_COEFF:return r.convectiveTransferCoefficient;
            case SENSIBLE_COEFF:return r.sensibleHeatTransferCoefficient;
            case LATENT_COEFF:return r.latentHeatTransferCoefficient;
            case NET_LW_SUN:return r.netLongwaveSun;case NET_LW_SHADE:return r.netLongwaveShade;
            case NET_SW_SYSTEM:return r.netShortwave;case OUT_SW_SYSTEM:return r.outgoingShortwave;
            case NET_LW_SYSTEM:return r.netLongwave;case OUT_LW_SYSTEM:return r.outgoingLongwave;
            case NET_RN_SYSTEM:return r.netRadiation;case SYSTEM_ENERGY_RESIDUAL:return r.systemEnergyResidual;
            case LEAF_VPD_SUN:return r.leafVpdSun;case LEAF_VPD_SHADE:return r.leafVpdShade;
            case WIND_IN_CANOPY:return r.windInCanopy;
            default:throw new AssertionError();}}
        static List<OutputSpec> select(String profile,String custom){
            Set<OutputSpec> out=new LinkedHashSet<OutputSpec>();String p=profile==null?"all":profile.trim().toLowerCase();
            if("custom".equals(p)){
                if(custom==null||custom.trim().isEmpty())throw new IllegalArgumentException("custom output profile requires outputVariables");
                for(String name:custom.split(",")){OutputSpec found=null;for(OutputSpec s:values())if(s.variable.equals(name.trim())||s.originalName.equals(name.trim()))found=s;
                    if(found==null)throw new IllegalArgumentException("Unknown output variable: "+name);out.add(found);}
            }else if("minimal".equals(p)){out.add(ET);out.add(T);out.add(E);
            }else if("standard".equals(p)){out.addAll(Arrays.asList(values()).subList(0,17));
            }else if("all".equals(p)){out.addAll(Arrays.asList(values()));
            }else throw new IllegalArgumentException("outputProfile must be minimal, standard, all, or custom");
            return new ArrayList<OutputSpec>(out);
        }
    }

    public static final class Args {
        String input;
        String output;
        String timeDimension = "time";
        String cellDimension = "cell";
        final Map<String,String> inputFiles = new LinkedHashMap<String,String>();
        final Map<String,String> inputVariables = new LinkedHashMap<String,String>();
        final Map<String,String[]> inputCoordinateVariables = new LinkedHashMap<String,String[]>();
        final Map<String,String> inputStartTimes = new LinkedHashMap<String,String>();
        Integer year;
        DateTime startDate;
        int timeStepMinutes = 1440;
        int cellBlock = 512;
        String outputInterval = "hourly";
        String outputProfile = "all";
        String outputVariables = "";
        boolean useFractionalPft = false;
        String landCoverRaster;
        String pftTileLibrary;
        String pftParameterLibrary;
        String activePftClasses = "all";
        String pftFractionCache;
        String pftCellOverrideFile = "";
        String pftCellIdVariable = "cell_id";
        String pftXVariable = "x_epsg3035";
        String pftYVariable = "y_epsg3035";
        boolean pftCacheReadOnly = false;
        boolean validateOnly = false;
        String typeOfCanopy = "multilayer";
        String rootType = "rootGrowth";
        String canopyHeightType = "canopyHeightGrowth";
        double rootDepth = -0.75;
        double canopyHeight = 0.12;
        double defaultNetRadiation = 200.0;
        boolean quietModelOutput = true;
        final Map<String, InputOverride> inputOverrides = new HashMap<>();

        boolean useRadiationStress = false;
        boolean useTemperatureStress = false;
        boolean useVdpStress = false;
        boolean useWaterStress = false;
        boolean usePerCellSoilWaterLimits = false;
        double alpha = 0.005;
        double theta = 0.85;
        double vpd0 = 5.0;
        double t0 = 20.0;
        double tl = -5.0;
        double th = 45.0;
        double waterWiltingPoint = 0.17;
        double waterFieldCapacity = 0.30;
        double evaporationDepth = 0.20;
        double depletionFraction = 0.35;
        double cropCoefficient = 0.95;
        boolean cropCoefficientIndependentOfWaterStress = false;
        double defaultStress = 1.0;
		boolean suppressNightTranspiration = false;
		double nightTranspirationStress = 0.0;
		boolean neutralizeRadiationStressAtNight = false;
        double leafResistanceMultiplier = 1.0;
        boolean usePerCellLeafResistance = true;
        double soilEvaporationResistanceMultiplier = 1.0;
        double underCanopySoilWindFactor = Double.NaN;
        /** Sealed urban tile (2026-11-20): surface-water store capacity (mm), momentum roughness (m),
         *  paved-layer thermal conductivity (W m-1 K-1). Used only where the library has an 'urban' class. */
        double urbanStoreCapacityMm = 0.5, urbanRoughnessM = 0.5, urbanThermalConductivity = 1.1;
        boolean useSellersSoilResistance = false;
        // Nighttime stomatal-conductance factor (0,1) applied to vegetated tiles
        // only, on stomatal conductance only. 1.0 (default) disables it. Night is
        // flagged per-timestep when SWdown <= nightShortwaveThreshold.
        double nightStomatalFactor = 1.0;
        double nightShortwaveThreshold = 5.0;
        // LAI sensitivity: scales the per-timestep leaf area index for every
        // tile by this factor (1.0 = disabled). Water / bare-soil / other
        // non-vegetated tiles carry LAI = 0, so the scaling is a no-op there
        // and is therefore vegetated-only by construction.
        double laiMultiplier = 1.0;
        double lowSunSineThreshold = 0.0;
        // Clock of the input dates for solar-noon placement; dates here are always UTC,
        // so 0.0 is correct. 1.0 reproduces the historical CET placement (sun 1 h late).
        double solarClockUtcOffsetHours = 0.0;
        // Physical ceiling on the implied beam-normal irradiance, W m-2.
        // NaN (default) disables the beam-geometry consistency correction.
        double maxBeamNormalIrradiance = Double.NaN;
        // Buoyancy-driven convection for the leaf sensible-heat exchange.
        // False (default) reproduces the forced-convection-only path.
        boolean freeConvectionSensibleHeat = false;
        boolean canopyAerodynamicResistance = false;
        boolean freeConvectionSoilSensibleHeat = false;
        boolean openWaterSkinAtAirTemperature = false;
        /*
         * Snow-surface energy diagnostic.  Holds the solved surface at 0 C when the
         * forcing snow water equivalent is at or above snowSurfaceThresholdMm and the
         * free solve wanted a warmer surface, and reports the surplus as an explicit
         * melt term that enters the system budget.  Diagnostic only: no snow store is
         * decremented and the canopy branch is untouched.  Default off.
         */
        boolean snowSurfaceEnergyDiagnostic = false;
        double snowSurfaceThresholdMm = 20.0;
        /*
         * Experiment 3A: a non-capacitive snow surface over a pure pack resistance, with
         * the Commit 3 soil thermal state as the pack base.  Default false, so every
         * historical run reproduces bit for bit.  No snow heat-capacity state is created
         * here - that is Experiment 3B and is deliberately absent.
         */
        boolean snowSurfaceBranch = false;
        boolean snowSurfaceBranchStrict = true;
        double snowEmissivity = 0.99;
        boolean snowMeltSurfaceLiquid = false;
        boolean snowHeatStorage = false;
        double snowSpecificHeat = 2100.0;
        boolean roughnessAerodynamicResistance = false;
        boolean supplyLimitedSoilEvaporation = false;
        boolean supplyBetaReplacesSellers = false;
        boolean allowStackedSupplyLimitation = false;
        double surfaceEvaporativeLayerThickness = 0.0175;
        double groundRoughnessMomentumSoil = 0.01;
        double groundRoughnessMomentumSnow = 0.0024;
        double vonKarmanConstant = 0.41;
        /** Commit 8: Louis (1979) stability correction of the exposed-surface resistance. */
        boolean stabilityCorrection = false;
        double stabilityRichardsonCap = 0.2;
        boolean stabilityStableSideOnly = false;
        boolean freeConvectionOneSided = false;
        /*
         * Height at which the forcing wind speed is defined, in metres.  NaN (the
         * default) means the forcing is already the 2 m equivalent the wind-profile
         * relation expects and nothing is converted, which is the historical behaviour.
         * Set it to 10.0 for an ERA5 / ERA5-Land u10,v10 wind.  Do not set it when
         * substituting the tower wind overrides - those are already converted.
         */
        double windReferenceHeightM = Double.NaN;
        /** See Parameters.soilResistanceAtReferenceWind. Default off. */
        boolean soilResistanceAtReferenceWind = false;
        /** See Parameters.conductiveGroundHeatFlux. Default off. */
        boolean conductiveGroundHeatFlux = false;
        /** See Parameters.conductiveGroundHeatFluxStrict. Default ON: refuse an incomplete cell. */
        boolean conductiveGroundHeatFluxStrict = true;
        /** Give the soil surface a heat capacity and integrate its temperature in time. */
        boolean prognosticSurfaceTemperature = false;
        /** Effective lumped thermal-layer thickness, m; required when the option is on. */
        double surfaceThermalLayerThickness = Double.NaN;
        /** Surface temperature state read at the start and written at the end of the run. */
        String surfaceStateIn = "";
        String surfaceStateOut = "";
        /** Declare that this run legitimately starts without a surface state. */
        boolean surfaceTemperatureColdStart = false;
        /** See Parameters.consistentCanopySoilLongwave. Default off. */
        boolean consistentCanopySoilLongwave = false;
        /*
         * Formerly read from the environment variables PROSPERO_USE_NONLINEAR_LEAF_ENERGY_BALANCE,
         * PROSPERO_USE_CANOPY_LONGWAVE_ATTENUATION and PROSPERO_LONGWAVE_EXTINCTION_COEFFICIENT
         * inside the per-cell-hour loop (until 2026-09-22).  They are ordinary command-line
         * options now, so the configuration a run used is entirely in its argument list.  The
         * defaults reproduce the legacy behaviour (both off, k_lw = 1.0) and the environment
         * variables are NO LONGER READ.
         */
        boolean useNonlinearLeafEnergyBalance = false;
        boolean useCanopyLongwaveAttenuation = false;
        double longwaveExtinctionCoefficient = 1.0;
        /** Commit 9: Jarvis stress on the stomatal conductance alone (see Parameters). */
        boolean stressOnStomatalConductance = false;
        double cuticularStressFloor = 0.0;
        // Evaluate the Jarvis temperature factor at the leaf temperature.
        boolean stomatalTemperatureAtLeafTemperature = false;
        // Under-canopy radiation attenuation (lever A): overrides the
        // Beer-Lambert diffuse extinction coefficient k_d on the Parameters
        // singleton that RadiationMethod reads. A larger k_d attenuates more
        // short-wave before it reaches the soil surface under vegetation, so
        // under-canopy soil evaporation falls; bare-soil (LAI=0) is a no-op
        // because exp(-k_d*0)=1, and canopy-absorbed radiation / transpiration
        // are affected only indirectly through the sun-shade partition. NaN
        // (default) leaves the Parameters value (0.719) untouched.
        double diffuseExtinctionCoefficient = Double.NaN;
		String sellersResistanceCoupling = "replacement";
        boolean frostGateSoilEvaporation = false;
        boolean frostGatePreSolve = false;
        boolean useSnowGate = false;
        // NaN = the gate is unconditional on air temperature (historical).
        double snowGateMaxAirTemperatureC = Double.NaN;
        // false = the gate zeroes the canopy latent fluxes AFTER the leaf energy
        // balance is solved (historical, and the source of the canopy residual);
        // true = it removes the latent pathway BEFORE the solve.
        boolean snowGatePreSolve = false;
        boolean allowSoilCondensation = false;
        boolean useObservedAlbedo = false;
        double snowGateThresholdMm = 5.0;
        boolean useSoilEnergyBalance = false;
        /*
         * Prognostic root-zone water balance. Default off, so an unchanged command line reproduces
         * the prescribed-soil-moisture behaviour exactly. When on, `precipitation` becomes a
         * required dynamic input and the value read from `soil_moisture` is used only to initialise
         * cells that have no carry-over state.
         */
        boolean usePrognosticSoilWater = false;
        String prognosticStateIn = "";
        String prognosticStateOut = "";
        double prognosticDrainageTauHours = 72.0;
        double prognosticMeltTauHours = 24.0;
        double prognosticSnowThresholdMm = 5.0;
        double prognosticResidualFraction = 0.5;
        // Empty = the reservoir tracks the dynamic root depth (original behaviour).
        String prognosticReservoirDepthFile = "";
        String urbanHoldoutAlphaFile = "";
        boolean urbanZeroTileFallback = false;

        ProsperoPMStressFactorSolverMain newStressSolver(
                double rootDepth, double fieldCapacity, double wiltingPoint) {
            ProsperoPMStressFactorSolverMain stress = new ProsperoPMStressFactorSolverMain();
            stress.useRadiationStress = useRadiationStress;
            stress.useTemperatureStress = useTemperatureStress;
            stress.useVDPStress = useVdpStress;
            stress.useWaterStress = useWaterStress;
            stress.defaultStress = defaultStress;
			stress.suppressNightTranspiration = suppressNightTranspiration;
			stress.nightTranspirationStress = nightTranspirationStress;
			stress.neutralizeRadiationStressAtNight = neutralizeRadiationStressAtNight;
			stress.nightShortwaveThreshold = nightShortwaveThreshold;
            stress.alpha = alpha;
            stress.theta = theta;
            stress.VPD0 = vpd0;
            stress.T0 = t0;
            stress.Tl = tl;
            stress.Th = th;
            stress.waterWiltingPoint = wiltingPoint;
            stress.waterFieldCapacity = fieldCapacity;
            stress.rootsDepth = Math.abs(rootDepth);
            stress.evaporationDepth = evaporationDepth;
            stress.depletionFraction = depletionFraction;
            stress.cropCoefficient = cropCoefficient;
            stress.cropCoefficientIndependentOfWaterStress = cropCoefficientIndependentOfWaterStress;
            return stress;
        }

        boolean useDynamicRootDepth() {
            return "rootGrowth".equals(rootType);
        }

        boolean useDynamicCanopyHeight() {
            return "canopyHeightGrowth".equals(canopyHeightType);
        }

        boolean isDynamicInput(String name) {
            return inputOverride(name).mode == InputMode.DYNAMIC;
        }

        double inputValue(String name, DynamicBlock block, int t, int c) {
            InputOverride override = inputOverride(name);
            if (override.mode == InputMode.FIXED) {
                return override.value;
            }
            if (override.mode == InputMode.MISSING) {
                return FILL;
            }
            return block.getOrDefault(name, t, c, FILL);
        }

        private InputOverride inputOverride(String name) {
            InputOverride override = inputOverrides.get(name);
            if (override != null) {
                return override;
            }
            if ("root_depth".equals(name) && !useDynamicRootDepth()) {
                return InputOverride.fixed(rootDepth);
            }
            if ("canopy_height".equals(name) && !useDynamicCanopyHeight()) {
                return InputOverride.fixed(canopyHeight);
            }
            return InputOverride.dynamic();
        }

        /**
         * Options that describe ONE RUN rather than the model configuration.  They are
         * never written by --dump-config and a configuration file that contains them is
         * refused, so a configuration file can be shared between months, arms and the
         * OMS batch components without carrying a stale path.
         */
        static final Set<String> PER_RUN_KEYS = new LinkedHashSet<>(Arrays.asList(
                "--input", "--output", "--year", "--start-date", "--input-files",
                "--input-start-times", "--surface-state-in", "--surface-state-out",
                "--prognostic-state-in", "--prognostic-state-out", "--config", "--dump-config"));

        /** The configuration file this run was built from, and its text, for the output attributes. */
        String configFile = null, configText = null, configSha256 = null;

        static Args parse(String[] rawArgs) {
            Args args = new Args();
            TrackedValues values = keyValues(rawArgs);
            /*
             * --config <file>: model configuration as `key = value` lines (keys with or
             * without the leading --, # comments, blank lines).  Command-line options WIN
             * over the file, so a file can hold the accepted configuration and a run can
             * still override one option deliberately.  The file's text and SHA-256 are
             * written into the output, so a result file names the exact configuration
             * text it was produced from.  --dump-config <file> writes every configuration
             * option that THIS invocation supplied (defaults are not expanded, so loading
             * the dump reproduces this invocation exactly, with the same defaults filling
             * the rest) and is the way to turn a wrapper's flag list into a file.
             */
            if (values.containsKey("--config")) {
                final String file = values.get("--config");
                final Map<String, String> fromFile = readConfigFile(file);
                for (Map.Entry<String, String> e : fromFile.entrySet())
                    if (!values.containsKey(e.getKey())) values.put(e.getKey(), e.getValue());
                values.consulted.clear();
                values.consulted.add("--config");
                args.configFile = file;
                try {
                    final byte[] bytes = Files.readAllBytes(Paths.get(file));
                    args.configText = new String(bytes, StandardCharsets.UTF_8);
                    args.configSha256 = sha256Hex(bytes);
                } catch (java.io.IOException ex) {
                    throw new IllegalArgumentException("cannot read --config " + file + ": " + ex.getMessage());
                }
            }
            if (values.containsKey("--dump-config")) {
                dumpConfig(values, values.get("--dump-config"));
            }
            args.input = required(values, "--input");
            args.output = required(values, "--output");
            args.timeDimension = values.getOrDefault("--time-dimension", args.timeDimension);
            args.cellDimension = values.getOrDefault("--cell-dimension", args.cellDimension);
            parseStringMap(values.get("--input-files"), args.inputFiles);
            parseStringMap(values.get("--input-variables"), args.inputVariables);
            parseCoordinateMap(values.get("--input-coordinate-variables"), args.inputCoordinateVariables);
            parseStringMap(values.get("--input-start-times"), args.inputStartTimes);
            args.year = values.containsKey("--year") ? Integer.parseInt(values.get("--year")) : null;
            args.startDate = values.containsKey("--start-date") ? parseStartDate(values.get("--start-date")) : null;
            args.timeStepMinutes = intValue(values, "--time-step-minutes", args.timeStepMinutes);
            args.cellBlock = intValue(values, "--cell-block", args.cellBlock);
            args.outputInterval=values.getOrDefault("--output-interval",args.outputInterval).trim().toLowerCase();
            if(!"hourly".equals(args.outputInterval)&&!"daily".equals(args.outputInterval))
                throw new IllegalArgumentException("--output-interval must be hourly or daily");
            args.outputProfile=values.getOrDefault("--output-profile",args.outputProfile);
            args.outputVariables=values.getOrDefault("--output-variables",args.outputVariables);
            args.useFractionalPft=boolValue(values,"--use-fractional-pft",args.useFractionalPft);
            args.landCoverRaster=values.get("--land-cover-raster");
            args.pftTileLibrary=values.get("--pft-tile-library");
            args.pftParameterLibrary=values.get("--pft-parameter-library");
            args.activePftClasses=values.getOrDefault("--active-pft-classes",args.activePftClasses);
            args.pftFractionCache=values.get("--pft-fraction-cache");
            args.pftCellOverrideFile=values.getOrDefault("--pft-cell-override-file",args.pftCellOverrideFile);
            args.pftCellIdVariable=values.getOrDefault("--pft-cell-id-variable",args.pftCellIdVariable);
            args.pftXVariable=values.getOrDefault("--pft-x-variable",args.pftXVariable);
            args.pftYVariable=values.getOrDefault("--pft-y-variable",args.pftYVariable);
            args.pftCacheReadOnly=boolValue(values,"--pft-cache-read-only",args.pftCacheReadOnly);
            args.validateOnly=boolValue(values,"--validate-only",args.validateOnly);
            if(args.useFractionalPft){
                if(blank(args.landCoverRaster)||blank(args.pftTileLibrary)||blank(args.pftParameterLibrary))
                    throw new IllegalArgumentException("fractional PFT requires land-cover-raster, pft-tile-library, and pft-parameter-library");
            }
            args.typeOfCanopy = values.getOrDefault("--type-of-canopy", args.typeOfCanopy);
            args.rootType = values.getOrDefault("--root-type", args.rootType);
            args.canopyHeightType = values.getOrDefault("--canopy-height-type", args.canopyHeightType);
            args.rootDepth = doubleValue(values, "--root-depth", args.rootDepth);
            args.canopyHeight = doubleValue(values, "--canopy-height", args.canopyHeight);
            args.defaultNetRadiation = doubleValue(values, "--default-net-radiation", args.defaultNetRadiation);
            parseFixedInputs(values.get("--fixed-inputs"), args.inputOverrides);
            parseMissingInputs(values.get("--missing-inputs"), args.inputOverrides);
            args.quietModelOutput = boolValue(values, "--quiet-model-output", args.quietModelOutput);
            args.useRadiationStress = boolValue(values, "--use-radiation-stress", args.useRadiationStress);
            args.useTemperatureStress = boolValue(values, "--use-temperature-stress", args.useTemperatureStress);
            args.useVdpStress = boolValue(values, "--use-vpd-stress", args.useVdpStress);
            args.useWaterStress = boolValue(values, "--use-water-stress", args.useWaterStress);
            args.usePrognosticSoilWater = boolValue(values, "--use-prognostic-soil-water",
                    args.usePrognosticSoilWater);
            args.prognosticStateIn = values.getOrDefault("--prognostic-state-in",
                    args.prognosticStateIn).trim();
            args.prognosticStateOut = values.getOrDefault("--prognostic-state-out",
                    args.prognosticStateOut).trim();
            args.prognosticDrainageTauHours = doubleValue(values, "--prognostic-drainage-tau",
                    args.prognosticDrainageTauHours);
            args.prognosticMeltTauHours = doubleValue(values, "--prognostic-melt-tau",
                    args.prognosticMeltTauHours);
            args.prognosticSnowThresholdMm = doubleValue(values, "--prognostic-snow-threshold",
                    args.prognosticSnowThresholdMm);
            args.prognosticResidualFraction = doubleValue(values, "--prognostic-residual-fraction",
                    args.prognosticResidualFraction);
            args.prognosticReservoirDepthFile = values.getOrDefault(
                    "--prognostic-reservoir-depth-file", args.prognosticReservoirDepthFile).trim();
            if (args.usePrognosticSoilWater && !args.useWaterStress) {
                throw new IllegalArgumentException(
                        "--use-prognostic-soil-water requires --use-water-stress true; without the "
                        + "stress the prognostic reservoir has no effect on evapotranspiration");
            }
            args.usePerCellSoilWaterLimits = boolValue(values,
                    "--use-per-cell-soil-water-limits", args.usePerCellSoilWaterLimits);
            args.alpha = doubleValue(values, "--alpha", args.alpha);
            args.theta = doubleValue(values, "--theta", args.theta);
            args.vpd0 = doubleValue(values, "--vpd0", args.vpd0);
            args.lowSunSineThreshold = doubleValue(values, "--low-sun-sine-threshold", args.lowSunSineThreshold);
            args.solarClockUtcOffsetHours = doubleValue(values, "--solar-clock-utc-offset-hours", args.solarClockUtcOffsetHours);
            args.maxBeamNormalIrradiance = doubleValue(values, "--max-beam-normal-irradiance", args.maxBeamNormalIrradiance);
            args.freeConvectionSensibleHeat = boolValue(values, "--free-convection-sensible-heat", args.freeConvectionSensibleHeat);
            args.canopyAerodynamicResistance = boolValue(values, "--canopy-aerodynamic-resistance", args.canopyAerodynamicResistance);
            args.freeConvectionSoilSensibleHeat = boolValue(values, "--free-convection-soil-sensible-heat", args.freeConvectionSoilSensibleHeat);
            args.openWaterSkinAtAirTemperature = boolValue(values, "--open-water-skin-at-air-temperature", args.openWaterSkinAtAirTemperature);
            args.snowSurfaceEnergyDiagnostic = boolValue(values, "--snow-surface-energy-diagnostic", args.snowSurfaceEnergyDiagnostic);
            args.snowSurfaceBranch = boolValue(values, "--snow-surface-branch", args.snowSurfaceBranch);
            args.snowSurfaceBranchStrict = boolValue(values, "--snow-surface-branch-strict", args.snowSurfaceBranchStrict);
            args.snowEmissivity = doubleValue(values, "--snow-emissivity", args.snowEmissivity);
            args.snowMeltSurfaceLiquid = boolValue(values, "--snow-melt-surface-liquid", args.snowMeltSurfaceLiquid);
            args.snowHeatStorage = boolValue(values, "--snow-heat-storage", args.snowHeatStorage);
            args.snowSpecificHeat = doubleValue(values, "--snow-specific-heat", args.snowSpecificHeat);
            args.roughnessAerodynamicResistance = boolValue(values,
                    "--roughness-aerodynamic-resistance", args.roughnessAerodynamicResistance);
            args.supplyLimitedSoilEvaporation = boolValue(values,
                    "--supply-limited-soil-evaporation", args.supplyLimitedSoilEvaporation);
            args.supplyBetaReplacesSellers = boolValue(values,
                    "--supply-beta-replaces-sellers", args.supplyBetaReplacesSellers);
            args.allowStackedSupplyLimitation = boolValue(values,
                    "--allow-stacked-supply-limitation", args.allowStackedSupplyLimitation);
            args.surfaceEvaporativeLayerThickness = doubleValue(values,
                    "--surface-evaporative-layer-thickness", args.surfaceEvaporativeLayerThickness);
            args.groundRoughnessMomentumSoil = doubleValue(values,
                    "--ground-roughness-soil", args.groundRoughnessMomentumSoil);
            args.groundRoughnessMomentumSnow = doubleValue(values,
                    "--ground-roughness-snow", args.groundRoughnessMomentumSnow);
            args.vonKarmanConstant = doubleValue(values, "--von-karman", args.vonKarmanConstant);
            args.stabilityCorrection = boolValue(values, "--stability-correction", args.stabilityCorrection);
            args.stabilityRichardsonCap = doubleValue(values, "--stability-richardson-cap", args.stabilityRichardsonCap);
            args.stabilityStableSideOnly = boolValue(values, "--stability-stable-side-only", args.stabilityStableSideOnly);
            args.freeConvectionOneSided = boolValue(values, "--free-convection-one-sided", args.freeConvectionOneSided);
            if (args.stabilityCorrection && !args.roughnessAerodynamicResistance)
                throw new IllegalArgumentException("--stability-correction needs --roughness-aerodynamic-resistance: "
                        + "the correction is defined on the similarity-theory resistance, not on the FAO 208/u one");
            if (args.stabilityCorrection && !(args.stabilityRichardsonCap > 0.0 && args.stabilityRichardsonCap <= 0.2))
                throw new IllegalArgumentException("--stability-richardson-cap must lie in (0, 0.2] so the surface "
                        + "energy balance stays monotonic in the surface temperature; got " + args.stabilityRichardsonCap);
            args.snowSurfaceThresholdMm = doubleValue(values, "--snow-surface-threshold-mm", args.snowSurfaceThresholdMm);
            args.windReferenceHeightM = doubleValue(values, "--wind-reference-height-m", args.windReferenceHeightM);
            args.soilResistanceAtReferenceWind = boolValue(values, "--soil-resistance-at-reference-wind", args.soilResistanceAtReferenceWind);
            args.conductiveGroundHeatFlux = boolValue(values, "--conductive-ground-heat-flux", args.conductiveGroundHeatFlux);
            args.conductiveGroundHeatFluxStrict = boolValue(values, "--conductive-ground-heat-flux-strict", args.conductiveGroundHeatFluxStrict);
            args.prognosticSurfaceTemperature = boolValue(values, "--prognostic-surface-temperature", args.prognosticSurfaceTemperature);
            args.surfaceThermalLayerThickness = doubleValue(values, "--surface-thermal-layer-thickness", args.surfaceThermalLayerThickness);
            args.surfaceStateIn = values.getOrDefault("--surface-state-in", args.surfaceStateIn).trim();
            args.surfaceStateOut = values.getOrDefault("--surface-state-out", args.surfaceStateOut).trim();
            args.surfaceTemperatureColdStart = boolValue(values, "--surface-temperature-cold-start", args.surfaceTemperatureColdStart);
            if (args.supplyLimitedSoilEvaporation && args.usePrognosticSoilWater) {
                throw new IllegalArgumentException("--supply-limited-soil-evaporation with "
                        + "--use-prognostic-soil-water would double-count the soil water on TWO "
                        + "channels at once: the recharge, because the root-zone reservoir takes "
                        + "the whole of the precipitation that the surface layer would also take, "
                        + "and the withdrawal, because PrognosticSoilWater removes the FULL "
                        + "evapotranspiration including the soil evaporation now charged against "
                        + "the surface layer. Writing the cascade - precipitation to the surface "
                        + "layer, its overflow to the root zone, and the root zone's uptake "
                        + "excluding soil evaporation - is future work, and until it exists this "
                        + "combination is refused rather than silently run.");
            }
            if (args.allowStackedSupplyLimitation && !args.supplyLimitedSoilEvaporation) {
                throw new IllegalArgumentException("--allow-stacked-supply-limitation without "
                        + "--supply-limited-soil-evaporation has no effect and almost certainly "
                        + "means the run was configured by hand and the master switch was missed.");
            }
            if (args.supplyBetaReplacesSellers && args.allowStackedSupplyLimitation) {
                throw new IllegalArgumentException("--supply-beta-replaces-sellers and "
                        + "--allow-stacked-supply-limitation are the two mutually exclusive "
                        + "answers to the same question: whether the CLM efficiency stands in "
                        + "place of the Sellers resistance (arm 5A) or on top of it (arm 5C). "
                        + "Asking for both leaves the arm undefined.");
            }
            if (args.snowHeatStorage && !args.snowSurfaceBranch) {
                throw new IllegalArgumentException("--snow-heat-storage needs --snow-surface-branch: "
                        + "the layered pack replaces the pure resistance of Experiment 3A, it does "
                        + "not create a snow branch of its own.");
            }
            if (args.snowHeatStorage && args.surfaceStateOut.trim().isEmpty()) {
                throw new IllegalArgumentException("--snow-heat-storage without --surface-state-out "
                        + "would throw the pack profile away at the end of the month. The pack's "
                        + "thermal time constant is about fifty days, so a run that cold-starts "
                        + "the profile every month measures the spin-up and not the physics.");
            }
            if (args.roughnessAerodynamicResistance
                    && !(args.groundRoughnessMomentumSoil > 0.0
                            && args.groundRoughnessMomentumSnow > 0.0
                            && args.vonKarmanConstant > 0.0)) {
                throw new IllegalArgumentException("--roughness-aerodynamic-resistance needs "
                        + "positive roughness lengths and a positive von Karman constant; got "
                        + "soil=" + args.groundRoughnessMomentumSoil
                        + ", snow=" + args.groundRoughnessMomentumSnow
                        + ", k=" + args.vonKarmanConstant);
            }
            if (args.roughnessAerodynamicResistance
                    && !Double.isFinite(args.windReferenceHeightM)) {
                throw new IllegalArgumentException("--roughness-aerodynamic-resistance needs "
                        + "--wind-reference-height-m: the resistance is evaluated at the wind's "
                        + "own measurement height, and guessing it would reintroduce exactly the "
                        + "reference-height error this option removes.");
            }
            if (args.snowHeatStorage && !(args.snowSpecificHeat >= 0.0)) {
                throw new IllegalArgumentException("--snow-specific-heat must be zero or positive; "
                        + "zero is the Experiment 3A limit and is allowed deliberately.");
            }
            if (args.snowSurfaceBranch && !args.conductiveGroundHeatFlux) {
                throw new IllegalArgumentException("--snow-surface-branch requires "
                        + "--conductive-ground-heat-flux: the pack resistance is in series with "
                        + "the soil conduction, and a resistance in series with a PRESCRIBED "
                        + "ground heat flux is not a formulation.");
            }
            if (args.snowSurfaceBranch
                    && !(args.snowEmissivity >= 0.8 && args.snowEmissivity <= 1.0)) {
                throw new IllegalArgumentException("--snow-emissivity must lie in [0.8, 1.0]; "
                        + "the solver clamps to that interval and a value outside it would be "
                        + "silently altered.");
            }
            if (args.prognosticSurfaceTemperature
                    && !(args.surfaceThermalLayerThickness > 0.0)) {
                throw new IllegalArgumentException("--prognostic-surface-temperature requires "
                        + "--surface-thermal-layer-thickness in metres; there is deliberately no "
                        + "default, so that the thickness is always a declared choice.");
            }
            args.consistentCanopySoilLongwave = boolValue(values, "--consistent-canopy-soil-longwave", args.consistentCanopySoilLongwave);
            args.cuticularStressFloor = doubleValue(values, "--cuticular-stress-floor", args.cuticularStressFloor);
            args.stomatalTemperatureAtLeafTemperature = boolValue(values, "--stomatal-temperature-at-leaf-temperature", args.stomatalTemperatureAtLeafTemperature);
            args.t0 = doubleValue(values, "--t0", args.t0);
            args.tl = doubleValue(values, "--tl", args.tl);
            args.th = doubleValue(values, "--th", args.th);
            args.waterWiltingPoint = doubleValue(values, "--water-wilting-point", args.waterWiltingPoint);
            args.waterFieldCapacity = doubleValue(values, "--water-field-capacity", args.waterFieldCapacity);
            args.evaporationDepth = doubleValue(values, "--evaporation-depth", args.evaporationDepth);
            args.depletionFraction = doubleValue(values, "--depletion-fraction", args.depletionFraction);
            args.cropCoefficient = doubleValue(values, "--crop-coefficient", args.cropCoefficient);
            args.cropCoefficientIndependentOfWaterStress = boolValue(values,
                    "--crop-coefficient-independent-of-water-stress",
                    args.cropCoefficientIndependentOfWaterStress);
            args.defaultStress = doubleValue(values, "--default-stress", args.defaultStress);
			args.suppressNightTranspiration = boolValue(values, "--suppress-night-transpiration", args.suppressNightTranspiration);
			args.nightTranspirationStress = doubleValue(values, "--night-transpiration-stress", args.nightTranspirationStress);
			args.neutralizeRadiationStressAtNight = boolValue(values, "--neutralize-radiation-stress-at-night", args.neutralizeRadiationStressAtNight);
            args.leafResistanceMultiplier = doubleValue(values, "--leaf-resistance-multiplier", args.leafResistanceMultiplier);
            args.usePerCellLeafResistance = boolValue(values,
                    "--use-per-cell-leaf-resistance", args.usePerCellLeafResistance);
            args.soilEvaporationResistanceMultiplier = doubleValue(values, "--soil-evaporation-resistance-multiplier", args.soilEvaporationResistanceMultiplier);
            args.underCanopySoilWindFactor = doubleValue(values, "--under-canopy-soil-wind-factor", args.underCanopySoilWindFactor);
            args.urbanStoreCapacityMm = doubleValue(values, "--urban-store-capacity-mm", args.urbanStoreCapacityMm);
            args.urbanRoughnessM = doubleValue(values, "--urban-roughness-m", args.urbanRoughnessM);
            args.urbanThermalConductivity = doubleValue(values, "--urban-thermal-conductivity", args.urbanThermalConductivity);
            args.useSellersSoilResistance = boolValue(values, "--use-sellers-soil-resistance", args.useSellersSoilResistance);
            args.nightStomatalFactor = doubleValue(values, "--night-stomatal-factor", args.nightStomatalFactor);
            args.nightShortwaveThreshold = doubleValue(values, "--night-shortwave-threshold", args.nightShortwaveThreshold);
            args.laiMultiplier = doubleValue(values, "--lai-multiplier", args.laiMultiplier);
            args.diffuseExtinctionCoefficient = doubleValue(values, "--diffuse-extinction-coefficient", args.diffuseExtinctionCoefficient);
			args.sellersResistanceCoupling = values.getOrDefault("--sellers-resistance-coupling", args.sellersResistanceCoupling).trim().toLowerCase();
			if (!"replacement".equals(args.sellersResistanceCoupling) && !"additive".equals(args.sellersResistanceCoupling)) {
				throw new IllegalArgumentException("--sellers-resistance-coupling must be replacement or additive");
			}
            args.frostGateSoilEvaporation = boolValue(values, "--frost-gate-soil-evaporation", args.frostGateSoilEvaporation);
            args.frostGatePreSolve = boolValue(values, "--frost-gate-pre-solve", args.frostGatePreSolve);
            args.useSnowGate = boolValue(values, "--use-snow-gate", args.useSnowGate);
            args.snowGateMaxAirTemperatureC = doubleValue(values, "--snow-gate-max-air-temperature-c", args.snowGateMaxAirTemperatureC);
            args.snowGatePreSolve = boolValue(values, "--snow-gate-pre-solve", args.snowGatePreSolve);
            args.allowSoilCondensation = boolValue(values, "--allow-soil-condensation", args.allowSoilCondensation);
            args.useObservedAlbedo = boolValue(values, "--use-observed-albedo", args.useObservedAlbedo);
            args.snowGateThresholdMm = doubleValue(values, "--snow-gate-threshold-mm", args.snowGateThresholdMm);
            args.useSoilEnergyBalance = boolValue(values, "--use-soil-energy-balance", args.useSoilEnergyBalance);
            args.urbanHoldoutAlphaFile = values.getOrDefault("--urban-holdout-alpha-file", args.urbanHoldoutAlphaFile).trim();
            args.urbanZeroTileFallback = boolValue(values, "--urban-zero-tile-fallback", args.urbanZeroTileFallback);
            args.useNonlinearLeafEnergyBalance = boolValue(values, "--use-nonlinear-leaf-energy-balance", args.useNonlinearLeafEnergyBalance);
            args.useCanopyLongwaveAttenuation = boolValue(values, "--use-canopy-longwave-attenuation", args.useCanopyLongwaveAttenuation);
            args.longwaveExtinctionCoefficient = doubleValue(values, "--longwave-extinction-coefficient", args.longwaveExtinctionCoefficient);
            args.stressOnStomatalConductance = boolValue(values, "--stress-on-stomatal-conductance", args.stressOnStomatalConductance);
            if (args.stressOnStomatalConductance && !args.useNonlinearLeafEnergyBalance)
                throw new IllegalArgumentException("--stress-on-stomatal-conductance is implemented in the nonlinear leaf "
                        + "energy balance only; pass --use-nonlinear-leaf-energy-balance true");
            values.rejectUnconsumed();
            return args;
        }

        private static boolean blank(String value){return value==null||value.trim().isEmpty();}

        private static void parseStringMap(String value, Map<String,String> out) {
            if (blank(value)) return;
            for (String token : value.split(";")) {
                String item = token.trim();
                if (item.isEmpty()) continue;
                String[] parts = item.split("=", 2);
                if (parts.length != 2 || blank(parts[0]) || blank(parts[1])) {
                    throw new IllegalArgumentException("Input mapping must be logical=value: " + item);
                }
                out.put(canonicalLogicalName(parts[0]), parts[1].trim());
            }
        }

        private static void parseCoordinateMap(String value, Map<String,String[]> out) {
            if (blank(value)) return;
            for (String token : value.split(";")) {
                String[] parts=token.trim().split("=",2);
                if(parts.length!=2)throw new IllegalArgumentException("Coordinate mapping must be logical=x,y,time: "+token);
                String[] names=parts[1].split(",",-1);
                if(names.length!=3)throw new IllegalArgumentException("Coordinate mapping needs exactly x,y,time: "+token);
                for(int i=0;i<names.length;i++)names[i]=names[i].trim();
                out.put(canonicalLogicalName(parts[0]),names);
            }
        }

        private static String canonicalLogicalName(String name) {
            String key = name.trim().toLowerCase().replace('-', '_');
            if ("lat".equals(key) || "lat_wgs84".equals(key)) return "latitude";
            if ("lon".equals(key) || "lon_wgs84".equals(key)) return "longitude";
            if ("elevation_m".equals(key) || "dem".equals(key)) return "elevation";
            if ("time".equals(key) || "cell_id".equals(key)
                    || "latitude".equals(key) || "longitude".equals(key)
                    || "elevation".equals(key)
                    || "leaf_resistance_multiplier".equals(key)
                    || "minimum_stomatal_resistance".equals(key)
                    || key.startsWith("soil_")) return key;
            return canonicalInputName(key);
        }

        /**
         * Argument map that remembers every key the parser CONSULTED.  Until 2026-09-22 an
         * option the parser never asked for was silently ignored, so a misspelled physics
         * switch ran the legacy physics under the new configuration's name with no warning.
         * Now any supplied key that parse() never looked up is an error, and the message
         * names the nearest known key.  Known keys are, by construction, exactly the ones
         * the parser reads - there is no second list to keep in step.
         */
        static final class TrackedValues extends HashMap<String, String> {
            private static final long serialVersionUID = 1L;
            final Set<String> consulted = new LinkedHashSet<>();
            @Override public String get(Object key) { consulted.add(String.valueOf(key)); return super.get(key); }
            @Override public String getOrDefault(Object key, String dflt) { consulted.add(String.valueOf(key)); return super.getOrDefault(key, dflt); }
            @Override public boolean containsKey(Object key) { consulted.add(String.valueOf(key)); return super.containsKey(key); }
            void rejectUnconsumed() {
                List<String> unknown = new ArrayList<>();
                for (String k : new java.util.TreeSet<>(keySet())) if (!consulted.contains(k)) unknown.add(k);
                if (unknown.isEmpty()) return;
                StringBuilder sb = new StringBuilder("Unknown command-line option(s): ");
                for (String k : unknown) {
                    String best = null; int bestD = Integer.MAX_VALUE;
                    for (String c : consulted) { int d = editDistance(k, c); if (d < bestD) { bestD = d; best = c; } }
                    sb.append(k);
                    if (best != null && bestD <= Math.max(3, k.length() / 3)) sb.append(" (did you mean ").append(best).append("?)");
                    sb.append("; ");
                }
                sb.append("the runner refuses to run with options it does not understand, because an ignored "
                        + "physics switch would silently run a different model under this configuration's name.");
                throw new IllegalArgumentException(sb.toString());
            }
            private static int editDistance(String a, String b) {
                int[] prev = new int[b.length() + 1], cur = new int[b.length() + 1];
                for (int j = 0; j <= b.length(); j++) prev[j] = j;
                for (int i = 1; i <= a.length(); i++) {
                    cur[0] = i;
                    for (int j = 1; j <= b.length(); j++)
                        cur[j] = Math.min(Math.min(cur[j - 1] + 1, prev[j] + 1), prev[j - 1] + (a.charAt(i - 1) == b.charAt(j - 1) ? 0 : 1));
                    int[] t = prev; prev = cur; cur = t;
                }
                return prev[b.length()];
            }
        }

        static Map<String, String> readConfigFile(String file) {
            final Map<String, String> out = new LinkedHashMap<>();
            final List<String> lines;
            try { lines = Files.readAllLines(Paths.get(file), StandardCharsets.UTF_8); }
            catch (java.io.IOException ex) { throw new IllegalArgumentException("cannot read --config " + file + ": " + ex.getMessage()); }
            int n = 0;
            for (String raw : lines) {
                n++;
                String line = raw.trim();
                if (line.isEmpty() || line.startsWith("#")) continue;
                final int eq = line.indexOf('=');
                if (eq < 1) throw new IllegalArgumentException(file + ":" + n + ": expected `key = value`, got: " + raw);
                String key = line.substring(0, eq).trim();
                String value = line.substring(eq + 1).trim();
                if (!key.startsWith("--")) key = "--" + key;
                if (PER_RUN_KEYS.contains(key))
                    throw new IllegalArgumentException(file + ":" + n + ": " + key + " describes one run, not the "
                            + "model configuration, and is not allowed in a configuration file");
                if (out.containsKey(key)) throw new IllegalArgumentException(file + ":" + n + ": duplicate key " + key);
                out.put(key, value);
            }
            return out;
        }

        static void dumpConfig(Map<String, String> values, String file) {
            final StringBuilder sb = new StringBuilder();
            sb.append("# Prospero/GEOET model configuration, written by --dump-config on ")
              .append(java.time.ZonedDateTime.now(java.time.ZoneOffset.UTC).toString()).append("\n");
            sb.append("# Every configuration option this invocation supplied; per-run options (")
              .append(String.join(", ", PER_RUN_KEYS)).append(") are excluded.\n");
            sb.append("# Load with --config <this file>; command-line options override it.\n\n");
            for (String k : new java.util.TreeSet<>(values.keySet())) {
                if (PER_RUN_KEYS.contains(k)) continue;
                sb.append(k.substring(2)).append(" = ").append(values.get(k)).append("\n");
            }
            try {
                final Path path = Paths.get(file);
                if (path.getParent() != null) Files.createDirectories(path.getParent());
                Files.write(path, sb.toString().getBytes(StandardCharsets.UTF_8));
            } catch (java.io.IOException ex) { throw new IllegalArgumentException("cannot write --dump-config " + file + ": " + ex.getMessage()); }
        }

        static String sha256Hex(byte[] bytes) {
            try {
                final byte[] d = java.security.MessageDigest.getInstance("SHA-256").digest(bytes);
                final StringBuilder sb = new StringBuilder();
                for (byte b : d) sb.append(String.format("%02x", b));
                return sb.toString();
            } catch (java.security.NoSuchAlgorithmException e) { throw new IllegalStateException(e); }
        }

        private static TrackedValues keyValues(String[] rawArgs) {
            TrackedValues out = new TrackedValues();
            List<String> args = new ArrayList<>(Arrays.asList(rawArgs));
            for (int i = 0; i < args.size(); i++) {
                String key = args.get(i);
                if (!key.startsWith("--")) {
                    throw new IllegalArgumentException("Unexpected argument: " + key);
                }
                if (i + 1 >= args.size() || args.get(i + 1).startsWith("--")) {
                    out.put(key, "true");
                } else {
                    out.put(key, args.get(++i));
                }
            }
            return out;
        }

        private static String required(Map<String, String> values, String key) {
            if (!values.containsKey(key)) {
                throw new IllegalArgumentException("Missing argument: " + key);
            }
            return values.get(key);
        }

        private static int intValue(Map<String, String> values, String key, int defaultValue) {
            return values.containsKey(key) ? Integer.parseInt(values.get(key)) : defaultValue;
        }

        private static double doubleValue(Map<String, String> values, String key, double defaultValue) {
            return values.containsKey(key) ? Double.parseDouble(values.get(key)) : defaultValue;
        }

        private static boolean boolValue(Map<String, String> values, String key, boolean defaultValue) {
            if (!values.containsKey(key)) return defaultValue;
            final String v = values.get(key).trim().toLowerCase(Locale.ROOT);
            // Boolean.parseBoolean read every non-"true" string, including typos such as
            // "ture" or "yes", as false without complaint.  Only the two literals are accepted.
            if ("true".equals(v)) return true;
            if ("false".equals(v)) return false;
            throw new IllegalArgumentException(key + " must be true or false, got '" + values.get(key) + "'");
        }

        private static void parseFixedInputs(String value, Map<String, InputOverride> out) {
            if (value == null || value.trim().isEmpty()) {
                return;
            }
            for (String token : value.split(",")) {
                String item = token.trim();
                if (item.isEmpty()) {
                    continue;
                }
                String[] parts = item.split("=", 2);
                if (parts.length != 2) {
                    throw new IllegalArgumentException("--fixed-inputs item must be name=value: " + item);
                }
                out.put(canonicalInputName(parts[0]), InputOverride.fixed(Double.parseDouble(parts[1])));
            }
        }

        private static void parseMissingInputs(String value, Map<String, InputOverride> out) {
            if (value == null || value.trim().isEmpty()) {
                return;
            }
            for (String token : value.split(",")) {
                String item = token.trim();
                if (!item.isEmpty()) {
                    out.put(canonicalInputName(item), InputOverride.missing());
                }
            }
        }

        private static String canonicalInputName(String name) {
            String key = name.trim().toLowerCase().replace("-", "_");
            switch (key) {
                case "temp":
                case "temperature":
                case "air_temp":
                case "airt":
                    return "air_temperature";
                case "wind":
                case "wind_speed":
                    return "wind_velocity";
                case "rh":
                case "humidity":
                    return "relative_humidity";
                case "sw_direct":
                case "shortwave_direct":
                    return "shortwave_direct_radiation";
                case "sw_diffuse":
                case "shortwave_diffuse":
                    return "shortwave_diffuse_radiation";
                case "lw":
                case "longwave":
                    return "longwave_radiation";
                case "rn":
                case "net":
                    return "net_radiation";
                case "lai":
                    return "leaf_area_index";
                case "pressure":
                    return "atmospheric_pressure";
                case "soil_flux":
                case "g":
                    return "soil_heat_flux";
                case "root":
                    return "root_depth";
                case "canopy":
                    return "canopy_height";
                default:
                    for (String inputName : INPUT_NAMES) {
                        if (inputName.equals(key)) {
                            return key;
                        }
                    }
                    throw new IllegalArgumentException("Unknown input name: " + name);
            }
        }

        private static DateTime parseStartDate(String value) {
            String normalized = value.trim().replace('T', ' ');
            if (normalized.length() == 10) {
                normalized = normalized + " 00:00";
            }
            if (normalized.length() == 16) {
                normalized = normalized + ":00";
            }
            LocalDateTime local = LocalDateTime.parse(normalized.replace(' ', 'T'));
            return local.toDateTime(DateTimeZone.UTC);
        }
    }

    private enum InputMode {
        DYNAMIC,
        FIXED,
        MISSING
    }

    private static final class InputOverride {
        final InputMode mode;
        final double value;

        private InputOverride(InputMode mode, double value) {
            this.mode = mode;
            this.value = value;
        }

        static InputOverride dynamic() {
            return new InputOverride(InputMode.DYNAMIC, Double.NaN);
        }

        static InputOverride fixed(double value) {
            return new InputOverride(InputMode.FIXED, value);
        }

        static InputOverride missing() {
            return new InputOverride(InputMode.MISSING, FILL);
        }
    }
}
