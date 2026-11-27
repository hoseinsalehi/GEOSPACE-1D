package it.geoframe.blogspot.geoet.runner;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import java.awt.Rectangle;
import java.awt.image.Raster;
import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.EOFException;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.geotools.coverage.grid.GridCoverage2D;
import org.geotools.coverage.grid.GridEnvelope2D;
import org.geotools.coverage.grid.GridGeometry2D;
import org.geotools.gce.geotiff.GeoTiffReader;
import org.geotools.geometry.Envelope2D;

/**
 * Java-only fractional-PFT lookup for the model grid.
 *
 * <p>This is the native replacement for prepare_pft_tile_inputs.py. It reads
 * the same PFT JSON/CSV and the same projected land-cover GeoTIFF, applies the
 * same 1 km window, minimum-fraction, maximum-tile and renormalisation rules,
 * and returns compact per-cell tile definitions without writing expanded
 * intermediate NetCDF files.</p>
 */
final class PftTileGrid {

    static final byte VEG = 0;
    static final byte BARE = 1;
    static final byte WATER = 2;
    /** Sealed (impervious) urban surface: no vegetation, evaporation only from a surface-water store. */
    static final byte URBAN = 3;
    private static final int CACHE_MAGIC = 0x5046544a; // PFTJ
    private static final int CACHE_VERSION = 1;

    final PftClass[] classes;
    final CellTiles[] cells;
    final double minimumFraction;
    final int maximumActiveTiles;
    final int bareClassIndex;
    final int waterClassIndex;
    final String signature;

    private PftTileGrid(PftClass[] classes, CellTiles[] cells,
            double minimumFraction, int maximumActiveTiles,
            int bareClassIndex, int waterClassIndex, String signature) {
        this.classes = classes;
        this.cells = cells;
        this.minimumFraction = minimumFraction;
        this.maximumActiveTiles = maximumActiveTiles;
        this.bareClassIndex = bareClassIndex;
        this.waterClassIndex = waterClassIndex;
        this.signature = signature;
    }

    static PftTileGrid load(String inputNetcdf, String landCoverRaster,
            String libraryJson, String parameterCsv, String activeClassSpec,
            String cachePath) throws Exception {
        return load(inputNetcdf, landCoverRaster, libraryJson, parameterCsv,
                activeClassSpec, cachePath, "cell_id", "x_epsg3035", "y_epsg3035");
    }

    static PftTileGrid load(String inputNetcdf, String landCoverRaster,
            String libraryJson, String parameterCsv, String activeClassSpec,
            String cachePath, String cellIdVariable, String xVariable,
            String yVariable) throws Exception {
        return load(inputNetcdf,landCoverRaster,libraryJson,parameterCsv,
                activeClassSpec,cachePath,cellIdVariable,xVariable,yVariable,true,false);
    }

    static PftTileGrid load(String inputNetcdf, String landCoverRaster,
            String libraryJson, String parameterCsv, String activeClassSpec,
            String cachePath, String cellIdVariable, String xVariable,
            String yVariable, boolean allowCacheBuild) throws Exception {
        return load(inputNetcdf, landCoverRaster, libraryJson, parameterCsv,
                activeClassSpec, cachePath, cellIdVariable, xVariable, yVariable,
                allowCacheBuild, false);
    }

    static PftTileGrid load(String inputNetcdf, String landCoverRaster,
            String libraryJson, String parameterCsv, String activeClassSpec,
            String cachePath, String cellIdVariable, String xVariable,
            String yVariable, boolean allowCacheBuild, boolean urbanZeroTileFallback) throws Exception {
        Library library = readLibrary(libraryJson, parameterCsv, activeClassSpec);
        SourceGrid source = SourceGrid.read(inputNetcdf, cellIdVariable, xVariable, yVariable);
        String signature = signature(libraryJson, parameterCsv, landCoverRaster,
                activeClassSpec + "|urbanZeroTileFallback=" + urbanZeroTileFallback,
                source.cellIds, source.x, source.y);
        Path cache = blank(cachePath) ? null : Paths.get(cachePath);
        if (cache != null && Files.isRegularFile(cache)) {
            PftTileGrid hit = readCache(cache, signature, library, source.cellIds);
            if (hit != null) {
                System.out.println("PFT fraction cache hit: " + cache);
                return hit;
            }
            System.out.println("PFT fraction cache stale: " + cache);
        }
        if (!allowCacheBuild) {
            throw new IOException("PFT fraction cache is missing, stale, or corrupt in read-only worker: "
                    + cache + ". The OMS scheduler must build it before workers start.");
        }
        if (cache != null) System.out.println("PFT fraction cache rebuilding in scheduler: " + cache);

        double[][] fractions;
        if (new java.io.File(inputNetcdf).isDirectory()) {
            // csv station folder: the tiles come from its land_cover_tile_fractions.csv (pft-cell-override-file), applied
            // after this cache exactly as for a site override; the land-cover raster is not read. Placeholder = bare soil.
            fractions = new double[source.x.length][library.classes.length];
            for (double[] f : fractions) f[Math.max(0, library.bareClassIndex)] = 1.0;
        } else {
            fractions = fractions(source.x, source.y, landCoverRaster, library.codeLookup, library.classes.length);
        }
        CellTiles[] cells = selectTiles(fractions, library.minimumFraction,
                library.maximumActiveTiles, library.bareClassIndex, urbanZeroTileFallback);
        PftTileGrid result = new PftTileGrid(library.classes, cells,
                library.minimumFraction, library.maximumActiveTiles,
                library.bareClassIndex, library.waterClassIndex, signature);
        if (cache != null) {
            if (cache.getParent() != null && !Files.isDirectory(cache.getParent())) {
                Files.createDirectories(cache.getParent());
            }
            // The staging file name must be unique per writer. A fixed ".partial" name lets
            // concurrent month workers truncate and rename each other's half-written file,
            // which produces a short or interleaved cache. PID + nanoTime keeps writers apart;
            // the rename onto the final name stays atomic, so the last writer wins cleanly.
            String stamp = java.lang.management.ManagementFactory.getRuntimeMXBean().getName()
                    .replaceAll("[^A-Za-z0-9]", "_") + "_" + System.nanoTime();
            Path partial = cache.resolveSibling(cache.getFileName().toString() + "." + stamp + ".partial");
            Files.deleteIfExists(partial);
            try {
                writeCache(partial, result, source.cellIds);
                Files.move(partial, cache, java.nio.file.StandardCopyOption.REPLACE_EXISTING,
                        java.nio.file.StandardCopyOption.ATOMIC_MOVE);
            } finally {
                Files.deleteIfExists(partial);
            }
            System.out.println("PFT fraction cache ready: " + cache);
        }
        return result;
    }

    /**
     * Replaces selected model cells with explicitly documented PFT fractions.
     * This is intentionally applied after the spatial cache: a site inventory
     * must never silently change the production land-cover lookup.
     * CSV columns: source_cell,pft_name,weight (comments start with '#').
     */
    PftTileGrid withCellTileOverrides(String csvPath) throws IOException {
        if (blank(csvPath)) return this;
        Path path = Paths.get(csvPath);
        if (!Files.isReadable(path)) throw new IOException("Unreadable PFT cell override: " + path);
        Map<String, Short> byName = new HashMap<String, Short>();
        for (short i = 0; i < classes.length; i++) byName.put(classes[i].name, i);
        Map<Integer, List<Short>> pfts = new HashMap<Integer, List<Short>>();
        Map<Integer, List<Double>> weights = new HashMap<Integer, List<Double>>();
        try (java.io.BufferedReader reader = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            String line; int lineNo = 0;
            while ((line = reader.readLine()) != null) {
                lineNo++; line = line.trim();
                if (line.isEmpty() || line.startsWith("#") || line.startsWith("source_cell")) continue;
                String[] part = line.split(",", -1);
                if (part.length != 3) throw new IOException("Invalid PFT cell override at " + path + ":" + lineNo);
                int cell = Integer.parseInt(part[0].trim());
                Short pft = byName.get(part[1].trim());
                double weight = Double.parseDouble(part[2].trim());
                if (cell < 0 || cell >= cells.length || pft == null || !(weight > 0.0) || !Double.isFinite(weight))
                    throw new IOException("Invalid PFT cell override at " + path + ":" + lineNo);
                pfts.computeIfAbsent(cell, k -> new ArrayList<Short>()).add(pft);
                weights.computeIfAbsent(cell, k -> new ArrayList<Double>()).add(weight);
            }
        }
        CellTiles[] replaced = Arrays.copyOf(cells, cells.length);
        for (Map.Entry<Integer, List<Short>> entry : pfts.entrySet()) {
            int cell = entry.getKey(); List<Short> ids = entry.getValue(); List<Double> raw = weights.get(cell);
            double sum = 0.0; for (double v : raw) sum += v;
            if (!(sum > 0.0)) throw new IOException("PFT cell override weights sum to zero for source cell " + cell);
            short[] id = new short[ids.size()]; double[] w = new double[id.length];
            for (int i = 0; i < id.length; i++) { id[i] = ids.get(i); w[i] = raw.get(i) / sum; }
            replaced[cell] = new CellTiles(id, w, Arrays.copyOf(w, w.length));
        }
        return new PftTileGrid(classes, replaced, minimumFraction, maximumActiveTiles,
                bareClassIndex, waterClassIndex, signature + "|siteOverride=" + path.toAbsolutePath());
    }

    private static Library readLibrary(String jsonPath, String csvPath,
            String activeClassSpec) throws Exception {
        ObjectMapper mapper = new ObjectMapper();
        JsonNode root = mapper.readTree(Paths.get(jsonPath).toFile());
        double minimumFraction = root.path("minimum_fraction").asDouble(0.05);
        int maximumTiles = root.path("maximum_active_tiles").asInt(4);
        Map<String, Double> resistance = readResistanceCsv(csvPath);
        Map<String, Double> nightFactors = readNightStomatalFactorCsv(csvPath);
        Map<String, double[]> jarvis = readJarvisCsv(csvPath);
        Map<String, Boolean> snowSensitive = readSnowSensitivityCsv(csvPath);
        Set<String> active = new HashSet<String>();
        if (!blank(activeClassSpec)) {
            for (String item : activeClassSpec.split(",")) {
                if (!item.trim().isEmpty()) active.add(item.trim());
            }
        }
        boolean all = active.isEmpty() || active.contains("all");
        List<PftClass> classes = new ArrayList<PftClass>();
        JsonNode vegetation = root.path("classes");
        for (JsonNode item : vegetation) {
            classes.add(parseClass(item, VEG, resistance, nightFactors, snowSensitive, jarvis, active, all));
        }
        int bare = -1;
        int water = -1;
        if (root.has("bare_soil")) {
            bare = classes.size();
            classes.add(parseNonVegetated(root.path("bare_soil"), BARE));
        }
        if (root.has("water")) {
            water = classes.size();
            classes.add(parseNonVegetated(root.path("water"), WATER));
        }
        if (root.has("urban")) {
            // Impervious urban tile (2026-11-20).  Its codes may be empty: the fractions of
            // a sealed surface come from an imperviousness product through the cell
            // override table, not from the land-cover classes.
            classes.add(parseNonVegetated(root.path("urban"), URBAN));
        }
        Map<Integer, Integer> lookup = new HashMap<Integer, Integer>();
        for (int i = 0; i < classes.size(); i++) {
            for (int code : classes.get(i).codes) lookup.put(code, i);
        }
        return new Library(classes.toArray(new PftClass[0]), lookup,
                minimumFraction, maximumTiles, bare, water);
    }

    private static PftClass parseClass(JsonNode node, byte kind,
            Map<String, Double> resistance, Map<String, Double> nightFactors, Map<String, Boolean> snowSensitive,
            Map<String, double[]> jarvis, Set<String> active, boolean all) {
        String name = node.path("name").asText();
        int[] codes = ints(node.path("codes"));
        double[] laiShape = doubles(node.path("lai_shape"));
        if (laiShape.length != 12) {
            throw new IllegalArgumentException("PFT " + name + " must define 12 LAI-shape values");
        }
        double rs = resistance.containsKey(name) ? resistance.get(name) : Double.NaN;
        double night = nightFactors.containsKey(name) ? nightFactors.get(name) : Double.NaN;
        if (!all && !active.contains(name)) rs = Double.NaN;
        PftClass out = new PftClass(name, codes,
                node.path("leaf_resistance_multiplier").asDouble(1.0),
                laiShape, rs, night,
                node.path("leaf_characteristic_length_m").asDouble(Double.NaN),
                Boolean.TRUE.equals(snowSensitive.get(name)), kind,
                jarvis.containsKey(name) ? jarvis.get(name) : noJarvis());
        double[] monthly = doubles(node.path("leaf_characteristic_length_monthly_m"));
        if (monthly.length == 12) out.leafLengthMonthly = monthly;
        else if (monthly.length != 0) {
            throw new IllegalArgumentException("PFT " + name
                    + " must define 12 monthly leaf characteristic lengths, or none");
        }
        return out;
    }

    private static PftClass parseNonVegetated(JsonNode node, byte kind) {
        return new PftClass(node.path("name").asText(), ints(node.path("codes")),
                1.0, new double[12], Double.NaN, Double.NaN, Double.NaN, false, kind);
    }

    /** Library column names for the Jarvis stress parameters, in canonical order. */
    static final String[] JARVIS_COLUMNS = {
        "jarvis_alpha", "jarvis_theta", "jarvis_vpd0_kpa",
        "jarvis_t0_c", "jarvis_tl_c", "jarvis_th_c"
    };

    static double[] noJarvis() {
        double[] out = new double[JARVIS_COLUMNS.length];
        java.util.Arrays.fill(out, Double.NaN);
        return out;
    }

    /**
     * Optional per-PFT Jarvis stress parameters.  Every column is independently
     * optional: a missing column, a missing row, or an unparseable cell leaves that
     * entry non-finite, and the runner then falls back to its global scalar.  This
     * is the same contract as the night-stomatal-factor column.
     */
    private static Map<String, double[]> readJarvisCsv(String path) throws IOException {
        Map<String, double[]> out = new HashMap<String, double[]>();
        if (blank(path)) return out;
        List<String> lines = Files.readAllLines(Paths.get(path), StandardCharsets.UTF_8);
        if (lines.isEmpty()) return out;
        List<String> header = csvRow(lines.get(0));
        int nameIndex = header.indexOf("pft_name");
        if (nameIndex < 0) return out;
        int[] columnIndex = new int[JARVIS_COLUMNS.length];
        boolean any = false;
        for (int c = 0; c < JARVIS_COLUMNS.length; c++) {
            columnIndex[c] = header.indexOf(JARVIS_COLUMNS[c]);
            if (columnIndex[c] >= 0) any = true;
        }
        if (!any) return out;
        for (int line = 1; line < lines.size(); line++) {
            if (lines.get(line).trim().isEmpty()) continue;
            List<String> row = csvRow(lines.get(line));
            if (row.size() <= nameIndex) continue;
            String name = row.get(nameIndex).trim();
            if (name.isEmpty()) continue;
            double[] values = noJarvis();
            for (int c = 0; c < JARVIS_COLUMNS.length; c++) {
                int index = columnIndex[c];
                if (index < 0 || row.size() <= index) continue;
                try {
                    double value = Double.parseDouble(row.get(index).trim());
                    if (Double.isFinite(value)) values[c] = value;
                } catch (RuntimeException ignored) { }
            }
            out.put(name, values);
        }
        return out;
    }

    private static Map<String, Double> readResistanceCsv(String path) throws IOException {
        Map<String, Double> out = new HashMap<String, Double>();
        if (blank(path)) return out;
        List<String> lines = Files.readAllLines(Paths.get(path), StandardCharsets.UTF_8);
        if (lines.isEmpty()) return out;
        List<String> header = csvRow(lines.get(0));
        int nameIndex = header.indexOf("pft_name");
        int valueIndex = header.indexOf("minimum_stomatal_resistance_s_m");
        if (nameIndex < 0 || valueIndex < 0) {
            throw new IllegalArgumentException("PFT CSV requires pft_name and minimum_stomatal_resistance_s_m");
        }
        for (int line = 1; line < lines.size(); line++) {
            if (lines.get(line).trim().isEmpty()) continue;
            List<String> row = csvRow(lines.get(line));
            if (row.size() <= Math.max(nameIndex, valueIndex)) continue;
            String name = row.get(nameIndex).trim();
            String raw = row.get(valueIndex).trim();
            double value = Double.NaN;
            try {
                value = Double.parseDouble(raw);
                if (!Double.isFinite(value) || value <= 0.0) value = Double.NaN;
            } catch (RuntimeException ignored) { value = Double.NaN; }
            if (!name.isEmpty()) out.put(name, value);
        }
        return out;
    }

    /** Optional PFT-specific nighttime conductance fraction; a missing column
     * deliberately preserves historical global-factor behaviour. */
    private static Map<String, Double> readNightStomatalFactorCsv(String path) throws IOException {
        Map<String, Double> out = new HashMap<String, Double>();
        if (blank(path)) return out;
        List<String> lines = Files.readAllLines(Paths.get(path), StandardCharsets.UTF_8);
        if (lines.isEmpty()) return out;
        List<String> header = csvRow(lines.get(0));
        int nameIndex = header.indexOf("pft_name");
        int valueIndex = header.indexOf("night_stomatal_factor");
        if (nameIndex < 0 || valueIndex < 0) return out;
        for (int line = 1; line < lines.size(); line++) {
            if (lines.get(line).trim().isEmpty()) continue;
            List<String> row = csvRow(lines.get(line));
            if (row.size() <= Math.max(nameIndex, valueIndex)) continue;
            String name = row.get(nameIndex).trim();
            try {
                double value = Double.parseDouble(row.get(valueIndex).trim());
                if (!name.isEmpty() && Double.isFinite(value) && value > 0.0 && value < 1.0) out.put(name, value);
            } catch (RuntimeException ignored) { }
        }
        return out;
    }

    /** Per-PFT snow eligibility from the parameter library, never a station rule. */
    private static Map<String, Boolean> readSnowSensitivityCsv(String path) throws IOException {
        Map<String, Boolean> out = new HashMap<String, Boolean>();
        if (blank(path)) return out;
        List<String> lines = Files.readAllLines(Paths.get(path), StandardCharsets.UTF_8);
        if (lines.isEmpty()) return out;
        List<String> header = csvRow(lines.get(0));
        int nameIndex = header.indexOf("pft_name"), valueIndex = header.indexOf("snow_sensitive_flag");
        if (nameIndex < 0 || valueIndex < 0) return out;
        for (int line = 1; line < lines.size(); line++) {
            List<String> row = csvRow(lines.get(line));
            if (row.size() <= Math.max(nameIndex, valueIndex)) continue;
            String name = row.get(nameIndex).trim(), raw = row.get(valueIndex).trim();
            if (!name.isEmpty()) out.put(name, "1".equals(raw) || "true".equalsIgnoreCase(raw));
        }
        return out;
    }

    private static List<String> csvRow(String line) {
        List<String> out = new ArrayList<String>();
        StringBuilder value = new StringBuilder();
        boolean quote = false;
        for (int i = 0; i < line.length(); i++) {
            char c = line.charAt(i);
            if (c == '"') {
                if (quote && i + 1 < line.length() && line.charAt(i + 1) == '"') {
                    value.append('"'); i++;
                } else quote = !quote;
            } else if (c == ',' && !quote) {
                out.add(value.toString()); value.setLength(0);
            } else value.append(c);
        }
        out.add(value.toString());
        return out;
    }

    private static double[][] fractions(double[] x, double[] y, String rasterPath,
            Map<Integer, Integer> lookup, int classCount) throws Exception {
        GeoTiffReader reader = new GeoTiffReader(Paths.get(rasterPath).toFile());
        GridCoverage2D coverage = null;
        try {
            coverage = reader.read(null);
            GridGeometry2D geometry = coverage.getGridGeometry();
            Raster raster = coverage.getRenderedImage().getData();
            Rectangle rasterBounds = raster.getBounds();
            double[] noData = coverage.getSampleDimension(0).getNoDataValues();
            double[][] result = new double[x.length][classCount];
            for (int cell = 0; cell < x.length; cell++) {
                Envelope2D bounds = new Envelope2D(
                        coverage.getCoordinateReferenceSystem2D(),
                        x[cell] - 500.0, y[cell] - 500.0, 1000.0, 1000.0);
                GridEnvelope2D window = geometry.worldToGrid(bounds);
                Rectangle clipped = window.intersection(rasterBounds);
                int valid = 0;
                if (!clipped.isEmpty()) {
                    for (int py = clipped.y; py < clipped.y + clipped.height; py++) {
                        for (int px = clipped.x; px < clipped.x + clipped.width; px++) {
                            double sample = raster.getSampleDouble(px, py, 0);
                            if (isNoData(sample, noData)) continue;
                            valid++;
                            Integer pft = lookup.get((int) Math.round(sample));
                            if (pft != null) result[cell][pft] += 1.0;
                        }
                    }
                }
                if (valid > 0) {
                    for (int pft = 0; pft < classCount; pft++) result[cell][pft] /= valid;
                }
                if ((cell + 1) % 10000 == 0) {
                    System.out.printf(Locale.ROOT, "PFT fractions: %,d / %,d cells%n", cell + 1, x.length);
                }
            }
            return result;
        } finally {
            if (coverage != null) coverage.dispose(true);
            reader.dispose();
        }
    }

    private static boolean isNoData(double value, double[] noData) {
        if (!Double.isFinite(value)) return true;
        if (noData != null) for (double missing : noData) {
            if (Double.doubleToLongBits(value) == Double.doubleToLongBits(missing)) return true;
        }
        return false;
    }

    private static CellTiles[] selectTiles(double[][] fractions, double minimum, int maximum,
            int bareClassIndex, boolean urbanZeroTileFallback) {
        CellTiles[] out = new CellTiles[fractions.length];
        for (int cell = 0; cell < fractions.length; cell++) {
            List<Integer> active = new ArrayList<Integer>();
            for (int pft = 0; pft < fractions[cell].length; pft++) {
                if (fractions[cell][pft] >= minimum) active.add(pft);
            }
            if (active.isEmpty()) {
                int best = -1; double value = 0.0;
                for (int pft = 0; pft < fractions[cell].length; pft++) {
                    if (fractions[cell][pft] > value) { value = fractions[cell][pft]; best = pft; }
                }
                if (best >= 0) active.add(best);
            }
            final int row = cell;
            active.sort(Comparator.comparingDouble((Integer p) -> fractions[row][p]).reversed());
            if (active.size() > maximum) active = new ArrayList<Integer>(active.subList(0, maximum));
            double total = 0.0;
            for (int pft : active) total += fractions[cell][pft];
            if (total <= 0.0) {
                if (!urbanZeroTileFallback) { out[cell] = CellTiles.EMPTY; continue; }
                if (bareClassIndex < 0) {
                    throw new IllegalStateException("urbanZeroTileFallback requires a bare_soil PFT class");
                }
                double[] original = new double[fractions[cell].length];
                System.arraycopy(fractions[cell], 0, original, 0, original.length);
                out[cell] = new CellTiles(new short[]{(short) bareClassIndex},
                        new double[]{1.0}, original);
                continue;
            }
            short[] pfts = new short[active.size()];
            double[] weights = new double[active.size()];
            double[] original = new double[fractions[cell].length];
            System.arraycopy(fractions[cell], 0, original, 0, original.length);
            for (int i = 0; i < active.size(); i++) {
                pfts[i] = active.get(i).shortValue();
                weights[i] = fractions[cell][active.get(i)] / total;
            }
            out[cell] = new CellTiles(pfts, weights, original);
        }
        return out;
    }

    /** Leaf characteristic length for a tile in a month; scalar when no monthly array. */
    double leafLength(int cell, int tile, int monthZeroBased) {
        PftClass c = classes[cells[cell].pft[tile]];
        if (c.leafLengthMonthly != null && c.leafLengthMonthly.length == 12) {
            double v = c.leafLengthMonthly[monthZeroBased];
            if (Double.isFinite(v) && v > 0.0) return v;
        }
        return c.leafCharacteristicLength;
    }

    double laiScale(int cell, int tile, int monthZeroBased) {
        CellTiles ct = cells[cell];
        double denominator = 0.0;
        // The model aggregates only the retained, renormalized tiles.  Use the
        // identical weights here; using every original fraction makes the
        // weighted tile LAI differ from the source-cell LAI after thresholding
        // or top-N selection.
        for (int i = 0; i < ct.pft.length; i++) {
            denominator += ct.weight[i] * classes[ct.pft[i]].laiShape[monthZeroBased];
        }
        if (denominator <= 0.0) return 0.0;
        return classes[ct.pft[tile]].laiShape[monthZeroBased] / denominator;
    }

    private static void writeCache(Path path, PftTileGrid grid, int[] cellIds) throws IOException {
        try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path)))) {
            out.writeInt(CACHE_MAGIC); out.writeInt(CACHE_VERSION); out.writeUTF(grid.signature);
            out.writeInt(cellIds.length); out.writeInt(grid.classes.length);
            for (int id : cellIds) out.writeInt(id);
            for (CellTiles cell : grid.cells) {
                out.writeByte(cell.pft.length);
                for (int i = 0; i < cell.pft.length; i++) { out.writeShort(cell.pft[i]); out.writeDouble(cell.weight[i]); }
                // readCache always reads grid.classes.length floats per cell, so always write
                // that many. CellTiles.EMPTY carries a zero-length originalFractions array; the
                // missing entries are padded with 0.0 (which is what an empty cell means) so the
                // record length stays fixed and the reader cannot desynchronise.
                for (int i = 0; i < grid.classes.length; i++) {
                    double fraction = i < cell.originalFractions.length ? cell.originalFractions[i] : 0.0;
                    out.writeFloat((float) fraction);
                }
            }
        }
    }

    private static PftTileGrid readCache(Path path, String signature, Library library,
            int[] expectedIds) throws IOException {
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(path)))) {
            if (in.readInt() != CACHE_MAGIC || in.readInt() != CACHE_VERSION) return null;
            if (!signature.equals(in.readUTF())) return null;
            int cells = in.readInt(), classes = in.readInt();
            if (cells != expectedIds.length || classes != library.classes.length) return null;
            for (int id : expectedIds) if (in.readInt() != id) return null;
            CellTiles[] result = new CellTiles[cells];
            for (int cell = 0; cell < cells; cell++) {
                int count = in.readUnsignedByte();
                short[] pft = new short[count]; double[] weight = new double[count];
                for (int i = 0; i < count; i++) { pft[i] = in.readShort(); weight[i] = in.readDouble(); }
                double[] original = new double[classes];
                for (int i = 0; i < classes; i++) original[i] = in.readFloat();
                result[cell] = new CellTiles(pft, weight, original);
            }
            if (in.read() != -1) return null;
            return new PftTileGrid(library.classes, result, library.minimumFraction,
                    library.maximumActiveTiles, library.bareClassIndex,
                    library.waterClassIndex, signature);
        } catch (EOFException | RuntimeException e) { return null; }
    }

    private static String signature(String json, String csv, String raster,
            String active, int[] ids, double[] x, double[] y) throws Exception {
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        updateFile(digest, Paths.get(json));
        if (!blank(csv)) updateFile(digest, Paths.get(csv));
        Path land = blank(raster) ? null : Paths.get(raster);
        if (land != null && Files.isRegularFile(land)) {
            digest.update(land.toAbsolutePath().normalize().toString().getBytes(StandardCharsets.UTF_8));
            digest.update(Long.toString(Files.size(land)).getBytes(StandardCharsets.UTF_8));
            digest.update(Long.toString(Files.getLastModifiedTime(land).toMillis()).getBytes(StandardCharsets.UTF_8));
        } else {
            digest.update("no-land-cover-raster".getBytes(StandardCharsets.UTF_8));   // csv station input: tiles from its csv
        }
        digest.update(String.valueOf(active).getBytes(StandardCharsets.UTF_8));
        for (int i = 0; i < ids.length; i++) {
            digest.update(Integer.toString(ids[i]).getBytes(StandardCharsets.UTF_8));
            digest.update(Long.toHexString(Double.doubleToLongBits(x[i])).getBytes(StandardCharsets.UTF_8));
            digest.update(Long.toHexString(Double.doubleToLongBits(y[i])).getBytes(StandardCharsets.UTF_8));
        }
        StringBuilder hex = new StringBuilder();
        for (byte b : digest.digest()) hex.append(String.format(Locale.ROOT, "%02x", b & 0xff));
        return hex.toString();
    }

    private static void updateFile(MessageDigest digest, Path path) throws IOException {
        digest.update(Files.readAllBytes(path));
    }

    private static int[] ints(JsonNode values) {
        int[] out = new int[values.size()]; for (int i = 0; i < out.length; i++) out[i] = values.get(i).asInt(); return out;
    }
    private static double[] doubles(JsonNode values) {
        double[] out = new double[values.size()]; for (int i = 0; i < out.length; i++) out[i] = values.get(i).asDouble(); return out;
    }
    private static boolean blank(String value) { return value == null || value.trim().isEmpty(); }

    static final class PftClass {
        final String name; final int[] codes; final double leafMultiplier;
        final double[] laiShape; final double minimumStomatalResistance;
        final double nightStomatalFactor,leafCharacteristicLength; final boolean snowSensitive; final byte kind;
        /**
         * Per-PFT Jarvis environmental-stress parameters, in the fixed order
         * {alpha, theta, VPD0, T0, Tl, Th}.  A non-finite entry means the library
         * does not specify that parameter for this PFT and the runner keeps its
         * global scalar, so a library without the columns reproduces the previous
         * behaviour exactly.
         */
        final double[] jarvis;
        /**
         * Optional twelve monthly leaf characteristic lengths in metres.  Absent or
         * invalid leaves the scalar {@code leafCharacteristicLength} in force, which in
         * turn falls back to the historical global value, so omitting the key reproduces
         * existing behaviour exactly.  Intended for annual crops, whose leaves are small
         * at emergence and full-sized at maturity; for evergreen and deciduous woody
         * classes an individual leaf reaches its final dimension within weeks of
         * expansion, so a constant value is the correct description there.
         */
        double[] leafLengthMonthly = null;
        PftClass(String name, int[] codes, double leafMultiplier, double[] laiShape,
                double minimumStomatalResistance, double nightStomatalFactor,
                double leafCharacteristicLength, boolean snowSensitive, byte kind) {
            this(name, codes, leafMultiplier, laiShape, minimumStomatalResistance,
                    nightStomatalFactor, leafCharacteristicLength, snowSensitive, kind, noJarvis());
        }
        PftClass(String name, int[] codes, double leafMultiplier, double[] laiShape,
                double minimumStomatalResistance, double nightStomatalFactor,
                double leafCharacteristicLength, boolean snowSensitive, byte kind, double[] jarvis) {
            this.jarvis = (jarvis != null && jarvis.length == JARVIS_COLUMNS.length) ? jarvis : noJarvis();
            this.name=name; this.codes=codes; this.leafMultiplier=leafMultiplier;
            this.laiShape=laiShape; this.minimumStomatalResistance=minimumStomatalResistance;
            this.nightStomatalFactor=nightStomatalFactor;
            this.leafCharacteristicLength=leafCharacteristicLength; this.snowSensitive=snowSensitive; this.kind=kind;
        }
    }
    static final class CellTiles {
        static final CellTiles EMPTY = new CellTiles(new short[0], new double[0], new double[0]);
        final short[] pft; final double[] weight; final double[] originalFractions;
        CellTiles(short[] pft, double[] weight, double[] originalFractions) {
            this.pft=pft; this.weight=weight; this.originalFractions=originalFractions;
        }
    }
    private static final class Library {
        final PftClass[] classes; final Map<Integer,Integer> codeLookup;
        final double minimumFraction; final int maximumActiveTiles, bareClassIndex, waterClassIndex;
        Library(PftClass[] classes, Map<Integer,Integer> codeLookup, double minimumFraction,
                int maximumActiveTiles, int bareClassIndex, int waterClassIndex) {
            this.classes=classes; this.codeLookup=codeLookup; this.minimumFraction=minimumFraction;
            this.maximumActiveTiles=maximumActiveTiles; this.bareClassIndex=bareClassIndex; this.waterClassIndex=waterClassIndex;
        }
    }
    private static final class SourceGrid {
        final int[] cellIds; final double[] x,y;
        SourceGrid(int[] ids,double[] x,double[] y){this.cellIds=ids;this.x=x;this.y=y;}
        static SourceGrid read(String path, String cellIdVariable, String xVariable,
                String yVariable) throws Exception {
            if (new java.io.File(path).isDirectory()) {          // GEOSPACE-1D style csv station folder: one cell
                double[] xy = CsvStationInput.coordinates(path);
                return new SourceGrid(new int[]{0}, new double[]{xy[0]}, new double[]{xy[1]});
            }
            try (ucar.nc2.NetcdfFile nc = ucar.nc2.NetcdfFiles.open(path)) {
                double[] x=readDouble(nc,xVariable),y=readDouble(nc,yVariable);
                if(x.length!=y.length)throw new IllegalArgumentException("PFT x/y coordinate lengths differ");
                int[] pointIndex=new int[x.length];for(int i=0;i<pointIndex.length;i++)pointIndex[i]=i;
                return new SourceGrid(pointIndex,x,y);
            }
        }
        static int[] readInt(ucar.nc2.NetcdfFile nc,String name)throws Exception{
            ucar.ma2.Array a=nc.findVariable(name).read(); int[] out=new int[(int)a.getSize()];
            ucar.ma2.IndexIterator it=a.getIndexIterator(); for(int i=0;i<out.length;i++)out[i]=it.getIntNext(); return out;
        }
        static double[] readDouble(ucar.nc2.NetcdfFile nc,String name)throws Exception{
            ucar.ma2.Array a=nc.findVariable(name).read(); double[] out=new double[(int)a.getSize()];
            ucar.ma2.IndexIterator it=a.getIndexIterator(); for(int i=0;i<out.length;i++)out[i]=it.getDoubleNext(); return out;
        }
    }
}
