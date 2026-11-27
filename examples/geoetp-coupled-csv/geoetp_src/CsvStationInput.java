package it.geoframe.blogspot.geoet.runner;

import java.io.BufferedReader;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;

import org.joda.time.DateTime;
import org.joda.time.DateTimeZone;
import org.joda.time.format.DateTimeFormat;
import org.joda.time.format.DateTimeFormatter;

import ucar.ma2.Array;
import ucar.ma2.DataType;
import ucar.nc2.Attribute;
import ucar.nc2.Dimension;
import ucar.nc2.Group;
import ucar.nc2.NetcdfFile;
import ucar.nc2.Variable;

/**
 * Station input read directly from a GEOSPACE-1D style csv folder (one HortonMachine/OMS csv per variable,
 * plus site_parameters.csv). It builds, in memory, the same single-cell monthly input that the runner otherwise
 * reads from prospero_hourly_YYYY_MM.nc: no file is written.
 *
 * Used by ProsperoModelReadyNetcdfRunner when --input points to a directory; the month is the one containing
 * --start-date.  Time stamps in the csv files are UTC and label the start of the hour.
 */
public final class CsvStationInput {

    private CsvStationInput() { }

    /** logical runner variable -> {csv file name, units, offset added to the csv value}. */
    private static final Map<String, String[]> DYNAMIC = new LinkedHashMap<String, String[]>();
    static {
        DYNAMIC.put("air_temperature", new String[]{"airTemperature", "K", "273.15"});
        DYNAMIC.put("wind_velocity", new String[]{"windVelocity_10m", "m s-1", "0"});
        DYNAMIC.put("relative_humidity", new String[]{"relativeHumidity", "%", "0"});
        DYNAMIC.put("shortwave_direct_radiation", new String[]{"shortWaveRadiationDirect", "W m-2", "0"});
        DYNAMIC.put("shortwave_diffuse_radiation", new String[]{"shortWaveRadiationDiffuse", "W m-2", "0"});
        DYNAMIC.put("longwave_radiation", new String[]{"longWaveRadiation", "W m-2", "0"});
        DYNAMIC.put("net_radiation", new String[]{"netRadiation", "W m-2", "0"});
        DYNAMIC.put("leaf_area_index", new String[]{"leafAreaIndex", "1", "0"});
        DYNAMIC.put("atmospheric_pressure", new String[]{"atmosphericPressure", "Pa", "0"});
        DYNAMIC.put("soil_heat_flux", new String[]{"soilFlux", "W m-2", "0"});
        DYNAMIC.put("root_depth", new String[]{"rootDepth", "m", "0"});
        DYNAMIC.put("canopy_height", new String[]{"canopyHeight", "m", "0"});
        DYNAMIC.put("snow_water_equivalent", new String[]{"snowWaterEquivalent", "kg m-2", "0"});
        DYNAMIC.put("surface_albedo", new String[]{"surfaceAlbedo", "1", "0"});
        DYNAMIC.put("precipitation", new String[]{"rainfall_total", "mm h-1", "0"});
        DYNAMIC.put("soil_reference_temperature", new String[]{"soilReferenceTemperature", "K", "0"});
        DYNAMIC.put("soil_thermal_conductivity_dynamic", new String[]{"soilThermalConductivity", "W m-1 K-1", "0"});
        DYNAMIC.put("snow_thermal_resistance", new String[]{"snowThermalResistance", "m2 K W-1", "0"});
    }
    private static final double FILL = -9999.0;
    private static final DateTimeFormatter FMT = DateTimeFormat.forPattern("yyyy-MM-dd HH:mm").withZoneUTC();

    /** One parsed csv: first hour (UTC millis) and hourly values. Cached, so a long period is parsed once. */
    private static final class Series { long t0; double[] v; }
    private static final Map<String, Series> CACHE = new HashMap<String, Series>();

    private static synchronized Series series(File file) throws Exception {
        String key = file.getAbsolutePath();
        Series s = CACHE.get(key);
        if (s != null) return s;
        java.util.ArrayList<Double> values = new java.util.ArrayList<Double>(160000);
        long first = Long.MIN_VALUE, previous = Long.MIN_VALUE;
        try (BufferedReader in = Files.newBufferedReader(file.toPath(), StandardCharsets.UTF_8)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (!line.startsWith(",")) continue;                 // header lines (@T, Created, Author, @H, ID, Type, Format)
                String[] f = line.split(",", -1);
                if (f.length < 3 || f[1].isEmpty() || !Character.isDigit(f[1].charAt(0))) continue;
                long t = FMT.parseMillis(f[1].trim());
                if (first == Long.MIN_VALUE) first = t;
                else if (t - previous != 3600000L)
                    throw new IllegalArgumentException(file + ": time step is not 1 h at " + f[1]);
                previous = t;
                values.add(Double.parseDouble(f[2].trim()));
            }
        }
        if (values.isEmpty()) throw new IllegalArgumentException(file + ": no data rows");
        s = new Series(); s.t0 = first; s.v = new double[values.size()];
        for (int i = 0; i < s.v.length; i++) s.v[i] = values.get(i);
        CACHE.put(key, s);
        return s;
    }

    private static Map<String, String> siteParameters(File dir) throws Exception {
        Map<String, String> p = new HashMap<String, String>();
        for (String line : Files.readAllLines(new File(dir, "site_parameters.csv").toPath(), StandardCharsets.UTF_8)) {
            int c = line.indexOf(',');
            if (c > 0) p.put(line.substring(0, c).trim(), line.substring(c + 1).trim().replaceAll("^\"|\"$", ""));
        }
        return p;
    }

    private static double site(Map<String, String> p, String key) {
        String v = p.get(key);
        if (v == null) throw new IllegalArgumentException("site_parameters.csv: missing " + key);
        return Double.parseDouble(v);
    }

    /** EPSG:3035 x and y of the station cell (site_parameters.csv). */
    public static double[] coordinates(String directory) throws Exception {
        Map<String, String> p = siteParameters(new File(directory));
        return new double[]{site(p, "x_epsg3035"), site(p, "y_epsg3035")};
    }

    /** In-memory single-cell input for the calendar month (UTC) that contains {@code start}. */
    public static NetcdfFile open(String directory, DateTime start) throws Exception {
        File dir = new File(directory);
        if (start == null) throw new IllegalArgumentException("csv station input needs --start-date");
        DateTime m0 = new DateTime(start.getYear(), start.getMonthOfYear(), 1, 0, 0, DateTimeZone.UTC);
        int n = (int) ((m0.plusMonths(1).getMillis() - m0.getMillis()) / 3600000L);
        Map<String, String> p = siteParameters(dir);

        Group.Builder root = Group.builder();
        root.addDimension(Dimension.builder("time", n).build());
        root.addDimension(Dimension.builder("cell", 1).build());
        root.addAttribute(new Attribute("title", "Prospero station input read from csv folder " + dir.getAbsolutePath()));
        root.addAttribute(new Attribute("year", String.valueOf(m0.getYear())));
        root.addAttribute(new Attribute("month", String.valueOf(m0.getMonthOfYear())));

        long[] hours = new long[n];
        for (int i = 0; i < n; i++) hours[i] = i;
        Variable.Builder<?> time = Variable.builder().setName("time").setDataType(DataType.LONG).setParentGroupBuilder(root)
                .setDimensionsByName("time");
        time.addAttribute(new Attribute("units", "hours since " + FMT.print(m0) + ":00"));
        time.addAttribute(new Attribute("calendar", "proleptic_gregorian"));
        time.setCachedData(Array.factory(DataType.LONG, new int[]{n}, hours), false);
        root.addVariable(time);

        for (Map.Entry<String, String[]> e : DYNAMIC.entrySet()) {
            Series s = series(new File(dir, e.getValue()[0] + ".csv"));
            double offset = Double.parseDouble(e.getValue()[2]);
            float[] data = new float[n];
            int k0 = (int) ((m0.getMillis() - s.t0) / 3600000L);
            for (int i = 0; i < n; i++) {
                int k = k0 + i;
                if (k < 0 || k >= s.v.length)
                    throw new IllegalArgumentException(e.getValue()[0] + ".csv does not cover " + FMT.print(m0.plusHours(i)));
                double v = s.v[k];
                data[i] = (float) (v == FILL || Double.isNaN(v) ? FILL : v + offset);
            }
            addDynamic(root, e.getKey(), e.getValue()[1], data, n);
        }
        // soil_moisture: placeholder at root-zone field capacity (the coupled run supplies theta)
        float[] sm = new float[n];
        java.util.Arrays.fill(sm, (float) site(p, "soil_field_capacity_rootzone"));
        addDynamic(root, "soil_moisture", "m3 m-3", sm, n);

        addStatic(root, "x_epsg3035", DataType.DOUBLE, site(p, "x_epsg3035"), "m");
        addStatic(root, "y_epsg3035", DataType.DOUBLE, site(p, "y_epsg3035"), "m");
        addStatic(root, "elevation_m", DataType.FLOAT, site(p, "elevation_m"), "m");
        addStatic(root, "latitude", DataType.DOUBLE, site(p, "lat_wgs84"), "degrees_north");
        addStatic(root, "longitude", DataType.DOUBLE, site(p, "lon_wgs84"), "degrees_east");
        addStatic(root, "lat_wgs84", DataType.DOUBLE, site(p, "lat_wgs84"), "degrees_north");
        addStatic(root, "lon_wgs84", DataType.DOUBLE, site(p, "lon_wgs84"), "degrees_east");
        addStatic(root, "leaf_resistance_multiplier", DataType.DOUBLE, site(p, "leaf_resistance_multiplier"), "1");
        addStatic(root, "soil_theta_s", DataType.DOUBLE, site(p, "soil_theta_s"), "m3 m-3");
        addStatic(root, "soil_field_capacity_rootzone", DataType.DOUBLE, site(p, "soil_field_capacity_rootzone"), "m3 m-3");
        addStatic(root, "soil_wilting_point_rootzone", DataType.DOUBLE, site(p, "soil_wilting_point_rootzone"), "m3 m-3");
        addStatic(root, "soil_field_capacity_topsoil", DataType.DOUBLE, site(p, "soil_field_capacity_topsoil"), "m3 m-3");
        addStatic(root, "soil_wilting_point_topsoil", DataType.DOUBLE, site(p, "soil_wilting_point_topsoil"), "m3 m-3");
        addStatic(root, "soil_reference_depth", DataType.FLOAT, site(p, "soil_reference_depth"), "m");

        return NetcdfFile.builder().setRootGroup(root).setLocation(dir.getAbsolutePath()).build();
    }

    private static void addDynamic(Group.Builder root, String name, String units, float[] data, int n) {
        Variable.Builder<?> v = Variable.builder().setName(name).setDataType(DataType.FLOAT).setParentGroupBuilder(root)
                .setDimensionsByName("time cell");
        v.addAttribute(new Attribute("units", units));
        v.addAttribute(new Attribute("_FillValue", (float) FILL));
        v.setCachedData(Array.factory(DataType.FLOAT, new int[]{n, 1}, data), false);
        root.addVariable(v);
    }

    private static void addStatic(Group.Builder root, String name, DataType type, double value, String units) {
        Variable.Builder<?> v = Variable.builder().setName(name).setDataType(type).setParentGroupBuilder(root)
                .setDimensionsByName("cell");
        v.addAttribute(new Attribute("units", units));
        Object data = type == DataType.FLOAT ? new float[]{(float) value} : new double[]{value};
        v.setCachedData(Array.factory(type, new int[]{1}, data), false);
        root.addVariable(v);
    }
}
