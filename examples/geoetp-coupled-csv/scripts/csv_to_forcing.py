"""Conversion layer: GEOSPACE-1D style station csv folder -> the monthly single-cell forcing files and top-boundary file
read by the original coupled runner (route 2 of run_geoetp_coupled.groovy). The files are temporary: run_geoetp_converted.sh
creates them in a scratch folder, runs the model and deletes them.  Same variable mapping as CsvStationInput.java.
usage: python csv_to_forcing.py <station_folder> <scratch_folder> [firstYear lastYear]
writes: <scratch>/forcing/yYYYY/prospero_hourly_YYYY_MM.nc  and  <scratch>/<station>_topbc.csv"""
import os, sys, numpy as np, pandas as pd, netCDF4

MAP = [("air_temperature", "airTemperature", "K", 273.15), ("wind_velocity", "windVelocity_10m", "m s-1", 0.0),
       ("relative_humidity", "relativeHumidity", "%", 0.0), ("shortwave_direct_radiation", "shortWaveRadiationDirect", "W m-2", 0.0),
       ("shortwave_diffuse_radiation", "shortWaveRadiationDiffuse", "W m-2", 0.0), ("longwave_radiation", "longWaveRadiation", "W m-2", 0.0),
       ("net_radiation", "netRadiation", "W m-2", 0.0), ("leaf_area_index", "leafAreaIndex", "1", 0.0),
       ("atmospheric_pressure", "atmosphericPressure", "Pa", 0.0), ("soil_heat_flux", "soilFlux", "W m-2", 0.0),
       ("root_depth", "rootDepth", "m", 0.0), ("canopy_height", "canopyHeight", "m", 0.0),
       ("snow_water_equivalent", "snowWaterEquivalent", "kg m-2", 0.0), ("surface_albedo", "surfaceAlbedo", "1", 0.0),
       ("precipitation", "rainfall_total", "mm h-1", 0.0), ("soil_reference_temperature", "soilReferenceTemperature", "K", 0.0),
       ("soil_thermal_conductivity_dynamic", "soilThermalConductivity", "W m-1 K-1", 0.0),
       ("snow_thermal_resistance", "snowThermalResistance", "m2 K W-1", 0.0)]
STATIC = [("x_epsg3035", "x_epsg3035", "f8", "m"), ("y_epsg3035", "y_epsg3035", "f8", "m"), ("elevation_m", "elevation_m", "f4", "m"),
          ("latitude", "lat_wgs84", "f8", "degrees_north"), ("longitude", "lon_wgs84", "f8", "degrees_east"),
          ("lat_wgs84", "lat_wgs84", "f8", "degrees_north"), ("lon_wgs84", "lon_wgs84", "f8", "degrees_east"),
          ("leaf_resistance_multiplier", "leaf_resistance_multiplier", "f8", "1"), ("soil_theta_s", "soil_theta_s", "f8", "m3 m-3"),
          ("soil_field_capacity_rootzone", "soil_field_capacity_rootzone", "f8", "m3 m-3"),
          ("soil_wilting_point_rootzone", "soil_wilting_point_rootzone", "f8", "m3 m-3"),
          ("soil_field_capacity_topsoil", "soil_field_capacity_topsoil", "f8", "m3 m-3"),
          ("soil_wilting_point_topsoil", "soil_wilting_point_topsoil", "f8", "m3 m-3"), ("soil_reference_depth", "soil_reference_depth", "f4", "m")]

def read_hm(path):
    """HortonMachine csv: header lines, then ',yyyy-MM-dd HH:mm,value'."""
    t, v = [], []
    with open(path) as f:
        for line in f:
            if line.startswith(",") and len(line) > 17 and line[1].isdigit():
                p = line.rstrip("\n").split(","); t.append(p[1]); v.append(float(p[2]))
    return pd.Series(np.array(v), index=pd.to_datetime(t, format="%Y-%m-%d %H:%M"))

def main(sd, out, y0=None, y1=None):
    st = os.path.basename(os.path.normpath(sd))
    site = pd.read_csv(f"{sd}/site_parameters.csv").set_index("parameter").value
    y0 = int(y0 or site.period_start[:4]); y1 = int(y1 or site.period_end[:4])
    S = {name: read_hm(f"{sd}/{csv}.csv") for _, csv, _, _ in MAP for name in [csv]}
    for y in range(y0, y1 + 1):
        for m in range(1, 13):
            t = pd.date_range(pd.Timestamp(y, m, 1), periods=pd.Timestamp(y, m, 1).days_in_month * 24, freq="h")
            od = f"{out}/forcing/y{y}"; os.makedirs(od, exist_ok=True)
            with netCDF4.Dataset(f"{od}/prospero_hourly_{y}_{m:02d}.nc", "w", format="NETCDF4") as o:
                o.createDimension("time", len(t)); o.createDimension("cell", 1)
                o.title = f"temporary forcing converted from csv folder {sd}"; o.year = str(y); o.month = str(m)
                x = o.createVariable("time", "i8", ("time",)); x.units = f"hours since {y}-{m:02d}-01 00:00:00"; x.calendar = "proleptic_gregorian"
                x[:] = np.arange(len(t))
                for name, csv, units, off in MAP:
                    v = S[csv].reindex(t).values; assert np.isfinite(v).all(), f"{csv}.csv does not cover {y}-{m:02d}"
                    x = o.createVariable(name, "f4", ("time", "cell"), fill_value=-9999.0); x.units = units
                    x[:, 0] = np.where(v == -9999.0, -9999.0, v + off).astype(np.float32)
                x = o.createVariable("soil_moisture", "f4", ("time", "cell"), fill_value=-9999.0); x.units = "m3 m-3"
                x[:, 0] = np.float32(float(site.soil_field_capacity_rootzone))
                for name, key, typ, units in STATIC:
                    x = o.createVariable(name, typ, ("cell",)); x.units = units; x[:] = float(site[key])
    q = read_hm(f"{sd}/precipitation.csv"); r = read_hm(f"{sd}/rootDepth.csv")
    q = q[(q.index.year >= y0) & (q.index.year <= y1)]
    pd.DataFrame({"topBC_mm": q.values, "root_depth_m": r.reindex(q.index).values}, index=q.index).rename_axis("datetime_utc").to_csv(
        f"{out}/{st}_topbc.csv", date_format="%Y-%m-%d %H:%M")
    print(st, y0, y1, "->", out)

if __name__ == "__main__":
    main(*sys.argv[1:])
