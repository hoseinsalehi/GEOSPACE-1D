#!/bin/bash
# Coupled GEOET-P + WHETGEO-1D + BrokerGEO on every station folder, read directly from the csv files (no NetCDF).
# usage:  ./run_all_geoetp_coupled.sh <package_folder> [station ...]
# needs:  HM     = HortonMachine folder (hortonmachine_0.11.5-SNAPSHOT)
#         GEOETP = compiled GEOET-P (folder of classes or jar) with the csv station reader
#         JAVA   = Java 21 (default: java on the PATH)
# Builds <station>.gpkg first if it is missing. Outputs: <station_folder>/geoetp_coupled/<station>_hourly.csv (+ daily surface files)
PKG=$(cd "$1" && pwd); shift
HERE=$(cd "$(dirname "$0")" && pwd)
HM=${HM:-$HOME/hortonmachine_0.11.5-SNAPSHOT}; JAVA=${JAVA:-java}
[ -d "$HM/libs" ] || { echo "HortonMachine not found at $HM (set HM=...)"; exit 1; }
[ -e "$GEOETP" ] || { echo "set GEOETP to the compiled GEOET-P (classes folder or jar)"; exit 1; }
STATIONS=${@:-$(cd "$PKG" && ls -d */ | tr -d /)}
for st in $STATIONS; do
  [ -f "$PKG/$st/$st.gpkg" ] || "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$HM/libs/*" groovy.ui.GroovyMain \
      "$HERE/geospace_prepare_station.groovy" "$PKG/$st" > /dev/null
  "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$GEOETP:$HM/libs/*" groovy.ui.GroovyMain "$HERE/run_geoetp_coupled.groovy" \
      "$PKG/$st" "${TEMPLATE:-$HERE/../model_files/geoetp_coupled_template.cfg}" > "$PKG/$st/run_geoetp_coupled.log" 2>&1
  rm -f "$PKG/$st/geoetp_coupled/${st}_coupled_output.gpkg"*
  echo "$st: $(grep '^DONE\|Caught' "$PKG/$st/run_geoetp_coupled.log" | tail -1)"
done
