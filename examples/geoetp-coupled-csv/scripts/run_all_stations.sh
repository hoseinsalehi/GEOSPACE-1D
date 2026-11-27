#!/bin/bash
# GEOSPACE-1D on every station folder of the package: build the gpkg from the csv files, then run PT, PM and PROSPERO
# one after the other (running them at the same time on one gpkg can hit a SQLite lock).
# usage:  ./run_all_stations.sh <package_folder> [station ...]      (default: all station folders)
# set HM to the HortonMachine folder and JAVA to a Java 21 executable if they are not at the default places.
PKG=$(cd "$1" && pwd); shift
HERE=$(cd "$(dirname "$0")" && pwd)
HM=${HM:-$HOME/hortonmachine_0.11.5-SNAPSHOT}
JAVA=${JAVA:-java}
[ -d "$HM/libs" ] || { echo "HortonMachine not found at $HM (set HM=...)"; exit 1; }
STATIONS=${@:-$(cd "$PKG" && ls -d */ | tr -d /)}
for st in $STATIONS; do
  echo "== $st"
  "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$HM/libs/*" groovy.ui.GroovyMain "$HERE/geospace_prepare_station.groovy" "$PKG/$st" || continue
  for m in PT PM PROSPERO; do
    "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$HM/libs/*" groovy.ui.GroovyMain "$HERE/run_geospace.groovy" "$PKG/$st" $m \
        > "$PKG/$st/run_$m.log" 2>&1
  done
  grep -h "DONE\|Exception" "$PKG/$st"/run_*.log | sed 's/  -> .*//'
done
