#!/bin/bash
# Conversion-layer route: the csv folder is converted to temporary monthly forcing files, the coupled model runs on them
# with the original NetCDF reader, and the temporary files are deleted. Gives the same results as run_all_geoetp_coupled.sh.
# usage:  ./run_geoetp_converted.sh <station_folder> [firstYear lastYear]     (needs HM, GEOETP, JAVA as above, and PY = python3
#         with numpy, pandas, netCDF4)
SD=$(cd "$1" && pwd); st=$(basename "$SD"); HERE=$(cd "$(dirname "$0")" && pwd)
HM=${HM:-$HOME/hortonmachine_0.11.5-SNAPSHOT}; JAVA=${JAVA:-java}; PY=${PY:-python3}
OUT="$SD/geoetp_coupled_converted"; TMP="$OUT/tmp_forcing"; mkdir -p "$OUT"
[ -f "$SD/$st.gpkg" ] || "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$HM/libs/*" groovy.ui.GroovyMain "$HERE/geospace_prepare_station.groovy" "$SD" > /dev/null
"$PY" "$HERE/csv_to_forcing.py" "$SD" "$TMP" $2 $3 || exit 1
Y0=${2:-$(grep '^period_start' "$SD/site_parameters.csv" | cut -d, -f2 | cut -c1-4)}; Y1=${3:-$(grep '^period_end' "$SD/site_parameters.csv" | cut -d, -f2 | cut -c1-4)}
RULE=$(grep '^irrigation_rule' "$SD/site_parameters.csv" | cut -d, -f2)
# configuration and PFT cache exactly as the csv route writes them (PREPARE_ONLY stops before the simulation)
PREPARE_ONLY=1 "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$GEOETP:$HM/libs/*" groovy.ui.GroovyMain "$HERE/run_geoetp_coupled.groovy" "$SD" \
    "${TEMPLATE:-$HERE/../model_files/geoetp_coupled_template.cfg}" $Y0 $Y1 > "$OUT/prepare.log" 2>&1 || { tail -3 "$OUT/prepare.log"; exit 1; }
grep -v '^pft-cell-override-file' "$SD/geoetp_coupled/${st}_geoetp.cfg" > "$OUT/${st}.cfg"; echo "pft-cell-override-file = $SD/land_cover_tile_fractions.csv" >> "$OUT/${st}.cfg"
IRR_RULE=$RULE SPINUP_YEARS=1 GPKG="$SD/$st.gpkg" STATIONS_DIR="$TMP" \
  "$JAVA" -Xmx3g -Djava.awt.headless=true -cp "$GEOETP:$HM/libs/*" groovy.ui.GroovyMain "$HERE/run_geoetp_coupled.groovy" \
  "$st" COUPLED "$TMP/forcing" "$OUT/${st}.cfg" none "$OUT" "$TMP/${st}_topbc.csv" "$SD/geoetp_coupled/${st}_pft.bin" $Y0 $Y1 > "$OUT/run.log" 2>&1
rm -rf "$TMP" "$OUT/${st}_coupled_output.gpkg"*
echo "$st: $(grep '^DONE\|Caught' "$OUT/run.log" | tail -1)"
