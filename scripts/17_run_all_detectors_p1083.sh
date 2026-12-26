#!/bin/bash
# Kompletter Lauf (Kataloge, Spuren, Pruefungen) je Detektor, zwei gleichzeitig.
# Braucht rund 21 GB freien Platz je gleichzeitigem Detektor.
cd "$(dirname "$0")/.." || exit 1
LOGS=downloads/p1083/logs
mkdir -p "$LOGS"

one() {
  det=$1
  log="downloads/p1083/logs/$det.log"
  export KEEP_FRAMES=1 WORKERS=2 OMP_NUM_THREADS=1
  step() { python3 -u "scripts/$1" "$det" >>"$log" 2>&1 || { echo "$det: FEHLER in $1"; return 1; }; }
  [ -f "data/roman_p1083_forced_$det.csv" ] && return 0 # schon erledigt
  : >"$log"
  step 11_extract_p1083.py && step 12_link_p1083.py &&
    step 13_verify_p1083.py &&
    # JPL bittet um einzelne statt gleichzeitiger Anfragen.
    { flock downloads/p1083/logs/jpl.lock python3 -u scripts/14_crossmatch_p1083.py "$det" >>"$log" 2>&1 || { echo "$det: FEHLER in 14"; false; }; } &&
    step 15_forced_check_p1083.py && echo "$det: fertig"
  rm -f downloads/p1083/*_"$det"_*.asdf
}
export -f one

printf '%s\n' "${@:-$(seq -f 'wfi%02g' 2 18)}" | tr ' ' '\n' | xargs -P 2 -I{} bash -c 'one {}'
