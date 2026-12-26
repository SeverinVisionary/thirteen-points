#!/bin/bash
# flat.sh WORKDIR   The runs of verify.sh once more with flat triples counted (convention C).  Not needed for the proof, which gets this case
# from the other one.  WORKDIR is the one of verify.sh: it must hold check_lists and excluded.txt.  "quick" as a second word leaves out t = 13.
export LC_ALL=C JOBS=${JOBS:-4}; W=$1; F=(0 4 5 6 7 8 8 9 10 10 0 11 0 12); T="1 2 3 4 5 6 7 8 9 11"; [ "$2" = quick ] || T="$T 13"
for t in $T; do k=2; while [ $(((k+1)*(k+1)/4)) -le $t ]; do k=$((k+1)); done; mkdir -p "$W/C$t"
  "$W/check_lists" C $t ${F[$t]} $k "$W/C$t" $((F[t]+1)) "$W/excluded.txt" > "$W/C$t/log" || { echo "STOP: run C $t"; exit 1; }
  echo "C, t = $t: $(tail -n 1 "$W/C$t/log")"; done; echo "FLAT RUNS OK"
