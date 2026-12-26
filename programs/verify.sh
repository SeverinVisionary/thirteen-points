#!/bin/bash
# verify.sh [WORKDIR] [quick]   Repeats the whole computer part of the proof.  Needs g++ and Python 3 (standard library only).
# With "quick" the run for 13 kinds is left out: a quarter of an hour in place of about an hour and a quarter on 4 cores.  JOBS = number of processes (default 4).
# A run that was stopped can be started again with the same WORKDIR; finished parts are used again.
cd "$(dirname "$0")" || exit 1; W=${1:-$(mktemp -d)}; export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 JOBS=${JOBS:-4}; mkdir -p "$W"; stop() { echo "STOP: $1"; exit 1; }
g++ -O2 -std=c++14 -pthread -o "$W/check_lists" check_lists.cpp || stop compile
# 1. every certificate is checked; only patterns with an accepted certificate go on
python3 check_certificates.py certificates/patterns_4_5.jsonl.xz -o "$W/excluded.txt" || stop "a certificate was rejected"
[ $(wc -l < "$W/excluded.txt") = 6592 ] && ! grep -qv "^[45] " "$W/excluded.txt" || stop "not 6592 patterns with 4 or 5 points"
python3 check_certificates.py certificates/patterns_12.jsonl.xz || stop "a certificate was rejected"
# 2. for each t all patterns are listed: run CONVENTION t TARGET ; the list must be empty after the size given last
run() { local k=2 d="$W/$1$2${5:-}"; while [ $(((k+1)*(k+1)/4)) -le $2 ]; do k=$((k+1)); done; mkdir -p "$d"     # k: most points on a line, Lemma 8
  "$W/check_lists" $1 $2 $3 $k "$d" $4 "$W/excluded.txt" > "$d/log" || { tail -n 3 "$d/log"; stop "run $1 $2"; }; echo "$1, t = $2: $(tail -n 1 "$d/log")"; }
F=(0 4 5 6 7 8 8 9 10 10 0 11 0 12); T="1 2 3 4 5 6 7 8 9 11"; [ "$2" = quick ] || T="$T 13"
for t in $T; do run N $t ${F[$t]} $((F[t]+1)); done
# 3. what is left at the last size is named
python3 last_patterns.py "$W" certificates/patterns_12.jsonl.xz ${2:-} || stop "a pattern has no name"
# 4. exactly 6 kinds with flat triples counted, exactly 9 without: no pattern with 7 and with 9 points has that number
run C 6 7 9 _7; run N 9 9 11 _9; grep -q "^n=7 .*by number.* 6:" "$W/C6_7/log" && stop "exactly 6"; grep -q "^n=9 .*by number.* 9:" "$W/N9_9/log" && stop "exactly 9"
# 5. the point sets of the paper, counted in whole numbers
python3 examples.py || stop examples
echo "ALL OK${2:+ (without 13 kinds)}"
