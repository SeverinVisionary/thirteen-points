#!/bin/bash
# compare.sh WORKDIR CONVENTION t TARGET   Makes the lists of one run with the second list program and compares them with those of check_lists.
# WORKDIR is the one of verify.sh; it must hold excluded.txt and the run (folder N11, N13, ...).  JOBS = number of processes (default 4).
# Both programs keep one pattern from each class (names of points and colours do not matter); canon.cpp brings both lists to one form.
cd "$(dirname "$0")" || exit 1; W=$1 C=$2 t=$3 m=$4; J=${JOBS:-4}; export LC_ALL=C; D=$W/second_$C$t; mkdir -p "$D"; stop() { echo "STOP: $1"; exit 1; }
k=2; while [ $(((k+1)*(k+1)/4)) -le $t ]; do k=$((k+1)); done
g++ -O2 -o "$W/search" search.cpp && g++ -O2 -o "$W/canon" canon.cpp || stop compile
printf '3 0 0 0 |\n3 0 0 1 |\n3 0 1 2 |\n' > "$D/3.txt"; six=; bad=0; export W C t m k J D
for n in $(seq 4 $((m+1))); do export p="$D/$((n-1)).txt" n six
  if [ ! -f "$D/$n.txt" ]; then seq 0 $((J-1)) | xargs -P "$J" -I{} bash -c '"$W/search" $C $t $m $k {} $J "$p" "$W/excluded.txt" $six > "$D/$n.part{}" 2> "$D/$n.err{}"' || stop "search, $n points"
    sort -u "$D/$n".part* > "$D/$n.tmp" && mv "$D/$n.tmp" "$D/$n.txt"; rm "$D/$n".part*; fi
  a=$("$W/canon" < "$D/$n.txt" | sort -u | sha256sum | cut -c1-16); b=$("$W/canon" < "$W/$C$t/list_n$n.txt" | sort -u | sha256sum | cut -c1-16); s=equal; [ "$a" = "$b" ] || { s=DIFFERENT; bad=1; }
  echo "$C, t = $t, $n points: $(wc -l < "$D/$n.txt") and $(wc -l < "$W/$C$t/list_n$n.txt") patterns, $s"
  [ -s "$D/$n.txt" ] || break; [ $n = 6 ] && six="$D/6.txt"; done
[ $bad = 0 ] && echo "SAME LISTS" || { echo "NOT THE SAME"; exit 1; }
