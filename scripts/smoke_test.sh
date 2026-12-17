#!/usr/bin/env bash
# Vérifie que gc_bench tourne pour chaque algo et chaque compresseur compilé (n = 64).
set -u
cd "$(dirname "$0")/.."
BIN=./bin/gc_bench
fail=0
comps="none"
$BIN -a matmul -n 64 -c zfp -q >/dev/null 2>&1 && comps="$comps zfp"
$BIN -a matmul -n 64 -c sz3 -q >/dev/null 2>&1 && comps="$comps sz3"
for c in $comps; do
  for a in matmul gauss cholesky; do
    line=$($BIN -a "$a" -n 64 -c "$c" -r 3 --check -q) || { echo "ECHEC $a/$c"; fail=1; continue; }
    echo "ok    gc_bench $a/$c : $(echo "$line" | cut -d, -f15-22)"
  done
  line=$($BIN -a matmul -n 128 -c "$c" --strategy tiles --tile 32 --check -q) || { echo "ECHEC tiles/$c"; fail=1; continue; }
  echo "ok    gc_bench matmul/$c tuiles : $(echo "$line" | cut -d, -f15-22)"
done
exit $fail
