#!/usr/bin/env bash
# Campagne complète : algos x n x méthodes x répétitions, plus les runs de base (-r 0).
# Usage : sudo ./scripts/campaign.sh [DOSSIER_SORTIE]
# Variables : RUNS (10), MIN_TIME (5 s), SIZES, ALGOS, COMPS, EB (1e-4), INPUT, DIMS, OFFSET
set -uo pipefail
cd "$(dirname "$0")/.."
OUT=${1:-results/$(date +%Y%m%d-%H%M%S)}
RUNS=${RUNS:-10}
MIN_TIME=${MIN_TIME:-5}
SIZES=${SIZES:-"64 128 256 512"}
ALGOS=${ALGOS:-"matmul gauss cholesky"}
COMPS=${COMPS:-"none zfp sz3"}
EB=${EB:-1e-4}
DATA_ARGS=()
if [[ -n "${INPUT:-}" ]]; then
  DATA_ARGS=(-i "$INPUT" --dims "$DIMS" --offset "${OFFSET:-0,0,0}")
fi
mkdir -p "$OUT"
cp /proc/cpuinfo "$OUT/cpuinfo.txt" 2>/dev/null || true
echo "RUNS=$RUNS MIN_TIME=$MIN_TIME SIZES=$SIZES ALGOS=$ALGOS COMPS=$COMPS EB=$EB INPUT=${INPUT:-synthetic} DIMS=${DIMS:-} OFFSET=${OFFSET:-}" > "$OUT/config.txt"

id=0
for n in $SIZES; do
  for a in $ALGOS; do
    for c in $COMPS; do
      for r in $(seq 1 "$RUNS"); do
        id=$((id+1))
        # run mesuré : répète le calcul au moins MIN_TIME secondes
        ./scripts/measure.sh "$OUT/run_$(printf %05d $id)" -a "$a" -n "$n" -c "$c" -e "$EB" \
            -r 1 -T "$MIN_TIME" "${DATA_ARGS[@]}" || echo "run $id ($a $c n=$n) : code $?"
        # run de base : même préparation, zéro répétition (à soustraire)
        id=$((id+1))
        ./scripts/measure.sh "$OUT/run_$(printf %05d $id)" -a "$a" -n "$n" -c "$c" -e "$EB" \
            -r 0 "${DATA_ARGS[@]}" || true
        sleep 1   # refroidissement entre runs
      done
    done
  done
done
echo "Terminé : $OUT. Ensuite : python3 scripts/summarize.py $OUT"
