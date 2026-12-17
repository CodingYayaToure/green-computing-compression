#!/usr/bin/env bash
# Une mesure PowerJoular d'un run de gc_bench.
# Usage (root, car PowerJoular lit RAPL) :
#   sudo ./scripts/measure.sh DOSSIER_RUN [options de gc_bench...]
# Produit dans DOSSIER_RUN : bench.csv (ligne gc_bench), pj.csv (machine), pj-<PID>.csv (processus),
# meta.txt (commande, date, gouverneur CPU).
set -euo pipefail
cd "$(dirname "$0")/.."
RUN_DIR=$1; shift
mkdir -p "$RUN_DIR"
PJ=${POWERJOULAR:-powerjoular}
DELAY=${GC_DELAY:-2}    # le temps que PowerJoular s'attache au PID

{
  echo "date=$(date -Iseconds)"
  echo "cmd=./bin/gc_bench $*"
  echo "governor=$(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null || echo ?)"
  echo "kernel=$(uname -r)"
} > "$RUN_DIR/meta.txt"

./bin/gc_bench --delay "$DELAY" --header --csv "$RUN_DIR/bench.csv" -q "$@" &
PID=$!
"$PJ" -p "$PID" -f "$RUN_DIR/pj.csv" >/dev/null 2>&1 &
PJ_PID=$!
set +e
wait "$PID"; RC=$?
set -e
sleep 1.5                     # dernier échantillon (pas d'une seconde)
# SIGTERM : un processus lancé en arrière-plan par un script ignore SIGINT
kill -TERM "$PJ_PID" 2>/dev/null || true
for _ in 1 2 3 4 5; do kill -0 "$PJ_PID" 2>/dev/null || break; sleep 0.5; done
kill -KILL "$PJ_PID" 2>/dev/null || true
wait "$PJ_PID" 2>/dev/null || true
# PowerJoular nomme le fichier du processus pj-<PID>.csv
echo "pid=$PID" >> "$RUN_DIR/meta.txt"
echo "exit=$RC" >> "$RUN_DIR/meta.txt"
exit $RC
