#!/usr/bin/env bash
# Campagne complémentaire : bornes d'erreur, erreur du produit matriciel, Gauss régularisé.
# Usage (depuis la racine du projet, root car PowerJoular lit RAPL) :
#   sudo bash scripts/complements.sh [DOSSIER_SORTIE]
# Variables : RUNS (10), MIN_TIME (5 s), SIZES_EB ("128 512"), BOUNDS ("1e-2 1e-3 1e-6"),
#             INPUT, DIMS, OFFSET (par défaut le bloc CLDHGH de la campagne principale)
#
# Trois parties, chacune dans son sous-dossier (summarize.py ne distingue pas --shift) :
#   1. matmul_check : erreur relative du produit (--check), sans PowerJoular,
#      4 bornes x zfp/SZ3 x 4 tailles, un run chacun (mesure de qualité seulement).
#   2. bornes       : énergie et précision pour e = 1e-2, 1e-3, 1e-6 (1e-4 est déjà
#      dans results/cesm), 3 algos x zfp/SZ3 x SIZES_EB, RUNS runs.
#   3. gauss_shift  : Gauss sur A + n*I (diagonale dominante), brut/zfp/SZ3,
#      4 tailles, e = 1e-4, RUNS runs.
# Pas de run de base (-r 0) : dans la campagne principale il valait 0 J (359 runs sur 360).
# --check n'est pas passé aux runs mesurés : le produit de référence ferait partie de l'énergie.
set -uo pipefail
cd "$(dirname "$0")/.."

OUT=${1:-results/complements}
RUNS=${RUNS:-10}
MIN_TIME=${MIN_TIME:-5}
SIZES_ALL="64 128 256 512"
SIZES_EB=${SIZES_EB:-"128 512"}
BOUNDS=${BOUNDS:-"1e-2 1e-3 1e-6"}
INPUT=${INPUT:-data/CLDHGH_1_1800_3600.f32}
DIMS=${DIMS:-3600,1800}
OFFSET=${OFFSET:-1000,500}
DATA_ARGS=(-i "$INPUT" --dims "$DIMS" --offset "$OFFSET")

[[ $EUID -eq 0 ]] || { echo "à lancer avec sudo (PowerJoular lit RAPL)"; exit 1; }
[[ -x bin/gc_bench ]] || { echo "bin/gc_bench absent : lancer make d'abord"; exit 1; }
[[ -f $INPUT ]] || { echo "données absentes : $INPUT"; exit 1; }
chmod +x scripts/*.sh 2>/dev/null || true

mkdir -p "$OUT"/{matmul_check,bornes,gauss_shift}
cp /proc/cpuinfo "$OUT/cpuinfo.txt" 2>/dev/null || true
echo "RUNS=$RUNS MIN_TIME=$MIN_TIME SIZES_EB=$SIZES_EB BOUNDS=$BOUNDS INPUT=$INPUT DIMS=$DIMS OFFSET=$OFFSET date=$(date -Iseconds)" > "$OUT/config.txt"
T0=$(date +%s)
el() { local s=$(( $(date +%s) - T0 )); printf '%dh%02d' $((s/3600)) $((s%3600/60)); }

# 1. Erreur du produit matriciel (qualité seulement)
echo "[$(el)] 1/3 erreur du produit matriciel (--check)"
CSV="$OUT/matmul_check/bench.csv"; rm -f "$CSV"; hdr=--header
for e in 1e-2 1e-3 1e-4 1e-6; do
  for n in $SIZES_ALL; do
    for c in zfp sz3; do
      ./bin/gc_bench -a matmul -n "$n" -c "$c" -e "$e" -r 1 --check $hdr --csv "$CSV" -q "${DATA_ARGS[@]}" \
        || echo "  échec matmul $c n=$n e=$e"
      hdr=
    done
  done
done

# 2. Balayage des bornes d'erreur
NB=$(( $(wc -w <<<"$BOUNDS") * 3 * 2 * $(wc -w <<<"$SIZES_EB") * RUNS ))
echo "[$(el)] 2/3 bornes $BOUNDS : $NB runs mesurés"
id=0
for e in $BOUNDS; do
  for n in $SIZES_EB; do
    for a in matmul gauss cholesky; do
      for c in zfp sz3; do
        for r in $(seq 1 "$RUNS"); do
          id=$((id+1))
          ./scripts/measure.sh "$OUT/bornes/run_$(printf %05d $id)" -a "$a" -n "$n" -c "$c" -e "$e" \
              -r 1 -T "$MIN_TIME" "${DATA_ARGS[@]}" || echo "  run $id ($a $c n=$n e=$e) : code $?"
          sleep 1
        done
      done
      echo "[$(el)]   e=$e n=$n $a : fait ($id/$NB)"
    done
  done
done

# 3. Gauss régularisé : A + n*I
echo "[$(el)] 3/3 Gauss avec --shift n : $(( 4 * 3 * RUNS )) runs mesurés"
id=0
for n in $SIZES_ALL; do
  for c in none zfp sz3; do
    for r in $(seq 1 "$RUNS"); do
      id=$((id+1))
      ./scripts/measure.sh "$OUT/gauss_shift/run_$(printf %05d $id)" -a gauss -n "$n" -c "$c" -e 1e-4 \
          --shift "$n" -r 1 -T "$MIN_TIME" "${DATA_ARGS[@]}" || echo "  run $id (gauss $c n=$n) : code $?"
      sleep 1
    done
  done
  echo "[$(el)]   n=$n : fait"
done

python3 scripts/summarize.py "$OUT/bornes"
python3 scripts/summarize.py "$OUT/gauss_shift"
# rendre les résultats à l'utilisateur (le script tourne en root)
[[ -n "${SUDO_USER:-}" ]] && chown -R "$SUDO_USER:$(id -gn "$SUDO_USER")" "$OUT" results bin 2>/dev/null
echo "[$(el)] Terminé : $OUT (matmul_check/bench.csv, bornes/summary.csv, gauss_shift/summary.csv)"
