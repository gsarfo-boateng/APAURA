#!/usr/bin/env bash
# Head-to-head on the same simulated genes: run-3seq's default gene test versus the bootstrap.
# Three scenarios (equal, unequal depth, unequal dispersion), STREAMS independent batches each.
#
#   bash tests/validation/run_head_to_head.sh N [OUTDIR]
#   STREAMS=4 GENES=2000 DRAWS=199 (defaults: 8,000 genes per scenario, 20% true changes, 12 JVMs in parallel)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

N=${1:?usage: run_head_to_head.sh N [OUTDIR]}
[[ "$N" =~ ^[0-9]+$ && "$N" -ge 2 ]] || { echo "N must be a whole number >= 2" >&2; exit 2; }
OUT=${2:-$HOME/APAURA_head_to_head_${N}v${N}_$(date +%Y%m%d_%H%M%S)}
STREAMS=${STREAMS:-4}
GENES=${GENES:-2000}
DRAWS=${DRAWS:-199}
mkdir -p "$OUT"
printf 'n\t%s\ndraws\t%s\ngenes\t%s\nstreams\t%s\n' "$N" "$DRAWS" "$GENES" "$STREAMS" > "$OUT/settings.tsv"

[[ "${APAURA_SKIP_BUILD:-0}" == 1 ]] || mvn -B -q -DskipTests package
rm -rf "$OUT/classes"
javac -nowarn -cp target/classes -d "$OUT/classes" tests/validation/*.java
CP="target/classes:$OUT/classes"
git rev-parse HEAD > "$OUT/commit.txt"
java -version 2> "$OUT/java_version.txt"

echo "Running ${N}v${N}: 3 scenarios x $STREAMS batches x $GENES genes into $OUT"
pids=()
for scenario in equal depth disp; do
  for stream in $(seq 1 "$STREAMS"); do
    java -cp "$CP" ThreeSeqHeadToHead "$N" "$scenario" "$GENES" "$DRAWS" "$stream" \
      > "$OUT/${scenario}_${stream}.tsv" 2> "$OUT/${scenario}_${stream}.log" &
    pids+=("$!")
  done
done
for pid in "${pids[@]}"; do wait "$pid"; done

python3 tests/validation/summarise_head_to_head.py "$OUT" | tee "$OUT/summary.txt"
