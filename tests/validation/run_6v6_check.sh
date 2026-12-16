#!/usr/bin/env bash
# Is the false-positive excess at 6 vs 6 with unequal dispersion real, and where does it come from?
# Runs fresh null genes (not the pilot's 400) through the moderated DM bootstrap twice on the same
# genes: once given each gene's true precision (oracle), once with the trained prior. Then summarises.
#
#   bash tests/validation/run_6v6_check.sh [OUTDIR]
#   CHUNKS=4 GENES_PER_CHUNK=500 (defaults: 2,000 genes per mode, 8 JVMs in parallel)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

OUT=${1:-$HOME/APAURA_6v6_check_$(date +%Y%m%d_%H%M%S)}
CHUNKS=${CHUNKS:-4}
GENES_PER_CHUNK=${GENES_PER_CHUNK:-500}
mkdir -p "$OUT"

# 1. Build the kernel and the validation programs.
[[ "${APAURA_SKIP_BUILD:-0}" == 1 ]] || mvn -B -q -DskipTests package
rm -rf "$OUT/classes"
javac -nowarn -cp target/classes -d "$OUT/classes" tests/validation/*.java
CP="target/classes:$OUT/classes"
git rev-parse HEAD > "$OUT/commit.txt"
java -version 2> "$OUT/java_version.txt"

# 2. Each mode reads the same fresh gene streams 1..CHUNKS, one JVM per stream.
echo "Running $CHUNKS x $GENES_PER_CHUNK null genes per mode into $OUT"
pids=()
for mode in oracle trained; do
  for stream in $(seq 1 "$CHUNKS"); do
    java -cp "$CP" ModeratedDmBootstrapDiagnostics 6 disp "$GENES_PER_CHUNK" 199 "$mode" "$stream" \
      > "$OUT/${mode}_${stream}.tsv" 2> "$OUT/${mode}_${stream}.log" &
    pids+=("$!")
  done
done
for pid in "${pids[@]}"; do wait "$pid"; done

# 3. Rates, exact intervals, paired comparison and the two decisions.
python3 tests/validation/summarise_null_runs.py "$OUT" | tee "$OUT/summary.txt"
