#!/usr/bin/env bash
# Fresh-gene null check for the moderated DM bootstrap at one design.
# Runs fresh null genes (not the pilot's 400) twice on the same genes: once given each gene's
# true precision (oracle), once with the trained prior. Then summarises.
#
#   bash tests/validation/run_null_check.sh N SCENARIO [OUTDIR]
#   N: replicates per group (2, 3, 6, 10, ...)   SCENARIO: equal | depth | disp
#   CHUNKS=4 GENES_PER_CHUNK=500 (defaults: 2,000 genes per mode, 8 JVMs in parallel)
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"

N=${1:?usage: run_null_check.sh N SCENARIO [OUTDIR]}
SCENARIO=${2:?usage: run_null_check.sh N SCENARIO [OUTDIR]}
[[ "$N" =~ ^[0-9]+$ && "$N" -ge 2 ]] || { echo "N must be a whole number >= 2" >&2; exit 2; }
case "$SCENARIO" in equal|depth|disp) ;; *) echo "SCENARIO must be equal, depth or disp" >&2; exit 2;; esac

OUT=${3:-$HOME/APAURA_null_${N}v${N}_${SCENARIO}_$(date +%Y%m%d_%H%M%S)}
CHUNKS=${CHUNKS:-4}
GENES_PER_CHUNK=${GENES_PER_CHUNK:-500}
mkdir -p "$OUT"
printf 'n\t%s\nscenario\t%s\ndraws\t199\n' "$N" "$SCENARIO" > "$OUT/settings.tsv"

# 1. Build the kernel and the validation programs.
[[ "${APAURA_SKIP_BUILD:-0}" == 1 ]] || mvn -B -q -DskipTests package
rm -rf "$OUT/classes"
javac -nowarn -cp target/classes -d "$OUT/classes" tests/validation/*.java
CP="target/classes:$OUT/classes"
git rev-parse HEAD > "$OUT/commit.txt"
java -version 2> "$OUT/java_version.txt"

# 2. Each mode reads the same fresh gene streams 1..CHUNKS, one JVM per stream.
echo "Running ${N}v${N} $SCENARIO: $CHUNKS x $GENES_PER_CHUNK null genes per mode into $OUT"
pids=()
for mode in oracle trained; do
  for stream in $(seq 1 "$CHUNKS"); do
    java -cp "$CP" ModeratedDmBootstrapDiagnostics "$N" "$SCENARIO" "$GENES_PER_CHUNK" 199 "$mode" "$stream" \
      > "$OUT/${mode}_${stream}.tsv" 2> "$OUT/${mode}_${stream}.log" &
    pids+=("$!")
  done
done
for pid in "${pids[@]}"; do wait "$pid"; done

# 3. Rates, exact intervals, paired comparison and the verdicts.
python3 tests/validation/summarise_null_runs.py "$OUT" | tee "$OUT/summary.txt"
