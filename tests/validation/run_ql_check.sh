#!/usr/bin/env bash
# Quasi-likelihood F test versus the chi-square moderated DM LRT on the same simulated genes.
#   bash tests/validation/run_ql_check.sh [OUTDIR]
#   SIZES="2 3 6" SCENARIOS="equal depth disp both" STREAMS=4 FIRST_STREAM=1 GENES=2000 JOBS=4
#   3'-seq-like depth: SCENARIOS="deep deepdisp deepboth"; non-DM compositions: SCENARIOS="lnorm lnormdisp lnormdeep lnormdeepdisp"
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
OUT=${1:-$HOME/APAURA_ql_check_$(date +%Y%m%d_%H%M%S)}
SIZES=${SIZES:-"2 3 6"}; SCENARIOS=${SCENARIOS:-"equal depth disp both"}
STREAMS=${STREAMS:-4}; FIRST=${FIRST_STREAM:-1}; GENES=${GENES:-2000}; JOBS=${JOBS:-4}
mkdir -p "$OUT"
[[ "${APAURA_SKIP_BUILD:-0}" == 1 ]] || mvn -B -q -DskipTests package
rm -rf "$OUT/classes"; javac -nowarn -cp target/classes -d "$OUT/classes" tests/validation/*.java
CP="target/classes:$OUT/classes"; git rev-parse HEAD > "$OUT/commit.txt"
export CP OUT GENES
for n in $SIZES; do for s in $SCENARIOS; do for b in $(seq "$FIRST" $((FIRST + STREAMS - 1))); do
  echo "$n $s $b"
done; done; done | xargs -P "$JOBS" -n 3 bash -c 'java -cp "$CP" QlHeadToHead "$1" "$2" "$GENES" "$3" > "$OUT/$1_$2_$3.tsv" 2> "$OUT/$1_$2_$3.log"' _
python3 tests/validation/summarise_ql.py "$OUT" | tee "$OUT/summary.txt"
