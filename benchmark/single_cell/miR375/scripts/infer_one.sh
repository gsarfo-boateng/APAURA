#!/bin/bash
set -euo pipefail

PKL="$1"
NAME=$(basename "$PKL" .input.pkl)
RESULT="$OUT/pkl_output/$NAME.res.pkl"
DONE="$OUT/logs/$NAME.done"

if [[ -s "$RESULT" && -f "$DONE" ]]; then
    echo "Already completed: $NAME"
    exit 0
fi

export TI_CPU_MAX_NUM_THREADS=4
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONUNBUFFERED=1

/usr/bin/time -l scape infer_pa \
    --pkl_input_file "$PKL" \
    --output_dir "$OUT" \
    --toml_para_file "$OUT/parameters.toml" \
    > "$OUT/logs/$NAME.log" 2>&1

test -s "$RESULT"

touch "$DONE"

echo "Completed: $NAME"
