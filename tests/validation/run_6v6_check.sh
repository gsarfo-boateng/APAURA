#!/usr/bin/env bash
# The 6v6 unequal-dispersion check, kept under its original name: bash tests/validation/run_6v6_check.sh [OUTDIR]
exec bash "$(dirname "$0")/run_null_check.sh" 6 disp "$@"
