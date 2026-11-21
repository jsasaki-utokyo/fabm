#!/bin/bash
# Transport tests of the FABM box driver: generate synthetic operators, run every case, check the results.
# Usage: run_tests.sh FABM_BOX_BINARY OUTDIR [PYTHON]
# Site-neutral body; a scheduler wrapper (e.g. TB-FVCOM box-ersem/jobs/genkai/box_tests.pjsub) only adds the header.
set -uo pipefail
BIN=${1:?usage: run_tests.sh FABM_BOX_BINARY OUTDIR [PYTHON]}
OUT=${2:?usage: run_tests.sh FABM_BOX_BINARY OUTDIR [PYTHON]}
PY=${3:-python3}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$OUT"
cd "$OUT" || exit 1
"$PY" "$HERE/make_cases.py" . || exit 1
status=0
for cfg in closed3x4_twoway closed3x4_net positivity open_uniform_twoway open_uniform_net twobox_twoway twobox_net \
           column_diff column_adv sinking; do
  if "$BIN" "$cfg.nml" > "$cfg.log" 2>&1; then
    echo "ran $cfg: $(grep -E 'transport: record pieces' "$cfg.log")"
  else
    echo "RUN FAILED: $cfg (see $OUT/$cfg.log)"; tail -5 "$cfg.log"; status=1
  fi
done
"$PY" "$HERE/check_cases.py" . || status=1
exit $status
