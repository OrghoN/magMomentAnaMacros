#!/bin/bash
# The MC chain on the collected grid output, in order (plan Steps 6-9, MC only):
#   step6_collect.py  per sample (inventory, checks, parquet into the data area)
#   step6_g3a.py      gate G3a against v1
#   plots_mc.py       MC plots and sideband tables
#   step8_fit.py      binned-fit sensitivity, both estimators
# Runs one thing at a time, under nice (the GPVM is shared). Logs go next to the results.
#
# Usage (from anywhere):  bash nummfit_py/scripts/run_mc_pipeline.sh [SAMPLE ...]
#   no SAMPLE: every sample in SNAPSHOTS.txt that has output on scratch.
#   SKIP_COLLECT=1 reuses the collected samples (e.g. to re-plot).
set -u
HERE=$(cd "$(dirname "$0")/.." && pwd)
PY="$HERE/../../.venv/bin/python -I"
SNAP=/exp/nova/data/users/$USER/nummfit/grid_logs/SNAPSHOTS.txt   # not on /pnfs (write-once)
RES=$HERE/results
mkdir -p "$RES"
LOG=$RES/pipeline_$(date -u +%Y%m%dT%H%M%SZ).log
cd "$HERE" || exit 1
SAMPLES=("$@")
if [ ${#SAMPLES[@]} -eq 0 ]; then
    mapfile -t SAMPLES < <(awk '!/^#/ && NF >= 5 {print $1}' "$SNAP" | sort -u)
fi
{
echo "# run_mc_pipeline.sh $(date -u +%FT%TZ) samples: ${SAMPLES[*]}"
rc=0
if [ "${SKIP_COLLECT:-0}" != 1 ]; then
    for s in "${SAMPLES[@]}"; do
        echo "=== collect $s"
        nice -n 10 $PY scripts/step6_collect.py "$s"; r=$?
        echo "=== collect $s rc=$r (0 complete, 2 usable with gaps, 1 nothing usable)"
        [ $r = 1 ] && rc=1
    done
fi
echo "=== G3a";   nice -n 10 $PY scripts/step6_g3a.py || rc=1
echo "=== plots"; nice -n 10 $PY scripts/plots_mc.py > /dev/null && echo "plots: $RES/plots/plots.md" || { echo "=== plots FAILED"; rc=1; }
echo "=== fit";   nice -n 10 $PY scripts/step8_fit.py || { echo "=== fit FAILED"; rc=1; }
echo "=== done rc=$rc"
exit $rc
} 2>&1 | tee "$LOG"
exit "${PIPESTATUS[0]}"
