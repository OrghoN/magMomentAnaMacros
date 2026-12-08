#!/bin/bash
# Gate G1 single-file tests (next_steps.md Step 4), one at a time, MC only. Run INSIDE the container:
#   sl7-nova -t $TNE/testrel_nummfit -- bash $TNE/magMomentAnaMacros/nummfit_testrel/scripts/run_g1_tests.sh [test]
# test = guard | overlay | nd | mec | datamode_on_mc | all   (default all)
# Outputs: $OUT/<test>.root and <test>.log, with /usr/bin/time -v (time per file, peak memory).
# One input FILE per test: the first file of each definition (samweb), opened over xrootd.
set -u
SRC=$(cd "$(dirname "$0")/.." && pwd)
OUT=${G1_OUT:-/exp/nova/data/users/oneogi/nummfit/g1}   # data area (app is near quota)
MACRO=$SRT_PRIVATE_CONTEXT/NuMMFit/macros/MakeNtuple.C
mkdir -p "$OUT"
declare -A DEF=(
  [overlay]=prod_caf_R20-11-25-prod5.1reco.g_nd_genie_N1810j0211a_nonswap_fhc_nova_v08_full_v1_nuone_overlay
  [nd]=prod_caf_R20-11-25-prod5.1reco.a_nd_genie_N1810j0211a_nonswap_fhc_nova_v08_full_v1
  [mec]=YiwenXiao_NueCCMEC_Single_NJobs7500_CAF_NonSwap_filematch
)
first_file_url() {
    # A bare root:// URL (no wildcard) is taken by CAFAna as a SAM *definition name* and aborts;
    # pass a SAM query instead (has a space), which CAFAna resolves and opens over xrootd.
    local f; f=$(samweb list-definition-files "$1" | sort | head -1) || return 1
    [ -n "$f" ] || return 1
    echo "file_name $f"
}
run_one() {  # name mode [regions]
    local name=$1 mode=$2 regions=${3:-} src=$1
    [ "$name" = datamode_on_mc ] && src=overlay
    local url; url=$(first_file_url "${DEF[$src]}") || { echo "$name: samweb failed"; return 1; }
    echo "$name: $url" | tee "$OUT/$name.log"
    if [ "$mode" = mc ]; then
        /usr/bin/time -v cafe -bq --lib NuMMFit "$MACRO" "$url" "$OUT/$name.root" mc >> "$OUT/$name.log" 2>&1
    else
        /usr/bin/time -v cafe -bq --lib NuMMFit "$MACRO" "$url" "$OUT/$name.root" data "$regions" >> "$OUT/$name.log" 2>&1
    fi
    local rc=$?; echo "$name: exit $rc"; tail -3 "$OUT/$name.log"; return $rc
}
T=${1:-all}
rc=0
if [ "$T" = guard ] || [ "$T" = all ]; then bash "$SRC/scripts/test_blind_guard.sh" || rc=1; fi
for t in overlay nd mec; do
    if [ "$T" = $t ] || [ "$T" = all ]; then run_one $t mc || rc=1; fi
done
if [ "$T" = datamode_on_mc ] || [ "$T" = all ]; then
    run_one datamode_on_mc data "SB_E,SB_THETA,SB_PI,SB_NUONE,SB_F,SB_THETA_V1,SB_H" || rc=1
fi
echo "run_g1_tests: done, rc=$rc; outputs in $OUT"
exit $rc
