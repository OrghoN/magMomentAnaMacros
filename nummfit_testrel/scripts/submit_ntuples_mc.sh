#!/bin/bash
# =============================================================================================
# MC ntuple grid round (next_steps.md Step 5). MC ONLY: no data definition appears here, and
# MakeNtuple.C in mc mode aborts on any real-data record.
#
# YOU run this, in your own GPVM login shell (NOT inside the Claude session), after:
#   1. the test release is built and gate G1 passed (run_g1_tests.sh);
#   2. make_tarball.sh has written $TNE/testrel_nummfit.tar.bz2;
#   3. NJOBS below are set from the G1 timing (target <= 2 h per job).
#
#   source /cvmfs/nova.opensciencegrid.org/novasoft/setup/setup_nova.sh
#   bash submit_ntuples_mc.sh list                 # print the samples, submit nothing
#   bash submit_ntuples_mc.sh dry      <sample>    # submit_cafana.py --test: prints the jobsub command only
#   bash submit_ntuples_mc.sh testsub  <sample>    # --test_submission: ONE job on ONE file
#   bash submit_ntuples_mc.sh real     <sample>    # the real submission for that sample
#   (<sample> = a name from "list", or "all" for real/dry)
#
# Every run except "list" writes its full output to
#   /exp/nova/data/users/oneogi/nummfit/grid_logs/<mode>_<sample>_<UTC time>.log
# Do "dry" first and ask Claude to check that log; then "testsub" (Claude checks its log and the
# test-job output: model loaded, N0 filled, TotalPOT > 0, no auth errors) before any "real".
# =============================================================================================
set -u
TNE=/exp/nova/app/users/oneogi/transformerNuE
TAG=$(cat $TNE/testrel_nummfit/.base_release_tag_pinned 2>/dev/null || echo UNSET)
TARBALL=$TNE/testrel_nummfit.tar.bz2
MACRO=$TNE/testrel_nummfit/NuMMFit/macros/MakeNtuple.C
OUTBASE=/pnfs/nova/scratch/users/$USER/nummfit/mc

P=prod_caf_R20-11-25-prod5.1reco
G=nd_genie_N1810j0211a_nonswap_fhc_nova_v08_full
MEC=YiwenXiao_NueCCMEC_Single_NJobs7500_CAF_NonSwap
# name | SAM definition | NJOBS (provisional, from the CSV extraction rounds; reset from G1 timing)
SAMPLES="
overlay_nominal         $P.g_${G}_v1_nuone_overlay                     250
overlay_calibup         $P.g_${G}_calibup_v1_nuone_overlay             250
overlay_calibdown       $P.g_${G}_calibdown_v1_nuone_overlay           250
overlay_ckvup           $P.g_${G}_ckvup_v1_nuone_overlay               250
overlay_ckvdown         $P.g_${G}_ckvdown_v1_nuone_overlay             250
overlay_lightlevelup    $P.g_${G}_lightlevelup_v1_nuone_overlay        250
overlay_lightleveldown  $P.g_${G}_lightleveldown_v1_nuone_overlay      250
nd_nominal              $P.a_${G}_v1                                   500
nd_calibup              $P.e_${G}_calibup_v1_batch2                    500
nd_calibdown            $P.e_${G}_calibdown_v1_batch2                  500
nd_ckvup                $P.f_${G}_ckvup_v1_batch2                      500
nd_ckvdown              $P.f_${G}_ckvdown_v1_batch2                    500
nd_lightlevelup         $P.g_${G}_lightlevelup_v1_batch2               500
nd_lightleveldown       $P.g_${G}_lightleveldown_v1_batch2             500
nd_calibshape           $P.f_${G}_calibshape_v1_batch2                 500
nd_detectorageing       $P.f_${G}_detectorageing_v1_batch2             500
mec_nominal             ${MEC}_filematch                               250
mec_calibup             ${MEC}_CalibUp_Combined_240124_filematch       250
mec_calibdown           ${MEC}_CalibDown_Combined_240124_filematch     250
mec_ckvup               ${MEC}_CkvUp_Combined_240124_filematch         250
mec_ckvdown             ${MEC}_CkvDown_Combined_240124_filematch       250
mec_llup                ${MEC}_LLUp_Combined_240124_filematch          250
mec_lldown              ${MEC}_LLDown_Combined_240124_filematch        250
mec_calibshape          ${MEC}_CalibShape_Combined_240124_filematch    250
mec_aging               ${MEC}_Aging_Combined_240124_filematch         250
"

MODE=${1:-list}; WHICH=${2:-}
[ "$TAG" = UNSET ] && [ "$MODE" != list ] && { echo "no pinned tag in testrel_nummfit/.base_release_tag_pinned"; exit 1; }
[ "$MODE" != list ] && [ -z "$WHICH" ] && { echo "give a sample name (or all)"; exit 1; }
[ "$MODE" = testsub ] && [ "$WHICH" = all ] && { echo "testsub one sample at a time"; exit 1; }
[ "$MODE" != list ] && [ ! -f "$TARBALL" ] && { echo "missing $TARBALL (run make_tarball.sh)"; exit 1; }

# Every dry/testsub/real run is logged automatically (screen output too), so Claude can check it:
#   /exp/nova/data/users/oneogi/nummfit/grid_logs/<mode>_<sample>_<UTC time>.log
if [ "$MODE" != list ]; then
    LOGDIR=/exp/nova/data/users/oneogi/nummfit/grid_logs
    mkdir -p "$LOGDIR"
    LOG=$LOGDIR/${MODE}_${WHICH}_$(date -u +%Y%m%dT%H%M%SZ).log
    exec > >(tee -a "$LOG") 2>&1
    echo "# submit_ntuples_mc.sh $MODE $WHICH  $(date -u +%FT%TZ)  user=$USER host=$(hostname)"
    echo "# tag=$TAG  tarball=$TARBALL  sha256=$(sha256sum "$TARBALL" | cut -c1-64)"
    echo "# expected sha256 (make_tarball.sh): $(cut -c1-64 "$TARBALL.sha256" 2>/dev/null)"
    echo "# log: $LOG"
fi

echo "$SAMPLES" | while read -r NAME DEF NJOBS; do
    [ -z "$NAME" ] && continue
    if [ "$MODE" = list ]; then printf "%-24s %4s jobs  %s\n" "$NAME" "$NJOBS" "$DEF"; continue; fi
    [ "$WHICH" != all ] && [ "$WHICH" != "$NAME" ] && continue
    case $MODE in
        dry)     FLAG=--test ;;
        testsub) FLAG=--test_submission ;;
        real)    FLAG= ;;
        *) echo "mode must be list|dry|testsub|real"; exit 1 ;;
    esac
    OUT=$OUTBASE/$NAME
    mkdir -p "$OUT" && chmod g+w "$OUT"
    echo "=== $NAME ($MODE): $DEF, $NJOBS jobs -> $OUT"
    # snapshot recorded so a resubmission can be checked against the same files
    SNAP=$(samweb take-snapshot "$DEF" 2>/dev/null)
    [ "$MODE" = real ] && echo "$NAME $DEF snapshot=$SNAP $(date -u +%FT%TZ)" >> "$OUTBASE/SNAPSHOTS.txt"
    submit_cafana.py -n "$NJOBS" -r "$TAG" --print_jobsub $FLAG \
        -o "$OUT" --user_tarball "$TARBALL" --lib NuMMFit \
        "$MACRO" "$DEF" "ntuple_${NAME}.root" mc
done
