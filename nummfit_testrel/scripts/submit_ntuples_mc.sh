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
# It must run INSIDE the release environment (sl7-nova -t), because submit_cafana.py checks the
# tag against $SRT_DIST, which only "setup_nova -r <tag>" sets. On the bare AL9 shell it fails with
# "novasoft location is unspecified, was the ups product setup?" (the 2026-12-08 23:08Z dry runs).
#
#   source /cvmfs/nova.opensciencegrid.org/novasoft/setup/setup_nova.sh
#   TNE=/exp/nova/app/users/oneogi/transformerNuE
#   S=$TNE/magMomentAnaMacros/nummfit_testrel/scripts/submit_ntuples_mc.sh
#   bash $S list                                                # print the samples, submit nothing (no container needed)
#   sl7-nova -t $TNE/testrel_nummfit -- bash $S dry      <sample>  # submit_cafana.py --test: prints the jobsub command only
#   (testsub/real: BLOCKED until Q1 in next_steps.md is answered; there is no jobsub_submit in the container)
#   sl7-nova -t $TNE/testrel_nummfit -- bash $S testsub  <sample>  # --test_submission: ONE job on ONE file; its output goes to
#                                                   #   /pnfs/nova/scratch/users/$USER/test_jobs/<date>_<time>/ (submit_cafana overrides -o)
#   sl7-nova -t $TNE/testrel_nummfit -- bash $S real     <sample>  # the real submission for that sample
#   (<sample> = a name from "list", or "all" for real/dry)
# sl7-nova always exits 0: read the log, not the exit code.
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
# name | SAM definition | NJOBS. Snapshot sizes (2026-12-08): overlay ~14.9k files, nd_nominal 222k,
# nd shifted ~77-79k, mec 7.3k. At <= 20 s/file (G1 timing, incl. the compile) that is <= 20 min,
# <= 74 min, <= 53 min and <= 10 min per job. nd_nominal was 500 (2.5 h/job), now 1000.
SAMPLES="
overlay_nominal         $P.g_${G}_v1_nuone_overlay                     250
overlay_calibup         $P.g_${G}_calibup_v1_nuone_overlay             250
overlay_calibdown       $P.g_${G}_calibdown_v1_nuone_overlay           250
overlay_ckvup           $P.g_${G}_ckvup_v1_nuone_overlay               250
overlay_ckvdown         $P.g_${G}_ckvdown_v1_nuone_overlay             250
overlay_lightlevelup    $P.g_${G}_lightlevelup_v1_nuone_overlay        250
overlay_lightleveldown  $P.g_${G}_lightleveldown_v1_nuone_overlay      250
nd_nominal              $P.a_${G}_v1                                   1000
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

# submit_cafana.py needs the release environment (see the header). Stop here, logged, if it is missing.
if [ "$MODE" != list ] && [ -z "${SRT_DIST:-}" ]; then
    echo "ERROR: SRT_DIST is not set: not inside the release environment. Run this script as"
    echo "  sl7-nova -t $TNE/testrel_nummfit -- bash $(readlink -f "$0") $MODE $WHICH"
    exit 1
fi
# testsub/real execute jobsub_submit. Inside the release container it is NOT on PATH (2026-12-08:
# setup_nova -r N26-12-08 sets up no jobsub), and on the AL9 host submit_cafana.py fails the tag
# check. No supported route is known yet (next_steps.md H5): stop instead of half-running.
if { [ "$MODE" = testsub ] || [ "$MODE" = real ]; } && ! command -v jobsub_submit >/dev/null; then
    echo "ERROR: jobsub_submit is not on PATH in this environment, so '$MODE' cannot submit."
    echo "  Only 'dry' works inside sl7-nova for now; see next_steps.md H5 (open question Q1)."
    exit 1
fi
[ "$MODE" != list ] && echo "# release env: SRT_DIST=$SRT_DIST  submit_cafana.py=$(command -v submit_cafana.py)"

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
    # The jobs read the definition's NEWEST EXISTING SNAPSHOT (-ss -> "cafe -ss"); nothing
    # re-evaluates the definition. Do NOT "samweb take-snapshot" here: these definitions are built
    # on "defname: base_nd_mc_full", so a new snapshot re-runs the query over all ND MC and hangs
    # for many minutes (that was the hang of the 2026-12-08 dry runs). Record the snapshot's file
    # count instead (read-only, seconds), so the merge (Step 6) and any resubmission can check it.
    echo "    counting files in def_snapshot (read-only, timeout 120 s) ..."
    NFILES=$(timeout 120 samweb count-files "def_snapshot $DEF" 2>&1 | tail -1)
    if [[ "$NFILES" =~ ^[0-9]+$ ]] && [ "$NFILES" -gt 0 ]; then
        echo "    def_snapshot files: $NFILES  (=> about $(( (NFILES + NJOBS - 1) / NJOBS )) files per job)"
    else
        echo "    ERROR: no file count for def_snapshot $DEF: '$NFILES'"
        echo "    (check the token: htgettoken; or the definition has no snapshot). Skipping $NAME."
        continue
    fi
    [ "$MODE" = real ] && echo "$NAME $DEF def_snapshot_files=$NFILES njobs=$NJOBS $(date -u +%FT%TZ)" >> "$OUTBASE/SNAPSHOTS.txt"
    echo "    calling submit_cafana.py ($MODE) ..."
    submit_cafana.py -n "$NJOBS" -r "$TAG" --print_jobsub $FLAG -ss \
        -o "$OUT" --user_tarball "$TARBALL" --lib NuMMFit \
        "$MACRO" "$DEF" "ntuple_${NAME}.root" mc
done
