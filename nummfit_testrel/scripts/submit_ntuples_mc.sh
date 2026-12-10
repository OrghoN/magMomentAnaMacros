#!/bin/bash
# =============================================================================================
# MC ntuple grid round (next_steps.md Step 5). MC ONLY: no data definition appears here, and
# MakeNtuple.C in mc mode aborts on any real-data record.
#
# YOU run this, in your own GPVM login shell on the AL9 HOST (NOT inside the Claude session, and
# NOT inside sl7-nova), after:
#   1. the test release is built and gate G1 passed (run_g1_tests.sh);
#   2. make_tarball.sh has written $TNE/testrel_nummfit.tar.bz2;
#   3. NJOBS below are set from the G1 timing (target <= 2 h per job);
#   4. mark_release.sh has marked the tarball's release (N26-12-08) in the SL7 container.
#   (after ANY tarball rebuild, also run check_tarball_worker.sh: it repeats the worker-node setup
#    on the GPVM and runs one file; it must end WORKER_SIM_OK)
#
# Why step 4: the host's submit_cafana.py checks the tag against $SRT_DIST, which only
# "setup_nova -r <tag>" inside SL7 sets; but jobsub_submit exists only on the host. So the release
# is set up ("marked") in the container, and submission happens on the host. mark_release.sh
# records the container's SRT_DIST with the tag and tarball checksum; this script exports only
# that SRT_DIST, and only if the marker matches the current tag and tarball.
#
#   source /cvmfs/nova.opensciencegrid.org/novasoft/setup/setup_nova.sh
#   TNE=/exp/nova/app/users/oneogi/transformerNuE
#   D=$TNE/magMomentAnaMacros/nummfit_testrel/scripts
#   bash $D/mark_release.sh                     # once, and again after any tarball rebuild
#   bash $D/submit_ntuples_mc.sh list           # print the samples, submit nothing
#   bash $D/submit_ntuples_mc.sh dry     <sample>  # submit_cafana.py --test: prints the jobsub command only
#   bash $D/submit_ntuples_mc.sh testsub <sample>  # --test_submission: ONE job on ONE file; its output goes to
#                                                  #   /pnfs/nova/scratch/users/$USER/test_jobs/<date>_<time>/ (submit_cafana overrides -o)
#   bash $D/submit_ntuples_mc.sh real    <sample>  # the real submission for that sample
#                                                  # (real skips samples already in SNAPSHOTS.txt; FORCE=1 overrides;
#                                                  #  a sample is recorded only after jobsub confirms it)
#   bash $D/submit_ntuples_mc.sh drain   <sample> <job> [<job> ...]
#                                                  # resubmit failed jobs of a real submission (job numbers k
#                                                  #   of k_of_N, from step6_collect.py's drain list). Uses the
#                                                  #   NJOBS recorded in SNAPSHOTS.txt (the stride depends on it),
#                                                  #   and first MOVES those jobs' old outputs to <sample>/failed/
#                                                  #   (dCache files cannot be overwritten). Nothing is deleted.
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
# The submission record. NOT on /pnfs: dCache files are write-once, so ">>" to a file there
# silently loses every line after the first (that happened to Stage 3b, 2026-12-10; the record was
# rebuilt from its log). One line per real submission:
#   <sample> <definition> def_snapshot_files=<n> njobs=<n> <UTC time> cluster=<id>
SNAPF=/exp/nova/data/users/oneogi/nummfit/grid_logs/SNAPSHOTS.txt

P=prod_caf_R20-11-25-prod5.1reco
G=nd_genie_N1810j0211a_nonswap_fhc_nova_v08_full
MEC=YiwenXiao_NueCCMEC_Single_NJobs7500_CAF_NonSwap
# name | SAM definition | NJOBS. Snapshot sizes (2026-12-08): overlay ~14.9k files, nd_nominal 222k,
# nd shifted ~77-79k, mec 7.3k. The pilot (overlay_nominal, 250 jobs, 2026-12-10) measured the real
# grid rate: 47 s of wall time per file at the median, 65 s at the 90th percentile, 90 s at worst
# (I/O-bound: 13 s of CPU per file). Jobs have a 3 h expected lifetime (submit_cafana.py default);
# past it they are held and restarted. So no job reads more than ~80 files: <= ~1.5 h at the 90th
# percentile, ~2 h at worst. Hence nd_nominal 3000 jobs (74 files; was 1000 = 222 files, ~2.9 h at
# the median) and ND shifted 1000 each (<= 79 files; was 500). Overlay (60 files) and MEC (29) unchanged.
SAMPLES="
overlay_nominal         $P.g_${G}_v1_nuone_overlay                     250
overlay_calibup         $P.g_${G}_calibup_v1_nuone_overlay             250
overlay_calibdown       $P.g_${G}_calibdown_v1_nuone_overlay           250
overlay_ckvup           $P.g_${G}_ckvup_v1_nuone_overlay               250
overlay_ckvdown         $P.g_${G}_ckvdown_v1_nuone_overlay             250
overlay_lightlevelup    $P.g_${G}_lightlevelup_v1_nuone_overlay        250
overlay_lightleveldown  $P.g_${G}_lightleveldown_v1_nuone_overlay      250
nd_nominal              $P.a_${G}_v1                                   3000
nd_calibup              $P.e_${G}_calibup_v1_batch2                    1000
nd_calibdown            $P.e_${G}_calibdown_v1_batch2                  1000
nd_ckvup                $P.f_${G}_ckvup_v1_batch2                      1000
nd_ckvdown              $P.f_${G}_ckvdown_v1_batch2                    1000
nd_lightlevelup         $P.g_${G}_lightlevelup_v1_batch2               1000
nd_lightleveldown       $P.g_${G}_lightleveldown_v1_batch2             1000
nd_calibshape           $P.f_${G}_calibshape_v1_batch2                 1000
nd_detectorageing       $P.f_${G}_detectorageing_v1_batch2             1000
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

MODE=${1:-list}; WHICH=${2:-}; shift $(( $# < 2 ? $# : 2 )); DRAIN_JOBS="$*"
[ "$TAG" = UNSET ] && [ "$MODE" != list ] && { echo "no pinned tag in testrel_nummfit/.base_release_tag_pinned"; exit 1; }
[ "$MODE" != list ] && [ -z "$WHICH" ] && { echo "give a sample name (or all)"; exit 1; }
[ "$MODE" = testsub ] && [ "$WHICH" = all ] && { echo "testsub one sample at a time"; exit 1; }
[ "$MODE" = drain ] && { [ "$WHICH" = all ] || [ -z "$DRAIN_JOBS" ]; } && { echo "drain: one sample and at least one job number"; exit 1; }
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

# Host route (see the header): refuse inside the container, load SRT_DIST from the release marker.
if [ "$MODE" != list ]; then
    if [ -n "${SRT_PRIVATE_CONTEXT:-}" ] || grep -qs "release 7" /etc/redhat-release; then
        echo "ERROR: run this on the AL9 host, not inside sl7-nova (there is no jobsub_submit in the container)."
        exit 1
    fi
    MARK=/exp/nova/data/users/oneogi/nummfit/grid_logs/release_mark.env
    MSG="run: bash $(dirname "$(readlink -f "$0")")/mark_release.sh"
    [ -f "$MARK" ] && [ "$(tail -1 "$MARK")" = MARK_OK ] || { echo "ERROR: no complete release marker $MARK; $MSG"; exit 1; }
    M_TAG=$(sed -n 's/^TAG=//p' "$MARK"); M_SHA=$(sed -n 's/^TARBALL_SHA256=//p' "$MARK")
    M_SRT=$(sed -n 's/^SRT_DIST=//p' "$MARK")
    [ "$M_TAG" = "$TAG" ] || { echo "ERROR: marker is for tag '$M_TAG', the pinned tag is $TAG; $MSG"; exit 1; }
    [ "$M_SHA" = "$(sha256sum "$TARBALL" | cut -c1-64)" ] || { echo "ERROR: marker is for another tarball (rebuilt?); $MSG"; exit 1; }
    [ -d "$M_SRT/releases/$TAG" ] || { echo "ERROR: $M_SRT/releases/$TAG no longer exists"; exit 1; }
    export SRT_DIST=$M_SRT
    echo "# release marker: $(grep -E '^(TAG|MARKED_AT|MARKED_ON)=' "$MARK" | tr '\n' ' ')"
    command -v submit_cafana.py >/dev/null || { echo "ERROR: submit_cafana.py not on PATH: source setup_nova.sh first"; exit 1; }
    if { [ "$MODE" = testsub ] || [ "$MODE" = real ] || [ "$MODE" = drain ]; } && ! command -v jobsub_submit >/dev/null; then
        echo "ERROR: jobsub_submit is not on PATH, so '$MODE' cannot submit."; exit 1
    fi
    echo "# release env: SRT_DIST=$SRT_DIST  submit_cafana.py=$(command -v submit_cafana.py)  NOVAGRIDUTILS_DIR=${NOVAGRIDUTILS_DIR:-<unset>}"
    echo "#   jobsub_submit=$(command -v jobsub_submit || echo '<none>')"
fi

echo "$SAMPLES" | while read -r NAME DEF NJOBS; do
    [ -z "$NAME" ] && continue
    if [ "$MODE" = list ]; then printf "%-24s %4s jobs  %s\n" "$NAME" "$NJOBS" "$DEF"; continue; fi
    [ "$WHICH" != all ] && [ "$WHICH" != "$NAME" ] && continue
    case $MODE in
        dry)     FLAG=--test ;;
        testsub) FLAG=--test_submission ;;
        real)    FLAG= ;;
        drain)   FLAG= ;;
        *) echo "mode must be list|dry|testsub|real|drain"; exit 1 ;;
    esac
    if [ "$MODE" = drain ]; then
        REC=$(grep "^$NAME " "$SNAPF" 2>/dev/null | tail -1)
        [ -z "$REC" ] && { echo "ERROR: $NAME was never submitted (not in SNAPSHOTS.txt)"; exit 1; }
        NJOBS=$(echo "$REC" | sed -n 's/.*njobs=\([0-9]*\).*/\1/p')
        OUT=$OUTBASE/$NAME
        FLAG=""
        mkdir -p "$OUT/failed"
        for k in $DRAIN_JOBS; do
            [[ "$k" =~ ^[0-9]+$ ]] && [ "$k" -ge 1 ] && [ "$k" -le "$NJOBS" ] || { echo "ERROR: bad job number '$k' (1..$NJOBS)"; exit 1; }
            for f in "$OUT"/ntuple_${NAME}.${k}_of_${NJOBS}.root "$OUT"/*.${k}_of_${NJOBS}.log.txt; do
                [ -e "$f" ] && { echo "    moving aside: $f -> $OUT/failed/"; mv "$f" "$OUT/failed/"; }
            done
        done
        FLAG="--drain $DRAIN_JOBS"    # one --drain with every job number (argparse nargs='*': a repeated flag keeps only the last)
        echo "=== $NAME (drain): jobs $DRAIN_JOBS of $NJOBS (NJOBS from SNAPSHOTS.txt) -> $OUT"
        submit_cafana.py -n "$NJOBS" -r "$TAG" --print_jobsub $FLAG -ss \
            -o "$OUT" --user_tarball "$TARBALL" --lib NuMMFit \
            "$MACRO" "$DEF" "ntuple_${NAME}.root" mc
        continue
    fi
    # real: never submit a sample twice by accident. SNAPSHOTS.txt records every real submission;
    # a sample already in it is skipped (so "real all" after a pilot sample submits only the rest).
    # FORCE=1 overrides, for a deliberate full resubmission (not for --drain recovery).
    if [ "$MODE" = real ] && grep -q "^$NAME " "$SNAPF" 2>/dev/null && [ "${FORCE:-0}" != 1 ]; then
        echo "=== $NAME: already submitted ($(grep "^$NAME " "$SNAPF" | tail -1 | awk '{print $5}')); skipped (FORCE=1 to resubmit)"
        continue
    fi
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
    echo "    calling submit_cafana.py ($MODE) ..."
    if [ "$MODE" != real ]; then
        submit_cafana.py -n "$NJOBS" -r "$TAG" --print_jobsub $FLAG -ss \
            -o "$OUT" --user_tarball "$TARBALL" --lib NuMMFit \
            "$MACRO" "$DEF" "ntuple_${NAME}.root" mc
        continue
    fi
    # real: record the sample in SNAPSHOTS.txt only once jobsub confirms the submission, so a
    # failed submission (expired token, jobsub error) is retried by simply rerunning "real all".
    SUBOUT=$(mktemp)
    submit_cafana.py -n "$NJOBS" -r "$TAG" --print_jobsub $FLAG -ss \
        -o "$OUT" --user_tarball "$TARBALL" --lib NuMMFit \
        "$MACRO" "$DEF" "ntuple_${NAME}.root" mc 2>&1 | tee "$SUBOUT"
    SUBRC=${PIPESTATUS[0]}
    if [ "$SUBRC" = 0 ] && grep -q "^$NJOBS job(s) submitted to cluster" "$SUBOUT"; then
        CLUSTER=$(sed -n "s/^$NJOBS job(s) submitted to cluster \([0-9]*\)\..*/\1/p" "$SUBOUT" | tail -1)
        REC="$NAME $DEF def_snapshot_files=$NFILES njobs=$NJOBS $(date -u +%FT%TZ) cluster=$CLUSTER"
        echo "$REC" >> "$SNAPF"
        if grep -qxF "$REC" "$SNAPF"; then
            echo "    recorded in $SNAPF"
        else
            echo "    ERROR: submitted (cluster $CLUSTER) but the record did not land in $SNAPF."
            echo "    Add this line to it by hand, or 'real all' would submit $NAME again:"
            echo "    $REC"
        fi
    else
        echo "    ERROR: submission of $NAME not confirmed (rc=$SUBRC, no '$NJOBS job(s) submitted to cluster');"
        echo "    NOT recorded in SNAPSHOTS.txt. Check jobsub_q for stray jobs, then rerun 'real $NAME'."
    fi
    rm -f "$SUBOUT"
done
