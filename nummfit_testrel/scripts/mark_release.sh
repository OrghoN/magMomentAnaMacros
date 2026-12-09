#!/bin/bash
# =============================================================================================
# Mark the release for grid submission from the AL9 GPVM host (next_steps.md H5).
#
# The submission route: set the release up in the SL7 container, exit, then submit from the host.
# This automates the container part. It does NOT create a release: it uses the existing test
# release testrel_nummfit, whose base (N26-12-08) is the one the grid tarball was built against.
#
# Run in your own GPVM login shell. The marker is a file, so one run holds across shells; rerun
# only when the tarball is rebuilt (submit_ntuples_mc.sh refuses a marker for another tarball):
#   source /cvmfs/nova.opensciencegrid.org/novasoft/setup/setup_nova.sh
#   bash $TNE/magMomentAnaMacros/nummfit_testrel/scripts/mark_release.sh
#
# What it does:
#   1. on the host: reads the base release from the tarball itself, the pinned tag and
#      testrel_nummfit/.base_release, and stops unless all three agree;
#   2. runs "sl7-nova -t testrel_nummfit -- bash <this script> --inside", which sets up that
#      release (setup_nova -r <tag>, srt_setup -a) and checks the release environment matches;
#   3. inside, writes the marker file $MARK (tag, SRT_DIST, tarball sha256, time, MARK_OK);
#   4. back on the host: sl7-nova always exits 0, so it checks the marker was written by THIS
#      run and ends in MARK_OK.
# submit_ntuples_mc.sh (on the host) reads only SRT_DIST from the marker, and refuses to run if
# the marker is missing, is for another tag, or for another tarball.
# Full output: /exp/nova/data/users/oneogi/nummfit/grid_logs/mark_release_<UTC time>.log
# =============================================================================================
set -u
TNE=/exp/nova/app/users/oneogi/transformerNuE
TR=$TNE/testrel_nummfit
TARBALL=$TNE/testrel_nummfit.tar.bz2
LOGDIR=/exp/nova/data/users/oneogi/nummfit/grid_logs
MARK=$LOGDIR/release_mark.env
SELF=$(readlink -f "$0")

# ---------------------------------------------------------------------------- inside SL7
if [ "${1:-}" = --inside ]; then
    TMPMARK=$2; TAG=$3; SHA=$4
    fail() { echo "MARK FAILED (inside): $*"; exit 1; }
    echo "# inside sl7: $(cat /etc/redhat-release 2>/dev/null)"
    echo "#   SRT_DIST=${SRT_DIST:-<unset>}"
    echo "#   SRT_BASE_RELEASE=${SRT_BASE_RELEASE:-<unset>}"
    echo "#   SRT_PRIVATE_CONTEXT=${SRT_PRIVATE_CONTEXT:-<unset>}"
    [ -n "${SRT_DIST:-}" ] || fail "SRT_DIST unset: the release was not set up"
    [ "${SRT_BASE_RELEASE:-}" = "$TAG" ] || fail "SRT_BASE_RELEASE='${SRT_BASE_RELEASE:-}' is not the tarball's tag $TAG"
    [ "$(readlink -f "${SRT_PRIVATE_CONTEXT:-/nonexistent}")" = "$(readlink -f "$TR")" ] \
        || fail "SRT_PRIVATE_CONTEXT is not $TR"
    [ -d "$SRT_DIST/releases/$TAG" ] || fail "$SRT_DIST/releases/$TAG does not exist"
    {
        echo "TAG=$TAG"
        echo "SRT_DIST=$SRT_DIST"
        echo "TARBALL_SHA256=$SHA"
        echo "MARKED_AT=$(date -u +%FT%TZ)"
        echo "MARKED_ON=$(hostname)"
        echo "MARK_OK"
    } > "$TMPMARK" || fail "cannot write $TMPMARK"
    echo "# marker written inside the container"
    exit 0
fi

# ---------------------------------------------------------------------------- host
mkdir -p "$LOGDIR"
LOG=$LOGDIR/mark_release_$(date -u +%Y%m%dT%H%M%SZ).log
exec > >(tee -a "$LOG") 2>&1
echo "# mark_release.sh  $(date -u +%FT%TZ)  user=$USER host=$(hostname)  log: $LOG"
fail() { echo "MARK FAILED: $*"; echo "# the previous marker (if any) is left unchanged: $MARK"; exit 1; }

[ -z "${SRT_PRIVATE_CONTEXT:-}${SRT_DIST:-}" ] || fail "run this on the AL9 host, not inside sl7-nova"
command -v sl7-nova >/dev/null || fail "sl7-nova not on PATH: source /cvmfs/nova.opensciencegrid.org/novasoft/setup/setup_nova.sh first"
[ -f "$TARBALL" ] || fail "missing $TARBALL (make_tarball.sh)"

# The release the tarball was built from: its own .base_release, which must match the test release.
TAR_TAG=$(tar -xjOf "$TARBALL" ./.base_release 2>/dev/null | tr -d '[:space:]')   # release contents at the top (make_tarball.sh)
PIN_TAG=$(tr -d '[:space:]' < "$TR/.base_release_tag_pinned" 2>/dev/null)
TR_TAG=$(tr -d '[:space:]' < "$TR/.base_release" 2>/dev/null)
SHA=$(sha256sum "$TARBALL" | cut -c1-64)
EXP_SHA=$(cut -c1-64 "$TARBALL.sha256" 2>/dev/null)
echo "# tarball: $TARBALL"
echo "#   sha256 $SHA  (make_tarball.sh recorded: ${EXP_SHA:-<none>})"
echo "#   base release in tarball: ${TAR_TAG:-<none>}; pinned: ${PIN_TAG:-<none>}; testrel .base_release: ${TR_TAG:-<none>}"
[ -n "$TAR_TAG" ] || fail "no .base_release in the tarball"
[ "$TAR_TAG" = "$PIN_TAG" ] && [ "$TAR_TAG" = "$TR_TAG" ] || fail "the tags disagree"
[ "$SHA" = "$EXP_SHA" ] || fail "tarball sha256 differs from $TARBALL.sha256"

TMPMARK=$LOGDIR/.release_mark.$$.tmp
rm -f "$TMPMARK"
echo "# sl7-nova -t $TR (setup_nova -r $TAR_TAG; about a minute) ..."
sl7-nova -t "$TR" -- bash "$SELF" --inside "$TMPMARK" "$TAR_TAG" "$SHA"
# sl7-nova always exits 0: trust only the marker this run wrote.
[ -f "$TMPMARK" ] && [ "$(tail -1 "$TMPMARK")" = MARK_OK ] || { rm -f "$TMPMARK"; fail "the container step did not write a complete marker (see above)"; }
mv -f "$TMPMARK" "$MARK"
echo "# release marked: $MARK"
sed 's/^/#   /' "$MARK"
echo "# now submit from this host shell, e.g.: bash $(dirname "$SELF")/submit_ntuples_mc.sh dry overlay_nominal"
