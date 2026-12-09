# =============================================================================================
# Simulate what cafe_grid_script.sh does with the grid tarball on a worker, on the GPVM, before
# any grid job is spent (added after the 2026-12-08 test jobs failed: log entry 17).
#
#   source /cvmfs/nova.opensciencegrid.org/novasoft/setup/setup_nova.sh
#   S=$TNE/magMomentAnaMacros/nummfit_testrel/scripts/check_tarball_worker.sh
#   sl7-nova -r N26-12-08 -- source $S        # -r (base release only), and SOURCE: srt_setup is a shell function
#
# Steps, as on the worker: unpack the tarball into a fresh directory; with only the base release
# set up, cd there and, if GNUmakefile is at the top, "srt_setup -a"; then run the job's cafe
# command (--lib NuMMFit, mc mode) on ONE input file: the same overlay file as the G1 test, so
# the output can be compared with nummfit/g1/overlay.root.
# sl7-nova always exits 0: the last line of the log is WORKER_SIM_OK or WORKER_SIM_FAILED.
# Output: /exp/nova/data/users/oneogi/nummfit/checks/worker_sim_<UTC time>/  (log, ntuple)
# =============================================================================================
check_tarball_worker_main() {
    local TNE=/exp/nova/app/users/oneogi/transformerNuE
    local TARBALL=$TNE/testrel_nummfit.tar.bz2
    local W=/exp/nova/data/users/oneogi/nummfit/checks/worker_sim_$(date -u +%Y%m%dT%H%M%SZ)
    local FILE="file_name neardet_genie_N1810j0211a_nonswap_genierw_fhc_v08_1000_r00010377_s01_c001_R20-11-25-prod5.1reco.g_v1_20210208_144029_sim_nuone_overlay.caf.root"
    mkdir -p "$W/unpacked" "$W/output" || return 1
    echo "# worker simulation  $(date -u +%FT%TZ)  tarball sha256 $(sha256sum "$TARBALL" | cut -c1-64)"
    echo "# base release set up: SRT_BASE_RELEASE=${SRT_BASE_RELEASE:-<unset>}  SRT_PRIVATE_CONTEXT=${SRT_PRIVATE_CONTEXT:-<unset>}"
    tar -xjf "$TARBALL" -C "$W/unpacked" || { echo "untar failed"; return 1; }
    cd "$W/unpacked" || return 1
    if [ ! -f ./GNUmakefile ]; then
        echo "No GNUmakefile at the top: the worker would NOT run srt_setup (the 2026-12-08 failure)"; return 1
    fi
    echo "GNUmakefile found - running srt_setup -a (as cafe_grid_script.sh)"
    srt_setup -a || { echo "srt_setup -a failed"; return 1; }
    cd - >/dev/null
    echo "# after srt_setup: SRT_PRIVATE_CONTEXT=$SRT_PRIVATE_CONTEXT"
    [ "$(readlink -f "$SRT_PRIVATE_CONTEXT")" = "$(readlink -f "$W/unpacked")" ] || { echo "SRT_PRIVATE_CONTEXT is not the unpacked tarball"; return 1; }
    [ -f "$SRT_PRIVATE_CONTEXT/include/NuMMFit/BlindGuard.h" ] || { echo "BlindGuard.h not reachable"; return 1; }
    [ -f "$SRT_PRIVATE_CONTEXT/NuMMFit/model/N0/cpu_model_norm.pt" ] || { echo "N0 model not in the unpacked release"; return 1; }
    cd "$W/output" || return 1
    cp "$W/unpacked/NuMMFit/macros/MakeNtuple.C" .   # the job gets the macro shipped separately; same file (sha checked)
    echo "time cafe -bq --lib NuMMFit MakeNtuple.C \"$FILE\" ntuple_overlay_test.root mc"
    /usr/bin/time -v cafe -bq --lib NuMMFit MakeNtuple.C "$FILE" ntuple_overlay_test.root mc
    local rc=$?
    echo "# cafe exit code: $rc"
    ls -la
    [ "$rc" = 0 ] && [ -s ntuple_overlay_test.root ] || return 1
    rm -rf "$W/unpacked"
    echo "# output: $W/output/ntuple_overlay_test.root"
    return 0
}
check_tarball_worker_log=/exp/nova/data/users/oneogi/nummfit/checks/worker_sim_$(date -u +%Y%m%dT%H%M%SZ).log
mkdir -p /exp/nova/data/users/oneogi/nummfit/checks
if check_tarball_worker_main > "$check_tarball_worker_log" 2>&1; then
    echo WORKER_SIM_OK >> "$check_tarball_worker_log"
else
    echo WORKER_SIM_FAILED >> "$check_tarball_worker_log"
fi
echo "# log: $check_tarball_worker_log"; tail -1 "$check_tarball_worker_log"
