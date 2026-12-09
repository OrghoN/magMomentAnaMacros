#!/bin/bash
# Grid tarball of the built test release (libraries, headers, macros, N0 model). Host or container.
#   bash make_tarball.sh [$TNE/testrel_nummfit]
set -eu
TR=${1:-/exp/nova/app/users/oneogi/transformerNuE/testrel_nummfit}
OUT=$(dirname "$TR")/$(basename "$TR").tar.bz2
[ -f "$TR/NuMMFit/model/N0/cpu_model_norm.pt" ] || { echo "no model in the test release"; exit 1; }
du -sh --exclude=tmp "$TR"
# The test release CONTENTS go at the top level of the tarball (GNUmakefile, .base_release, lib/, ...),
# as with submit_cafana.py --testrel. cafe_grid_script.sh runs "srt_setup -a" only if GNUmakefile
# is at the top of the unpacked tarball; with the release in a subdirectory it skipped the setup and
# the macro compile failed (NuMMFit/BlindGuard.h not found; test jobs of 2026-12-08, log entry 17).
tar -C "$TR" --exclude=./tmp --exclude=.git -cjf "$OUT" .
tar -tjf "$OUT" | grep -qx './GNUmakefile' || { echo "ERROR: GNUmakefile is not at the top of $OUT"; exit 1; }
ls -la "$OUT"; sha256sum "$OUT" | tee "$OUT.sha256"
