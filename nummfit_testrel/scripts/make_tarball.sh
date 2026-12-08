#!/bin/bash
# Grid tarball of the built test release (libraries, headers, macros, N0 model). Host or container.
#   bash make_tarball.sh [$TNE/testrel_nummfit]
set -eu
TR=${1:-/exp/nova/app/users/oneogi/transformerNuE/testrel_nummfit}
OUT=$(dirname "$TR")/$(basename "$TR").tar.bz2
[ -f "$TR/NuMMFit/model/N0/cpu_model_norm.pt" ] || { echo "no model in the test release"; exit 1; }
du -sh --exclude=tmp "$TR"
tar -C "$(dirname "$TR")" --exclude="$(basename "$TR")/tmp" --exclude='.git' -cjf "$OUT" "$(basename "$TR")"
ls -la "$OUT"; sha256sum "$OUT" | tee "$OUT.sha256"
