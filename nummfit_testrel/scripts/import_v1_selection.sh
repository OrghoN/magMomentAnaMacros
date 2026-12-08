#!/bin/bash
# Import v1's selection and weights (schoate, full_box_opening/NuMagMomentAna) as package NuMMv1Sel.
#
# Only two mechanical edits are made, so the copy can be checked against the original at any time
# (run with --check):
#   namespace  nuone          -> nuonev1        (whole word, not after "." : CAF branch sel.nuone stays)
#   include    NuMagMomentAna/ -> NuMMv1Sel/
# Why: the release defines 27 of the same names in namespace nuone (CAFAna/Vars/NuoneVars,
# CAFAna/Weights/NuoneRadCorrWgt), and the release has its own, older NuMagMomentAna package.
# Two shared libraries exporting the same symbol get resolved to one definition by the dynamic
# linker, silently. The rename removes that possibility. Nothing else is changed.
#
# Files: only what NuMMCuts.h needs (Cuts: NuMMCuts, NuoneCuts; Vars: NuoneVars, NuoneWeights).
# Loaders, HistAxis, Systs, Prediction, SinglesCVN and ldm cuts are not needed and not copied.
set -eu
SRC=${V1_PKG:-/exp/nova/data/users/schoate/full_box_opening/NuMagMomentAna}
HERE=$(cd "$(dirname "$0")/.." && pwd)
DST=$HERE/NuMMv1Sel
FILES="Cuts/NuMMCuts.h Cuts/NuMMCuts.cxx Cuts/NuoneCuts.h Vars/NuoneVars.h Vars/NuoneVars.cxx Vars/NuoneWeights.h Vars/NuoneWeights.cxx"
xform() { sed -E -e 's/(^|[^.[:alnum:]_])nuone\b/\1nuonev1/g' -e 's#NuMagMomentAna/#NuMMv1Sel/#g' "$1"; }

if [ "${1:-}" = --check ]; then
    bad=0
    for f in $FILES; do
        if xform "$SRC/$f" | cmp -s - "$DST/$f"; then echo "same  $f"; else echo "DIFF  $f"; bad=1; fi
    done
    [ $bad = 0 ] && echo "import_v1_selection: copy matches v1 modulo the rename" || echo "import_v1_selection: COPY DIFFERS"
    exit $bad
fi

mkdir -p "$DST/Cuts" "$DST/Vars"
for f in $FILES; do xform "$SRC/$f" > "$DST/$f"; done
{
    echo "# Imported $(date -u +%FT%TZ) from $SRC"
    for f in $FILES; do echo "$(sha256sum "$SRC/$f" | cut -c1-64)  $f"; done
} > "$DST/IMPORTED_FROM.txt"
echo "import_v1_selection: wrote $DST"
