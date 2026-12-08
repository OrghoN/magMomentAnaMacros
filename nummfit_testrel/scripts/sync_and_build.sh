#!/bin/bash
# Copy the packages from magMomentAnaMacros (source of truth) into the test release, copy the N0
# model files, and build. Run INSIDE the container, with the test release set up:
#   sl7-nova -t $TNE/testrel_nummfit -- bash $TNE/magMomentAnaMacros/nummfit_testrel/scripts/sync_and_build.sh
# New packages are built in-package first (NOvA docs: test-releases-and-building.md, "a newly
# added package has no top-level SRT target until a full build has registered it").
set -u
SRC=$(cd "$(dirname "$0")/.." && pwd)
TR=${SRT_PRIVATE_CONTEXT:?run inside sl7-nova -t <testrel>}
MODEL=${N0_MODEL:-/exp/nova/app/users/oneogi/transformerNuE/transformer_ee/save/model/NOvA/magMomentAna/nd_fhc_N/model_d2267274a8028e3c6e48b8a6a4f0ae82}
echo "sync_and_build: $SRC -> $TR (base $(cat "$TR/.base_release" 2>/dev/null))"
bash "$SRC/scripts/import_v1_selection.sh" --check || { echo "v1 copy differs from its source; stop"; exit 1; }
for p in NuMMv1Sel NuMMFit; do
    rsync -a --delete --exclude 'model/N0/' "$SRC/$p/" "$TR/$p/" || exit 1
    mkdir -p "$TR/include"; [ -e "$TR/include/$p" ] || ln -s ../$p "$TR/include/$p"
done
mkdir -p "$TR/NuMMFit/model/N0"
for f in input.json trainset_stat.json cpu_model_norm.pt export_closure.json MANIFEST.txt; do
    [ -f "$MODEL/$f" ] && cp -p "$MODEL/$f" "$TR/NuMMFit/model/N0/"
done
[ -f "$TR/NuMMFit/model/N0/cpu_model_norm.pt" ] || echo "WARNING: no cpu_model_norm.pt yet (EAF export not run); N0 columns will fail to load"
( cd "$TR/NuMMv1Sel/Vars" && gmake ) || exit 2
( cd "$TR/NuMMv1Sel/Cuts" && gmake ) || exit 2
( cd "$TR/NuMMFit" && gmake ) || exit 2
ls -la "$TR/lib/$SRT_SUBDIR/" | grep -E "NuMM" 
echo "sync_and_build: OK"
