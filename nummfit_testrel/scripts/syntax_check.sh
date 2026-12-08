#!/bin/bash
# Compile-only check (g++ -fsyntax-only) of the NuMMv1Sel and NuMMFit sources against a base
# release, without a test release. Usage: sl7-nova -r <TAG> -- source scripts/syntax_check.sh
HERE=/exp/nova/app/users/oneogi/transformerNuE/magMomentAnaMacros/nummfit_testrel
INC=$HERE/.build/include; mkdir -p "$INC"
ln -sfn "$HERE/NuMMv1Sel" "$INC/NuMMv1Sel"; ln -sfn "$HERE/NuMMFit" "$INC/NuMMFit"
FL="-std=c++17 -fsyntax-only -Wno-deprecated-declarations -I$INC -I$SRT_PUBLIC_CONTEXT/include -I$SRT_PUBLIC_CONTEXT \
 -I$(root-config --incdir) -I${BOOST_INC:-} -I${SRPROXY_INC:-} -I${CAFANACORE_INC:-} -I${EIGEN_INC:-} -I${OSCLIB_INC:-} \
 -I${STAN_INC:-} -I${STAN_MATH_INC:-} -I${SUNDIALS_INC:-} -I${TBB_INC:-} -I${GSL_INC:-} -I${CETLIB_INC:-} -I${CETLIB_EXCEPT_INC:-} \
 -I${GENIE_INC:-} -I${GENIE_INC:-}/GENIE -I${NUGEN_INC:-} -I${NOVARWGT_INC:-} \
 -isystem ${LIBTORCH_INC:-} -isystem ${LIBTORCH_INC:-}/torch/csrc/api/include"
echo "LIBTORCH_INC=${LIBTORCH_INC:-unset} SRPROXY_INC=${SRPROXY_INC:-unset} CAFANACORE_INC=${CAFANACORE_INC:-unset}"
rc=0
for f in NuMMv1Sel/Vars/NuoneVars.cxx NuMMv1Sel/Vars/NuoneWeights.cxx NuMMv1Sel/Cuts/NuMMCuts.cxx \
         NuMMFit/NtupleVars.cxx NuMMFit/TransformerVar.cxx; do
  if g++ $FL "$HERE/$f" 2> "$HERE/.build/$(basename $f).err"; then echo "OK    $f"; else echo "ERROR $f"; head -30 "$HERE/.build/$(basename $f).err"; rc=1; fi
done
# the macro, as ACLiC would see it
if g++ $FL -include "$HERE/NuMMFit/NtupleVars.h" "$HERE/NuMMFit/macros/MakeNtuple.C" 2> "$HERE/.build/MakeNtuple.err"; then echo "OK    MakeNtuple.C"; else echo "ERROR MakeNtuple.C"; head -30 "$HERE/.build/MakeNtuple.err"; rc=1; fi
echo "syntax_check rc=$rc"
