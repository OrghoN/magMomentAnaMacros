#pragma once

///
/// General cuts useful for the neutrino magnetic moment analysis
///

#include "StandardRecord/Proxy/SRProxy.h"
#include "CAFAna/Core/Cut.h"
#include "CAFAna/Cuts/TruthCuts.h"
#include "CAFAna/Vars/Vars.h"
#include "NuMMv1Sel/Vars/NuoneVars.h"

namespace nuonev1
{
  // Structure holding selection cut flows with names
  struct SelDef{
    std::string name;
    ana::Cut cut;
  };

  /// Only select events with an electron in the final state
  const ana::Cut kHasElectronInFinState([](const caf::SRProxy* sr)
                                        {
                                          if(sr->mc.nnu==0) return false;
                                          int nprims = sr->mc.nu[0].prim.size();
                                          for(int iprim=0; iprim<nprims; ++iprim){
                                            if(abs(sr->mc.nu[0].prim[iprim].pdg)==11){
                                              return true;
                                            }
                                          }
                                          return false;
                                        });

  /// Is this a Charge Current interaction?
  const ana::Cut kIsCC([](const caf::SRProxy* sr)
                       {
                         if(sr->mc.nnu == 0) return false;
                         assert(sr->mc.nnu == 1);
                         bool isCC = sr->mc.nu[0].iscc;
                         return isCC;
                       });

  // Defining nu-on-e signal with interaction mode
  // For the enhanced nu-on-e sample the mode was changed to 10005
  // and only contains the neutrino-on-electron elastic scattering.
  // Interaction mode 5 is generally electron scattering interaction,
  // which can also be inelastic and produce muons (inverse muone decay),
  // so these need to be excluded.
  /// Nu-on-e signal definition
  const ana::Cut kIsNuone    = ana::kMode == 10005;
  /// Nu-on-e background definition
  const ana::Cut kIsNotNuone = !(ana::kMode == 5 && kHasElectronInFinState);
  const ana::Cut kModeIs5 = ana::kMode == 5;

  /// Defining the NueCC MEC background
  /// The NueCC MEC background does not have enough statistics in the nominal
  /// background definitions, so we need to use an enhanced NueCC MEC background
  /// sample for NueCC MEC events
  const ana::Cut kIsNueCCMEC = kIsCC && ana::kIsNue && ana::kMode == 10;

  // interaction types - DEPRECIATED - use IntModes instead!
  const ana::Cut kIsCCQE =  nuonev1::kNuIntType == 1001;
  const ana::Cut kIsNCQE =  nuonev1::kNuIntType == 1002;
  const ana::Cut kIsResNCNuNeutronPi0 =  nuonev1::kNuIntType == 1008; ///< resonant neutral current, \f$\nu n \to \nu n \pi^0\f$
  const ana::Cut kIsCCCOH =  nuonev1::kNuIntType == 1097; ///< charged current coherent pion
  const ana::Cut kIsNCCOH =  nuonev1::kNuIntType == 1096; ///< neutral current coherent
  const ana::Cut kIsNuoneType = nuonev1::kNuIntType == 1098;

} // namespace
