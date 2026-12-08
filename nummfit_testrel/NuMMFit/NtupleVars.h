#pragma once
// Columns and cuts of the event-level ntuple (next_steps.md Step 4; MakeNtuple.C).
// Selection variables come from v1's package (NuMMv1Sel, namespace nuonev1). The N0 inputs come
// from the release nuone:: Vars inside TransformerVar.cxx, exactly as at training.
#include "CAFAna/Core/Cut.h"
#include "CAFAna/Core/Var.h"
#include "NuMMFit/BlindGuard.h"
#include <string>
#include <utility>
#include <vector>

#include "StandardRecord/Proxy/FwdDeclare.h"

namespace numm
{
  using NamedVars = std::vector<std::pair<std::string, ana::Var>>;

  // Skim: v1 preselection and containment (vertex WITHOUT the Kalman-track requirement, a
  // superset of v1's macro), 0.5 < shwEFrac, 0.2 < shwCalE < 10 GeV. No CNN, Eθ², vtxE, gap cut.
  extern const ana::Cut kSkim;

  // v1's exact handscan selection pieces, as columns, so every variant is reproducible offline:
  //   passV1Presel  preselection (NuMMCuts kPreselection)
  //   passV1FidKal  fiducial box with v1's macro rule (vertex = -999 unless a Kalman track exists)
  //   passV1Fid     fiducial box, no Kalman requirement (NuMMCuts kNuMMFiducialCut)
  //   passV1Cont    containment (extents)
  //   passV1Single  shwEFrac > 0.8, vtxE < 0.016, gap < 10
  //   passV1CNN     NuoneID > 0.73, Epi0ID > 0.92
  //   passV1Eth2    kEAbsTh2 < 0.005 (|cos θ|, as v1)
  extern const ana::Cut kV1HandscanFull;   // all of the above with FidKal, any energy

  RegionVars FillRegionVars(const caf::SRProxy* sr);

  NamedVars KeyVars();          // run, subrun, cycle, batch, evt, subevt, ismc (int branches)
  NamedVars RecoVars();         // selection variables, pass bits, shwCalE
  NamedVars N0Vars(const std::string& modelDir = "");   // N0, prongs used, N0 scalar inputs, lead-prong inputs
  NamedVars TruthVars();        // MC only: mode, category, true energies, containment (float)
  NamedVars TruthIntVars();     // MC only: integer truth columns
  NamedVars WeightVars();       // MC only: CV weights; 8 PPFX PCs and the 2024 xsec systs (rXS_*) ±1σ as ratios

  // Category as v1's handscan macro (workflow reconstruction §2.2):
  //  1 = mode 10005 (overlaid ν-on-e: SM background, and νMM signal by weight if kIsVtxCont)
  //  2 = νe CC MEC-type (!(mode 5 with a final-state e) && CC && νe && mode 10)
  //  3 = other (!(mode 5 with a final-state e) && not 2)
  //  0 = mode 5 with a final-state electron (genuine ν-on-e in the nominal sample; v1 drops it)
  // -1 = no true neutrino
  extern const ana::Var kCategoryV1;
}
