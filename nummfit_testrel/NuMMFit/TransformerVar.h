#pragma once
// N0 (transformer_ee, trueLepE) as a CAFAna Var. Torch-free header: macros that use it need no
// --torch flag (binned-fit plan §B.3.2). Implementation: TransformerVar.cxx.
//
// Why not the release's PyTorchEvaluator/TransformerEE (transformer::Model, TransformerEVar.h):
// it reads two outputs (N0 has one), reads vtx.mlvertex (empty in prod5.1; N0 was trained on
// vtx.elastic), passes all prongs (training used the first 10), and applies the air-bubble
// TrackLengthCorrection (not applied to the training CSVs).
#include "CAFAna/Core/Var.h"
#include <string>

namespace numm
{
  // Model directory: the argument, else $NUMM_N0_MODEL_DIR, else
  // $SRT_PRIVATE_CONTEXT/NuMMFit/model/N0. It must hold input.json and cpu_model_norm.pt.
  // Returns the trueLepE prediction in GeV, or -5 if the elastic vertex is invalid or there are
  // no prongs. Load failures throw.
  ana::Var TransformerEVar(const std::string& modelDir = "");
  // Number of prongs passed to the model (after the 10-prong cap); diagnostics.
  ana::Var TransformerNProngsUsed();
  // The model inputs one by one, under their input.json names (closure dump, data/MC checks).
  ana::Var N0ScalarInput(const std::string& name);
  ana::Var N0LeadProngInput(const std::string& name);   // value for prong 0, -999 if none
}
