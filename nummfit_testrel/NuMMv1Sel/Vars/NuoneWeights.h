#pragma once

///
/// Event weights useful for the neutrino magnetic moment analysis
///

#include "CAFAna/Core/Weight.h"
#include "StandardRecord/Proxy/FwdDeclare.h"

namespace nuonev1
{
  /// Radiative correction weight for the neutrino-on-electron elastic
  /// scattering. Written by Yiwen Xiao (see docdb:51372) and taken from
  /// the MINERvA paper arXiv:1906.00111
  extern const ana::NuTruthWeight kRadCorrWgt_NT;
  const ana::Weight kRadCorrWgt = WeightFromNuTruthWeight(kRadCorrWgt_NT, 1.);

  /// Neutrino magnetic moment weight written by Robert Kralik
  /// (rkralik@fnal.gov) to be used as a proxy for simulating the neutrino
  /// magnetic moment events on top of true neutrino-on-electron events.
  /// Based on the equation in docdb:51208 slide 9.
  /// Uses true information on electron ID and electron and neutrino energies
  extern const ana::NuTruthWeight kNuMMWgt_NT;
  const ana::Weight kNuMMWgt = WeightFromNuTruthWeight(kNuMMWgt_NT, 0.);
} // namespace
