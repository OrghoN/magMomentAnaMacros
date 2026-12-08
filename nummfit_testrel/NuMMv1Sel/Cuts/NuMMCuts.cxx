#include "CAFAna/Core/Cut.h"
#include "StandardRecord/Proxy/SRProxy.h"
#include "NuMMv1Sel/Cuts/NuMMCuts.h"

namespace nuonev1::numm
{
  const ana::Cut kNuMMFiducialCut([](const caf::SRProxy* sr){
      if(!sr->vtx.elastic.IsValid) return false;
      return (sr->vtx.elastic.vtx.X() < kNuMMFiducialMax.X() &&
              sr->vtx.elastic.vtx.X() > kNuMMFiducialMin.X() &&
              sr->vtx.elastic.vtx.Y() < kNuMMFiducialMax.Y() &&
              sr->vtx.elastic.vtx.Y() > kNuMMFiducialMin.Y() &&
              sr->vtx.elastic.vtx.Z() < kNuMMFiducialMax.Z() &&
              sr->vtx.elastic.vtx.Z() > kNuMMFiducialMin.Z());
      return true;
    });

  const ana::NuTruthCut kNuMMFiducialCut_NT([](const caf::SRNeutrinoProxy* sr){
      return (sr->vtx.X() < kNuMMFiducialMax.X() &&
              sr->vtx.X() > kNuMMFiducialMin.X() &&
              sr->vtx.Y() < kNuMMFiducialMax.Y() &&
              sr->vtx.Y() > kNuMMFiducialMin.Y() &&
              sr->vtx.Z() < kNuMMFiducialMax.Z() &&
              sr->vtx.Z() > kNuMMFiducialMin.Z());
    });
}
