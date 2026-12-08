#include "NuMMFit/NtupleVars.h"
#include "NuMMFit/TransformerVar.h"

#include "CAFAna/Cuts/TruthCuts.h"
#include "CAFAna/Systs/BeamSysts.h"
#include "CAFAna/Systs/XSecSystLists.h"
#include "CAFAna/Vars/NuoneVars.h"        // release nuone::kTrueElectronE (training label)
#include "CAFAna/Vars/Vars.h"
#include "CAFAna/Weights/NuoneRadCorrWgt.h"   // release nuone::kRadCorrWgt: what v1 actually ran with
#include "CAFAna/Weights/PPFXWeights.h"
#include "CAFAna/Weights/XsecTunes.h"
#include "NuMMv1Sel/Cuts/NuMMCuts.h"
#include "NuMMv1Sel/Cuts/NuoneCuts.h"
#include "NuMMv1Sel/Vars/NuoneVars.h"
#include "NuMMv1Sel/Vars/NuoneWeights.h"
#include "StandardRecord/Proxy/SRProxy.h"
#include "TVector3.h"

#include <cmath>

namespace numm
{
  using ana::Cut;
  using ana::Var;
  namespace v1 = nuonev1::numm;

  namespace
  {
    // cos θ of the leading prong to the beam; NaN if undefined (as v1's kETheta2 preconditions)
    double CosTheta(const caf::SRProxy* sr)
    {
      if (!sr->vtx.elastic.IsValid || sr->vtx.elastic.fuzzyk.nshwlid < 1 || sr->vtx.elastic.fuzzyk.npng < 1) return NAN;
      TVector3 d = (TVector3)sr->vtx.elastic.fuzzyk.png[0].dir;
      double ct = d.Dot(ana::NuMIBeamDirection(sr->hdr.det));
      if (std::fabs(ct) > 1) return NAN;
      return ct;
    }
    // v1's macro kETheta2: signed, calE * acos(cos θ)^2 (what the dumps contain)
    double ETh2Signed(const caf::SRProxy* sr)
    {
      double ct = CosTheta(sr);
      if (std::isnan(ct)) return NAN;
      return float(sr->vtx.elastic.fuzzyk.png[0].shwlid.calE) * std::acos(float(ct)) * std::acos(float(ct));
    }
    bool HasKalman(const caf::SRProxy* sr) { return sr->trk.kalman.ntracks >= 1; }

    // v1 macro vertex: -999 unless a Kalman track exists
    double VtxKal(const caf::SRProxy* sr, int c)
    {
      if (!HasKalman(sr)) return -999.;
      return c == 0 ? sr->vtx.elastic.vtx.X() : c == 1 ? sr->vtx.elastic.vtx.Y() : sr->vtx.elastic.vtx.Z();
    }
    double VtxRaw(const caf::SRProxy* sr, int c)
    {
      if (!sr->vtx.elastic.IsValid) return -999.;
      return c == 0 ? sr->vtx.elastic.vtx.X() : c == 1 ? sr->vtx.elastic.vtx.Y() : sr->vtx.elastic.vtx.Z();
    }

    const Cut kFidKal([](const caf::SRProxy* sr) {
      const double x = VtxKal(sr, 0), y = VtxKal(sr, 1), z = VtxKal(sr, 2);
      return x > -185 && x < 175 && y > -175 && y < 175 && z > 95 && z < 1095;   // make_handscan_sim.C
    });
    const Cut kSingle = v1::kShwEFracCut && v1::kVtxECut && v1::kGapCut;

    // PPFX ND 2020 principal components 0-7, +-1 sigma, as weight ratios (1 if no true neutrino)
    Var PCRatio(int pc, double sigma)
    {
      const ana::BeamSyst* syst = ana::GetFluxPrincipalsND2020(pc);
      return Var([syst, sigma](const caf::SRProxy* sr) -> double {
        if (sr->mc.nnu < 1) return 1.;
        double w = 1.;
        syst->TruthShift(sigma, const_cast<caf::SRNeutrinoProxy*>(&sr->mc.nu[0]), w);
        return w;
      });
    }

    // 2024 cross-section systematics (getAllXsecSysts_2024: NOvA custom + GENIE knobs), +-1 sigma,
    // as weight ratios. 1 if no true neutrino or not a GENIE event (the overlaid nu-on-e).
    Var XSecRatio(const ana::ISyst* syst, double sigma)
    {
      return Var([syst, sigma](const caf::SRProxy* sr) -> double {
        if (sr->mc.nnu < 1 || sr->mc.nu[0].generator != caf::kGENIE) return 1.;
        double w = 1.;
        syst->TruthShift(sigma, const_cast<caf::SRNeutrinoProxy*>(&sr->mc.nu[0]), w);
        return w;
      });
    }

    // GENIE-only cross-section CV weight, as the extraction macros (kXSecCVWgt2024 throws for the
    // overlaid, non-GENIE ν-on-e events). v1 applied it to MEC and "other" only; same values there.
    const ana::NuTruthWeight kXSecGenieOnly_NT([](const caf::SRNeutrinoProxy* nu) -> double {
      if (nu->generator != caf::kGENIE) return 1.;
      return ana::kXSecCVWgt2024_NT(nu);
    });
    const ana::Weight kXSecGenieOnly = ana::WeightFromNuTruthWeight(kXSecGenieOnly_NT, 1);

    Var FromCut(const Cut& c) { return Var([c](const caf::SRProxy* sr) -> double { return c(sr) ? 1 : 0; }); }
    Var FromWeight(const ana::Weight& w) { return Var([w](const caf::SRProxy* sr) -> double { return w(sr); }); }
  } // namespace

  const Cut kSkim = v1::kPreselection && v1::kContained && nuonev1::kShwEFrac > 0.5 &&
                    nuonev1::kShwCalE > 0.2 && nuonev1::kShwCalE < 10.;

  const Cut kV1HandscanFull = v1::kPreselection && kFidKal && v1::kNuMMContainmentCut && kSingle &&
                              v1::kCNNCuts && v1::kETheta2Cut;

  RegionVars FillRegionVars(const caf::SRProxy* sr)
  {
    RegionVars v;
    v.presel    = v1::kPreselection(sr);
    v.contained = v1::kContained(sr);    // superset of the Kalman variant
    v.shwCalE   = nuonev1::kShwCalE(sr);
    v.eth2Abs   = nuonev1::kEAbsTh2(sr);
    double s = ETh2Signed(sr);
    v.eth2Sgn   = std::isnan(s) ? NAN : float(s);
    v.shwEFrac  = nuonev1::kShwEFrac(sr);
    v.vtxE      = nuonev1::kEvtx(sr);
    v.gap       = nuonev1::kGap(sr);
    v.nuoneID   = nuonev1::kNuoneID(sr);
    v.epi0ID    = nuonev1::kEpi0ID(sr);
    // v1 returns sentinels (< 0) for undefined Eθ²: treat as undefined, i.e. blind
    if (v.eth2Abs < 0) v.eth2Abs = NAN;
    return v;
  }

  const Var kCategoryV1([](const caf::SRProxy* sr) -> double {
    if (sr->mc.nnu < 1) return -1;
    if (nuonev1::kIsNuone(sr)) return 1;
    if (!nuonev1::kIsNotNuone(sr)) return 0;
    if (nuonev1::kIsNueCCMEC(sr)) return 2;
    return 3;
  });

  NamedVars KeyVars()
  {
    return {
      {"run",    SIMPLEVAR(hdr.run)},    {"subrun", SIMPLEVAR(hdr.subrun)},
      {"cycle",  SIMPLEVAR(hdr.cycle)},  {"batch",  SIMPLEVAR(hdr.batch)},
      {"evt",    SIMPLEVAR(hdr.evt)},    {"subevt", SIMPLEVAR(hdr.subevt)},
      {"ismc",   Var([](const caf::SRProxy* sr) -> double { return sr->hdr.ismc ? 1 : 0; })},
    };
  }

  NamedVars RecoVars()
  {
    return {
      {"shwCalE",        nuonev1::kShwCalE},
      {"eth2Abs",        nuonev1::kEAbsTh2},
      {"eth2Signed",     Var([](const caf::SRProxy* sr) -> double { double s = ETh2Signed(sr); return std::isnan(s) ? -0.1 : s; })},
      {"cosTheta",       Var([](const caf::SRProxy* sr) -> double { double c = CosTheta(sr); return std::isnan(c) ? -9 : c; })},
      {"nAllHits",       nuonev1::kNAllHits},
      {"nPlaneLongest",  nuonev1::kNPlaneLongest},
      {"longestProng",   ana::kLongestProng},
      {"closestSlcTime", nuonev1::kClosestSliceTime},
      {"nPng",           nuonev1::kNPng},
      {"minX", nuonev1::kMinX}, {"maxX", nuonev1::kMaxX}, {"minY", nuonev1::kMinY},
      {"maxY", nuonev1::kMaxY}, {"minZ", nuonev1::kMinZ}, {"maxZ", nuonev1::kMaxZ},
      {"vtxX", Var([](const caf::SRProxy* sr) { return VtxRaw(sr, 0); })},
      {"vtxY", Var([](const caf::SRProxy* sr) { return VtxRaw(sr, 1); })},
      {"vtxZ", Var([](const caf::SRProxy* sr) { return VtxRaw(sr, 2); })},
      {"hasKalmanTrack", Var([](const caf::SRProxy* sr) -> double { return HasKalman(sr) ? 1 : 0; })},
      {"shwEFrac",       nuonev1::kShwEFrac},
      {"vtxE",           nuonev1::kEvtx},
      {"gap",            nuonev1::kGap},
      {"nuoneID",        nuonev1::kNuoneID},
      {"epi0ID",         nuonev1::kEpi0ID},
      {"passV1Presel",   FromCut(v1::kPreselection)},
      {"passV1FidKal",   FromCut(kFidKal)},
      {"passV1Fid",      FromCut(v1::kNuMMFiducialCut)},
      {"passV1Cont",     FromCut(v1::kNuMMContainmentCut)},
      {"passV1Single",   FromCut(kSingle)},
      {"passV1CNN",      FromCut(v1::kCNNCuts)},
      {"passV1Eth2",     FromCut(v1::kETheta2Cut)},
      {"passV1Full",     FromCut(kV1HandscanFull)},
    };
  }

  NamedVars N0Vars(const std::string& modelDir)
  {
    NamedVars v = {{"N0", TransformerEVar(modelDir)}, {"N0nProngsUsed", TransformerNProngsUsed()}};
    for (const char* n : {"calE", "remPngCalE", "nHit", "orphCalE", "lowGain", "shwCalE", "theta",
                          "nPng", "shwEFrac", "vtxE", "gap"})
      v.push_back({std::string("in_") + n, N0ScalarInput(n)});
    for (const char* n : {"png.calE", "png.len", "png.nhit", "png.nplane", "png.dir.z", "png.bpf[1].energy"})
    {
      std::string col = std::string("in_lead_") + n;
      for (auto& ch : col) if (ch == '.' || ch == '[' || ch == ']') ch = '_';
      v.push_back({col, N0LeadProngInput(n)});
    }
    return v;
  }

  NamedVars TruthVars()
  {
    return {
      {"trueNuE",    Var([](const caf::SRProxy* sr) -> double { return sr->mc.nnu < 1 ? -1. : double(sr->mc.nu[0].E); })},
      {"trueLepE",   nuone::kTrueElectronE},          // the N0 training label (release definition)
      {"trueElecE_v1", nuonev1::kTrueElectronE},
      {"isVtxCont",  FromCut(ana::kIsVtxCont)},
      {"trueVtxFidV1", Var([](const caf::SRProxy* sr) -> double {
          return sr->mc.nnu < 1 ? 0. : (v1::kNuMMFiducialCut_NT(&sr->mc.nu[0]) ? 1. : 0.); })},
    };
  }

  NamedVars TruthIntVars()
  {
    return {
      {"mode",       Var([](const caf::SRProxy* sr) -> double { return sr->mc.nnu < 1 ? -1 : int(sr->mc.nu[0].mode); })},
      {"nuPdg",      Var([](const caf::SRProxy* sr) -> double { return sr->mc.nnu < 1 ? 0 : int(sr->mc.nu[0].pdg); })},
      {"isCC",       Var([](const caf::SRProxy* sr) -> double { return sr->mc.nnu < 1 ? -1 : int(sr->mc.nu[0].iscc); })},
      {"generator",  Var([](const caf::SRProxy* sr) -> double { return sr->mc.nnu < 1 ? -1 : int(sr->mc.nu[0].generator); })},
      {"categoryV1", kCategoryV1},
    };
  }

  NamedVars WeightVars()
  {
    NamedVars v = {
      {"wPPFX",       FromWeight(ana::kPPFXFluxCVWgt)},
      // v1 declared its own nuone::kRadCorrWgt_NT, but the release defines the same symbol
      // (CAFAna/Weights/NuoneRadCorrWgt) and v1's dumps match the release formula (E_nu clamped
      // to >= 0.5 GeV) to 5e-6, not v1's source (8e-4). G1b, implementation_log entry 10.
      {"wRadCorr",      FromWeight(nuone::kRadCorrWgt)},
      {"wRadCorrV1Src", FromWeight(nuonev1::kRadCorrWgt)},   // v1 source formula, for reference
      {"wNuMM",       FromWeight(nuonev1::kNuMMWgt)},      // per 1e-9 mu_B, as v1
      {"wXSecGenie",  FromWeight(kXSecGenieOnly)},
    };
    for (int pc = 0; pc < 8; ++pc)
    {
      v.push_back({"rPC" + std::to_string(pc) + "up", PCRatio(pc, +1)});
      v.push_back({"rPC" + std::to_string(pc) + "dn", PCRatio(pc, -1)});
    }
    for (const ana::ISyst* syst : ana::getAllXsecSysts_2024())
    {
      v.push_back({"rXS_" + syst->ShortName() + "up", XSecRatio(syst, +1)});
      v.push_back({"rXS_" + syst->ShortName() + "dn", XSecRatio(syst, -1)});
    }
    return v;
  }
} // namespace numm
