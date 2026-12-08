#pragma once
// =============================================================================================
// Blinding guard for the data pass (next_steps.md: blinding rule; binned-fit plan amendment §3).
//
// Plain C++ (no CAFAna, no ROOT), so it can be unit-tested anywhere: test/test_blind_guard.cxx.
//
// * BLIND region: deliberately LARGER than any signal-region definition in use. An event is
//   blind if it passes the single-particle and CNN cuts and Eθ² < 0.005 under EITHER Eθ²
//   definition (v1's |cos θ| one or the signed one) and shwCalE <= 1.44 GeV (covers v1's 1.43 and
//   the 1.44 of an older note), with no lower energy bound and no preselection requirement.
//   Any NaN in a variable used makes the event blind.
// * Candidate sidebands (next_steps.md §2.1) are defined here once. Data mode writes an event only
//   if it is in at least one region of the ALLOW-LIST passed to MakeNtuple.C AND not blind.
// * CheckRegionsDisjoint() scans a grid of synthetic values that straddles every threshold and
//   returns the name of any allowed region that admits a blind point. MakeNtuple.C calls it at
//   start-up in data mode and aborts on any failure.
// * Real data are refused unless the region is listed in an approval file (see MakeNtuple.C).
//   No approval exists at the time of writing: data mode has only ever been run on MC files.
// =============================================================================================
#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace numm
{
  struct RegionVars
  {
    bool  presel    = false;  // v1 preselection (either vertex variant)
    bool  contained = false;  // v1 fiducial and containment (either vertex variant)
    float shwCalE   = NAN;    // leading-prong shwlid.calE [GeV]
    float eth2Abs   = NAN;    // v1 kEAbsTh2: calE * acos(|cos θ|)^2
    float eth2Sgn   = NAN;    // signed: calE * acos(cos θ)^2
    float shwEFrac  = NAN;
    float vtxE      = NAN;
    float gap       = NAN;
    float nuoneID   = NAN;
    float epi0ID    = NAN;
  };

  // smallest Eθ² of the two definitions: the most signal-like reading
  inline float Eth2Min(const RegionVars& v) { return std::fmin(v.eth2Abs, v.eth2Sgn); }

  inline bool AnyNaN(const RegionVars& v)
  {
    return std::isnan(v.shwCalE) || std::isnan(v.eth2Abs) || std::isnan(v.eth2Sgn) ||
           std::isnan(v.shwEFrac) || std::isnan(v.nuoneID) || std::isnan(v.epi0ID) ||
           std::isnan(v.vtxE) || std::isnan(v.gap);
  }

  constexpr float kBlindEMax = 1.44f;

  inline bool InBlindRegion(const RegionVars& v)
  {
    if (AnyNaN(v)) return true;
    return v.shwEFrac > 0.8f && v.nuoneID > 0.73f && v.epi0ID > 0.92f &&
           (v.eth2Abs < 0.005f || v.eth2Sgn < 0.005f) && v.shwCalE <= kBlindEMax;
  }

  // full v1 selection without the CNN, Eθ² and energy cuts
  inline bool Core(const RegionVars& v)
  {
    return v.presel && v.contained && v.shwEFrac > 0.8f && v.vtxE < 0.016f && v.gap < 10.f;
  }
  inline bool CNN(const RegionVars& v) { return v.nuoneID > 0.73f && v.epi0ID > 0.92f; }

  // Candidate sidebands (next_steps.md §2.1). Edges are provisional until Step 9; changing them
  // here is safe because the guard test re-checks disjointness.
  inline const std::map<std::string, std::function<bool(const RegionVars&)>>& Regions()
  {
    static const std::map<std::string, std::function<bool(const RegionVars&)>> r = {
      // energy sideband; lower edge 1.44, not v1's 1.43, so it cannot touch the blind band
      {"SB_E",      [](const RegionVars& v) { return Core(v) && CNN(v) && Eth2Min(v) < 0.005f &&
                                                     v.shwCalE > 1.44f && v.shwCalE <= 5.f; }},
      // Eθ² sideband with the CNN cuts; both Eθ² definitions must be above 0.01
      {"SB_THETA",  [](const RegionVars& v) { return Core(v) && CNN(v) && Eth2Min(v) > 0.01f &&
                                                     v.eth2Abs < 0.05f && v.shwCalE > 0.3f && v.shwCalE <= 5.f; }},
      // CNN-reversed: fails Epi0ID (passes NuoneID), or fails NuoneID
      {"SB_PI",     [](const RegionVars& v) { return Core(v) && Eth2Min(v) < 0.005f && v.nuoneID > 0.73f &&
                                                     v.epi0ID <= 0.92f && v.shwCalE > 0.3f && v.shwCalE <= 5.f; }},
      {"SB_NUONE",  [](const RegionVars& v) { return Core(v) && Eth2Min(v) < 0.005f && v.nuoneID <= 0.73f &&
                                                     v.shwCalE > 0.3f && v.shwCalE <= 5.f; }},
      // reversed shwEFrac (v1's low-energy validation region, all energies)
      {"SB_F",      [](const RegionVars& v) { return v.presel && v.contained && v.shwEFrac > 0.5f &&
                                                     v.shwEFrac <= 0.8f && v.shwCalE > 0.3f && v.shwCalE <= 5.f; }},
      // v1's Eθ² region (no CNN cuts)
      {"SB_THETA_V1", [](const RegionVars& v) { return Core(v) && Eth2Min(v) > 0.02f && v.eth2Abs < 0.05f &&
                                                       v.shwCalE > 0.3f && v.shwCalE <= 5.f; }},
      // above the fit range
      {"SB_H",      [](const RegionVars& v) { return Core(v) && CNN(v) && Eth2Min(v) < 0.005f && v.shwCalE > 5.f; }},
    };
    return r;
  }

  // A region never admits an event with a NaN in any guard variable (NaN events are blind).
  inline bool InRegion(const std::string& name, const RegionVars& v)
  {
    auto it = Regions().find(name);
    return it != Regions().end() && !AnyNaN(v) && it->second(v);
  }

  // Event passes the data-mode filter: in an allowed region, and not blind.
  inline bool PassDataFilter(const RegionVars& v, const std::vector<std::string>& allow)
  {
    if (InBlindRegion(v)) return false;
    for (const auto& name : allow)
      if (InRegion(name, v)) return true;
    return false;
  }

  // Synthetic scan: for every allowed region, any point that is in the region and blind is a
  // failure. Values straddle every threshold used above (just below, at, just above), plus NaN.
  // Returns the failing region names (empty = all disjoint); unknown names are failures too.
  inline std::vector<std::string> CheckRegionsDisjoint(const std::vector<std::string>& allow)
  {
    std::vector<std::string> bad;
    const std::vector<float> E    = {0.f, 0.1f, 0.29f, 0.3f, 0.31f, 1.f, 1.42f, 1.43f, 1.435f, 1.44f,
                                     1.4400001f, 1.45f, 4.99f, 5.f, 5.01f, 10.f, NAN};
    const std::vector<float> TH   = {-0.1f, 0.f, 0.004f, 0.0049999f, 0.005f, 0.0050001f, 0.0099f, 0.01f,
                                     0.0101f, 0.02f, 0.021f, 0.049f, 0.05f, 1.f, 10.f, NAN};
    const std::vector<float> FR   = {0.4f, 0.5f, 0.51f, 0.79f, 0.8f, 0.8000001f, 1.f, NAN};
    const std::vector<float> ID1  = {0.f, 0.72f, 0.73f, 0.7300001f, 1.f, NAN};
    const std::vector<float> ID2  = {0.f, 0.91f, 0.92f, 0.9200001f, 1.f, NAN};
    const std::vector<float> VE   = {0.f, 0.016f, NAN};   // only Core() uses vtxE and gap
    const std::vector<float> GP   = {0.f, 10.f, NAN};
    // true if some synthetic point is both in the region and blind
    auto overlaps = [&](const std::function<bool(const RegionVars&)>& region) {
      RegionVars v;
      for (int pc = 0; pc < 4; ++pc)
      for (float e : E)    for (float ta : TH) for (float ts : TH)
      for (float f : FR)   for (float a : ID1) for (float b : ID2)
      for (float ve : VE)  for (float g : GP)
      {
        v.presel = pc & 1; v.contained = pc & 2;
        v.shwCalE = e; v.eth2Abs = ta; v.eth2Sgn = ts; v.shwEFrac = f;
        v.nuoneID = a; v.epi0ID = b; v.vtxE = ve; v.gap = g;
        if (InBlindRegion(v) && (region(v) || PassDataFilter(v, allow))) return true;
      }
      return false;
    };
    for (const auto& name : allow)
    {
      auto it = Regions().find(name);
      if (it == Regions().end()) { bad.push_back(name + " (unknown region)"); continue; }
      if (overlaps([&](const RegionVars& v) { return InRegion(it->first, v); })) bad.push_back(name);
    }
    return bad;
  }
} // namespace numm
