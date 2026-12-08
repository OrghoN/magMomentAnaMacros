// Unit test of BlindGuard.h (gate G1c, synthetic part). Plain C++17, no NOvA software:
//   g++ -std=c++17 -O2 -I.. test_blind_guard.cxx -o /tmp/tbg && /tmp/tbg
// Exit 0 = all checks pass.
#include "../BlindGuard.h"
#include <cstdio>

using namespace numm;
static int nfail = 0;
#define CHECK(c) do { if (!(c)) { std::printf("FAIL line %d: %s\n", __LINE__, #c); ++nfail; } } while (0)

int main()
{
  std::vector<std::string> all;
  for (const auto& kv : Regions()) all.push_back(kv.first);

  // 1. every candidate region is disjoint from the blind region
  auto bad = CheckRegionsDisjoint(all);
  for (auto& b : bad) std::printf("overlap: %s\n", b.c_str());
  CHECK(bad.empty());

  // 2. the guard catches a region that does overlap (the test can fail)
  const_cast<std::map<std::string, std::function<bool(const RegionVars&)>>&>(Regions())["BAD_v1_SB_1p43"] =
      [](const RegionVars& v) { return Core(v) && CNN(v) && Eth2Min(v) < 0.005f && v.shwCalE > 1.43f; };
  bad = CheckRegionsDisjoint({"BAD_v1_SB_1p43"});
  CHECK(bad.size() == 1);
  // ... but PassDataFilter still drops its blind events
  RegionVars s; s.presel = s.contained = true; s.shwCalE = 1.435f; s.eth2Abs = s.eth2Sgn = 0.001f;
  s.shwEFrac = 0.9f; s.vtxE = 0.f; s.gap = 0.f; s.nuoneID = 0.9f; s.epi0ID = 0.95f;
  CHECK(InBlindRegion(s));
  CHECK(!PassDataFilter(s, {"BAD_v1_SB_1p43"}));
  const_cast<std::map<std::string, std::function<bool(const RegionVars&)>>&>(Regions()).erase("BAD_v1_SB_1p43");

  // 3. unknown names fail; the empty allow-list writes nothing
  CHECK(CheckRegionsDisjoint({"NO_SUCH"}).size() == 1);
  CHECK(!PassDataFilter(s, {}));

  // 4. signal-like events are blind under either Eθ² definition and for NaN
  RegionVars b = s; b.shwCalE = 0.5f; CHECK(InBlindRegion(b));
  b.eth2Abs = 0.001f; b.eth2Sgn = 5.f; CHECK(InBlindRegion(b));   // backward shower, folded by |cos θ|
  b.eth2Abs = 5.f; b.eth2Sgn = 0.001f; CHECK(InBlindRegion(b));
  b = s; b.nuoneID = NAN; CHECK(InBlindRegion(b));
  b = s; b.shwCalE = 0.1f; CHECK(InBlindRegion(b));               // below 0.3 is blind too

  // 5. examples that each region does accept (regions are not empty)
  RegionVars e = s; e.shwCalE = 2.f;                     CHECK(PassDataFilter(e, {"SB_E"}));
  e = s; e.eth2Abs = e.eth2Sgn = 0.03f;                  CHECK(PassDataFilter(e, {"SB_THETA"}));
  e = s; e.epi0ID = 0.5f;                                CHECK(PassDataFilter(e, {"SB_PI"}));
  e = s; e.nuoneID = 0.5f;                               CHECK(PassDataFilter(e, {"SB_NUONE"}));
  e = s; e.shwEFrac = 0.6f;                              CHECK(PassDataFilter(e, {"SB_F"}));
  e = s; e.eth2Abs = e.eth2Sgn = 0.03f; e.nuoneID = 0.1f; CHECK(PassDataFilter(e, {"SB_THETA_V1"}));
  e = s; e.shwCalE = 6.f;                                CHECK(PassDataFilter(e, {"SB_H"}));
  e = s; e.shwCalE = 1.44f;                              CHECK(!PassDataFilter(e, {"SB_E"}));
  e = s; e.shwCalE = 2.f; e.eth2Sgn = NAN;               CHECK(!InRegion("SB_E", e) && !PassDataFilter(e, {"SB_E"}));

  std::printf("%s (%d failures)\n", nfail ? "BLIND GUARD TEST FAILED" : "BLIND GUARD TEST PASSED", nfail);
  return nfail ? 1 : 0;
}
