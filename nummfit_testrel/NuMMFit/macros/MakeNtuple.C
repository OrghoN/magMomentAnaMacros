// MakeNtuple.C: event-level ntuple for the v2 νMM fit (next_steps.md Step 4).
//
//   cafe -bq --lib NuMMFit MakeNtuple.C "<dataset|file wildcard>" "<out.root>" mc   [modelDir]
//   cafe -bq --lib NuMMFit MakeNtuple.C "<dataset|file wildcard>" "<out.root>" data "SB_E,SB_F" [modelDir]
//
// One row per slice passing numm::kSkim (v1 preselection and containment, 0.5 < shwEFrac,
// 0.2 < shwCalE < 10 GeV). Tree "events"; histogram "TotalPOT" (POT passing the spill cuts);
// TNamed "provenance".
//
// BLINDING (next_steps.md, blinding rule):
//  * mc mode aborts on the first real-data record, so it can never write data in the signal region.
//  * data mode writes only events in the allow-listed regions of BlindGuard.h that are not blind,
//    checks at start-up on synthetic values that no allowed region overlaps the blind region, and
//    writes no truth or weight columns. On a REAL data record it aborts unless every requested
//    region is listed in $SRT_PRIVATE_CONTEXT/NuMMFit/APPROVED_REGIONS.txt (one line per region:
//    "<REGION> <approval reference>"). That file is created only after the conveners approve.
//    Before approval data mode is run on MC files only (closure test G1c).
#include "CAFAna/Core/EventList.h"
#include "CAFAna/Cuts/SpillCuts.h"
#include "NuMMFit/BlindGuard.h"
#include "NuMMFit/NtupleVars.h"
#include "StandardRecord/Proxy/SRProxy.h"

#include "TFile.h"
#include "TNamed.h"

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace ana;

namespace
{
  std::vector<std::string> SplitComma(const std::string& s)
  {
    std::vector<std::string> out; std::stringstream ss(s); std::string x;
    while (std::getline(ss, x, ',')) if (!x.empty()) out.push_back(x);
    return out;
  }
  std::set<std::string> ApprovedRegions()
  {
    std::set<std::string> ok;
    const char* ctx = std::getenv("SRT_PRIVATE_CONTEXT");
    if (!ctx) return ok;
    std::ifstream f(std::string(ctx) + "/NuMMFit/APPROVED_REGIONS.txt");
    std::string region, ref;
    while (f >> region && std::getline(f, ref)) if (!region.empty() && region[0] != '#' && ref.size() > 1) ok.insert(region);
    return ok;
  }
}

void MakeNtuple(std::string input, std::string output, std::string mode = "mc",
                std::string allowArg = "", std::string modelDir = "")
{
  if (mode == "mc" && !allowArg.empty() && allowArg.find('/') != std::string::npos) { modelDir = allowArg; allowArg = ""; }
  std::cout << "MakeNtuple: " << input << " -> " << output << " mode=" << mode << std::endl;

  numm::NamedVars floats = numm::RecoVars();
  for (auto& v : numm::N0Vars(modelDir)) floats.push_back(v);
  numm::NamedVars ints = numm::KeyVars();
  Cut cut = numm::kSkim;
  std::string prov = "mode=" + mode + "; input=" + input;

  if (mode == "mc")
  {
    for (auto& v : numm::TruthVars())  floats.push_back(v);
    for (auto& v : numm::WeightVars()) floats.push_back(v);
    for (auto& v : numm::TruthIntVars()) ints.push_back(v);
    const Cut kRefuseData([](const caf::SRProxy* sr) {
      if (!sr->hdr.ismc) throw std::runtime_error("MakeNtuple: real-data record in mc mode; refusing (blinding)");
      return true;
    });
    cut = kRefuseData && cut;
  }
  else if (mode == "data")
  {
    const std::vector<std::string> allow = SplitComma(allowArg);
    if (allow.empty()) throw std::runtime_error("MakeNtuple: data mode needs an allow-list of regions");
    const auto bad = numm::CheckRegionsDisjoint(allow);
    if (!bad.empty())
    {
      for (auto& b : bad) std::cerr << "MakeNtuple: region overlaps the blind region or is unknown: " << b << std::endl;
      throw std::runtime_error("MakeNtuple: blinding self-test failed");
    }
    std::cout << "MakeNtuple: blinding self-test passed for " << allowArg << std::endl;
    const std::set<std::string> approved = ApprovedRegions();
    bool allApproved = true;
    for (auto& a : allow) if (!approved.count(a)) allApproved = false;
    const Cut kDataGate([allApproved](const caf::SRProxy* sr) {
      if (!sr->hdr.ismc && !allApproved)
        throw std::runtime_error("MakeNtuple: real data, but not every requested region is in APPROVED_REGIONS.txt; refusing");
      return true;
    });
    const Cut kAllowed([allow](const caf::SRProxy* sr) { return numm::PassDataFilter(numm::FillRegionVars(sr), allow); });
    cut = kDataGate && cut && kAllowed;
    prov += "; regions=" + allowArg + "; approved_all=" + (allApproved ? "yes" : "no");
  }
  else throw std::runtime_error("MakeNtuple: mode must be mc or data");

  MakeEventTTreeFile(input, output, {{"events", cut}}, floats, ints, &kStandardSpillCuts);

  TFile f(output.c_str(), "UPDATE");
  TNamed("provenance", prov.c_str()).Write();
  f.Close();
  std::cout << "MakeNtuple: done, " << output << std::endl;
}
