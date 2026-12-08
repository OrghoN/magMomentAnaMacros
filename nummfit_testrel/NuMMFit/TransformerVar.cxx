#include "NuMMFit/TransformerVar.h"

#include <torch/script.h>
#include <ATen/Parallel.h>

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "3FlavorAna/Vars/TransformerEHelperVars.h"   // transformer_cafana::kLowGain
#include "CAFAna/Vars/NuoneVars.h"                     // release nuone:: (the training scalars)
#include "CAFAna/Vars/Vars.h"                          // kNHit
#include "StandardRecord/Proxy/SRProxy.h"

namespace numm
{
  namespace
  {
    const size_t kMaxProngs = 10;   // input.json max_num_prongs; first 10 in CAF order

    // ---- inputs: the exact definitions of the training extraction
    // (magMomentAnaMacros/nova_data_extractor/mag_moment/*_extractor.C, namespace elastic_tfee;
    // the scalars as in FLAG_VAR_DEFS / RECO_VAR_DEFS there). KEEP IDENTICAL.
    double RemPngCalE(const caf::SRProxy* sr)
    {
      double prongCalE = 0;
      if (sr->vtx.elastic.IsValid)
      {
        auto& png = sr->vtx.elastic.fuzzyk.png;
        for (size_t i = 0; i < png.size(); i++) prongCalE += png[i].calE;
      }
      return sr->slc.calE - prongCalE;
    }
    double OrphCalE(const caf::SRProxy* sr)
    {
      if (!sr->vtx.elastic.IsValid) return -5.;
      return sr->vtx.elastic.fuzzyk.orphCalE;
    }

    using ScalarFn = std::function<double(const caf::SRProxy*)>;
    using ProngFn  = std::function<double(const caf::SRFuzzyKProngProxy*)>;

    const std::map<std::string, ScalarFn>& ScalarDefs()
    {
      static const std::map<std::string, ScalarFn> m = {
        {"calE",       [](const caf::SRProxy* sr) { return double(sr->slc.calE); }},
        {"remPngCalE", RemPngCalE},
        {"nHit",       [](const caf::SRProxy* sr) { return ana::kNHit(sr); }},
        {"orphCalE",   OrphCalE},
        {"lowGain",    [](const caf::SRProxy* sr) { return ana::transformer_cafana::kLowGain(sr); }},
        {"shwCalE",    [](const caf::SRProxy* sr) { return nuone::kShowerE(sr); }},
        {"theta",      [](const caf::SRProxy* sr) { return nuone::kMyAngle(sr); }},
        {"nPng",       [](const caf::SRProxy* sr) { return nuone::knpng(sr); }},
        {"shwEFrac",   [](const caf::SRProxy* sr) { return nuone::kShwEFrac(sr); }},
        {"vtxE",       [](const caf::SRProxy* sr) { return nuone::kEvtx(sr); }},
        {"gap",        [](const caf::SRProxy* sr) { return nuone::kGap(sr); }},
      };
      return m;
    }

    // BPF fields: 0 unless all three fits are valid; index 0 = proton, 1 = pion, 2 = muon.
    template <class F> ProngFn Bpf(int idx, F f)
    {
      return [idx, f](const caf::SRFuzzyKProngProxy* p) -> double {
        if (!p->bpf.muon.IsValid || !p->bpf.pion.IsValid || !p->bpf.proton.IsValid) return 0;
        switch (idx)
        {
        case 2: return f(&p->bpf.muon);
        case 1: return f(&p->bpf.pion);
        case 0: return f(&p->bpf.proton);
        default: return 0;
        }
      };
    }

    const std::map<std::string, ProngFn>& ProngDefs()
    {
      static std::map<std::string, ProngFn> m;
      if (!m.empty()) return m;
#define PNG(EXPR) m["png." #EXPR] = [](const caf::SRFuzzyKProngProxy* p) -> double { return p->EXPR; }
      PNG(dir.x); PNG(dir.y); PNG(dir.z); PNG(start.x); PNG(start.y); PNG(start.z);
      PNG(len); PNG(calE); PNG(nhit); PNG(nhitx); PNG(nhity); PNG(nplane);
#undef PNG
      for (int k = 0; k < 3; ++k)
      {
        const std::string b = "png.bpf[" + std::to_string(k) + "].";
        m[b + "energy"]     = Bpf(k, [](const caf::SRBpfTrackProxy* t) -> double { return t->energy; });
        m[b + "overlapE"]   = Bpf(k, [](const caf::SRBpfTrackProxy* t) -> double { return t->overlapE; });
        m[b + "momentum.x"] = Bpf(k, [](const caf::SRBpfTrackProxy* t) -> double { return t->momentum.x; });
        m[b + "momentum.y"] = Bpf(k, [](const caf::SRBpfTrackProxy* t) -> double { return t->momentum.y; });
        m[b + "momentum.z"] = Bpf(k, [](const caf::SRBpfTrackProxy* t) -> double { return t->momentum.z; });
      }
      return m;
    }

    std::string ResolveDir(const std::string& arg)
    {
      if (!arg.empty()) return arg;
      if (const char* e = std::getenv("NUMM_N0_MODEL_DIR")) return e;
      if (const char* c = std::getenv("SRT_PRIVATE_CONTEXT")) return std::string(c) + "/NuMMFit/model/N0";
      throw std::runtime_error("numm::TransformerEVar: no model directory (argument, $NUMM_N0_MODEL_DIR or test release)");
    }

    struct Model
    {
      torch::jit::script::Module module;
      std::vector<ScalarFn> scalars;
      std::vector<ProngFn>  prongs;
      int targetIdx = 0;

      explicit Model(const std::string& dir)
      {
        boost::property_tree::ptree cfg;
        boost::property_tree::read_json(dir + "/input.json", cfg);
        for (auto& s : cfg.get_child("scalar"))
        {
          const std::string n = s.second.get_value<std::string>();
          auto it = ScalarDefs().find(n);
          if (it == ScalarDefs().end()) throw std::runtime_error("numm::TransformerEVar: unknown scalar input " + n);
          scalars.push_back(it->second);
        }
        for (auto& s : cfg.get_child("vector"))
        {
          const std::string n = s.second.get_value<std::string>();
          auto it = ProngDefs().find(n);
          if (it == ProngDefs().end()) throw std::runtime_error("numm::TransformerEVar: unknown prong input " + n);
          prongs.push_back(it->second);
        }
        int i = 0; bool found = false;
        for (auto& s : cfg.get_child("target"))
        {
          if (s.second.get_value<std::string>() == "trueLepE") { targetIdx = i; found = true; }
          ++i;
        }
        if (!found) throw std::runtime_error("numm::TransformerEVar: input.json has no trueLepE target");
        if (cfg.get<int>("max_num_prongs", kMaxProngs) != int(kMaxProngs))
          throw std::runtime_error("numm::TransformerEVar: max_num_prongs is not 10");
        at::set_num_threads(1);          // CPU pin on the GPVM; single-core grid slots
        at::set_num_interop_threads(1);
        const std::string path = dir + "/cpu_model_norm.pt";
        try { module = torch::jit::load(path, c10::kCPU); }
        catch (const std::exception& e)
        {
          throw std::runtime_error("numm::TransformerEVar: cannot load " + path + ": " + e.what());
        }
        module.eval();
      }

      float Predict(const caf::SRProxy* sr, int* nUsed)
      {
        const auto& png = sr->vtx.elastic.fuzzyk.png;
        const int64_t np = std::min(png.size(), kMaxProngs);
        if (nUsed) *nUsed = int(np);
        torch::Tensor vec = torch::zeros({1, np, int64_t(prongs.size())}, torch::kFloat32);
        auto va = vec.accessor<float, 3>();
        for (int64_t p = 0; p < np; ++p)
          for (size_t k = 0; k < prongs.size(); ++k) va[0][p][k] = float(prongs[k](&png[p]));
        torch::Tensor sca = torch::zeros({1, int64_t(scalars.size())}, torch::kFloat32);
        auto sa = sca.accessor<float, 2>();
        for (size_t k = 0; k < scalars.size(); ++k) sa[0][k] = float(scalars[k](sr));
        c10::InferenceMode guard;
        torch::Tensor out = module.forward({vec, sca}).toTensor();
        return out[0][targetIdx].item<float>();
      }
    };

    std::mutex gMutex;
    std::map<std::string, std::shared_ptr<Model>> gModels;

    std::shared_ptr<Model> GetModel(const std::string& dir)
    {
      std::lock_guard<std::mutex> lock(gMutex);
      auto& m = gModels[dir];
      if (!m) m = std::make_shared<Model>(dir);
      return m;
    }

    // Last-event cache. Valid because MakeNtuple runs with kNoShift (shifted samples are separate
    // datasets): the inputs of a slice cannot change between two evaluations of the same slice.
    using Key = std::tuple<int, int, int, int, int, int, const void*>;
    struct Cached { Key key; float value; int nUsed; };

    Key MakeKey(const caf::SRProxy* sr, const void* model)
    {
      return Key(sr->hdr.run, sr->hdr.subrun, sr->hdr.cycle, sr->hdr.batch, sr->hdr.evt, sr->hdr.subevt, model);
    }

    Cached Evaluate(const std::shared_ptr<Model>& m, const caf::SRProxy* sr)
    {
      static thread_local Cached last{Key(-1, -1, -1, -1, -1, -1, nullptr), 0.f, 0};
      const Key k = MakeKey(sr, m.get());
      if (k == last.key) return last;
      int nUsed = 0;
      float v = -5.f;
      if (sr->vtx.elastic.IsValid && !sr->vtx.elastic.fuzzyk.png.empty()) v = m->Predict(sr, &nUsed);
      last = Cached{k, v, nUsed};
      return last;
    }
  } // namespace

  ana::Var TransformerEVar(const std::string& modelDir)
  {
    const std::string dir = ResolveDir(modelDir);
    return ana::Var([dir](const caf::SRProxy* sr) -> double { return Evaluate(GetModel(dir), sr).value; });
  }

  ana::Var TransformerNProngsUsed()
  {
    return ana::Var([](const caf::SRProxy* sr) -> double {
      if (!sr->vtx.elastic.IsValid) return 0;
      return double(std::min(sr->vtx.elastic.fuzzyk.png.size(), kMaxProngs));
    });
  }

  ana::Var N0ScalarInput(const std::string& name)
  {
    auto it = ScalarDefs().find(name);
    if (it == ScalarDefs().end()) throw std::runtime_error("numm::N0ScalarInput: unknown " + name);
    ScalarFn f = it->second;
    return ana::Var([f](const caf::SRProxy* sr) -> double { return f(sr); });
  }

  ana::Var N0LeadProngInput(const std::string& name)
  {
    auto it = ProngDefs().find(name);
    if (it == ProngDefs().end()) throw std::runtime_error("numm::N0LeadProngInput: unknown " + name);
    ProngFn f = it->second;
    return ana::Var([f](const caf::SRProxy* sr) -> double {
      if (!sr->vtx.elastic.IsValid || sr->vtx.elastic.fuzzyk.png.empty()) return -999.;
      return f(&sr->vtx.elastic.fuzzyk.png[0]);
    });
  }
} // namespace numm
