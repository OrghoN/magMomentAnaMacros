# Inspect a MakeNtuple output from a grid job against a G1 reference ntuple: structure, POT, N0,
# xsec columns, spill identity, provenance.  Usage: ../../.venv/bin/python -I scripts/inspect_testjob.py ref.root test.root
import sys, uproot, numpy as np
ref = uproot.open(sys.argv[1]); t = uproot.open(sys.argv[2])
print("keys:", sorted(set(k.split(';')[0] for k in t.keys())))
for h in ("SpillPOT", "TotalPOT"):  # SpillPOT = once per spill (use this); TotalPOT = CAFAna's, per slice
    if h in t: print(f"{h}: {t[h].values().sum():.6g}" + (f"  ref: {ref[h].values().sum():.6g}" if h in ref else "  (not in ref)"))
    else: print(f"{h}: MISSING")
e = t["events"]; r = ref["events"]
bt, br = set(e.keys()), set(r.keys())
print("entries:", e.num_entries, " ref entries:", r.num_entries)
print("branches:", len(bt), " same set as G1:", bt == br, " only-in-test:", sorted(bt-br)[:5], " only-in-G1:", sorted(br-bt)[:5])
d = e.arrays(library="np")
n0 = [k for k in d if "N0" in k or "n0" in k.lower()][:6]
for k in n0: v=d[k]; print(f"  {k}: finite {np.isfinite(v).mean():.3f}, min {np.nanmin(v):.3g}, max {np.nanmax(v):.3g}")
xs = [k for k in d if k.startswith("rXS_")]
print("rXS columns:", len(xs), " all finite:", all(np.isfinite(d[k]).all() for k in xs), " not all 1:", sum((d[k]!=1).any() for k in xs))
ids = [k for k in d if k.lower() in ("run","subrun","cycle","evt","event","subevt")]
for k in ids: print(f"  {k}: unique {np.unique(d[k])[:8]}")
p = t["provenance"]
print("provenance:", type(p).__name__, getattr(p, "member", lambda x: None)("fTitle") if hasattr(p,"member") else p)
