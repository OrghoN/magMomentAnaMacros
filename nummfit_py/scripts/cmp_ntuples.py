# Compare two MakeNtuple outputs: TotalPOT histogram and every branch of the events tree (exact, NaN-equal).
# Usage: ../../.venv/bin/python -I scripts/cmp_ntuples.py a.root b.root
import sys, uproot, numpy as np
a = uproot.open(sys.argv[1]); b = uproot.open(sys.argv[2])
print("keys a:", sorted(set(k.split(';')[0] for k in a.keys())))
print("keys b:", sorted(set(k.split(';')[0] for k in b.keys())))
for k in sorted(set(k.split(';')[0] for k in a.keys())):
    oa, ob = a[k], b[k]
    if isinstance(oa, uproot.behaviors.TTree.TTree):
        da = oa.arrays(library="np"); db = ob.arrays(library="np")
        bad = [c for c in da if c not in db or not np.array_equal(da[c], db[c], equal_nan=True)]
        print(f"{k}: {oa.num_entries} vs {ob.num_entries} entries, {len(da)} branches, differing: {bad or 'none'}")
    elif hasattr(oa, "values"):
        print(f"{k}: equal={np.array_equal(oa.values(), ob.values())}")
