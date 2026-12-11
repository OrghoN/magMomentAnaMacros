#!/usr/bin/env python3
"""Would a shower-energy threshold below 0.3 GeV help? MC only (overlay_nominal: signal and SM nu-on-e).

The ntuple skim keeps shwCalE > 0.2 GeV (NtupleVars.cxx kSkim) and passV1Full is v1's selection at any
energy, so thresholds 0.2 and 0.25 GeV can be compared with v1's 0.3 on the same events. Per threshold:
  * yields per bin and the signal-to-background ratio;
  * where the selected signal in the new bins comes from in true electron energy (migration);
  * mu90 (CLs, profile likelihood of stats.profile_mu90) with stat; + MC stat; + flux PCs (signal and
    background); + a +-5 % energy-scale template (signal and background, the threshold migrating with it);
  * a sweep of the unknown "other" + MEC background in the new bins (0, 0.5, 1, 2 x the SM nu-on-e there):
    neither exists below 0.3 GeV yet (v1's dumps start at 0.3; ND and MEC are not collected).
The backgrounds above 0.3 GeV are SM nu-on-e only here, so only the *relative* change between
thresholds is meaningful, not the mu90 values.

Output: results/step7/threshold.md (+ .json).
Needs a collection with the 0.2 GeV floor (the default one keeps > 0.3):
  ../../.venv/bin/python -I scripts/step6_collect.py overlay_nominal --emin 0.2 --out /exp/nova/data/users/$USER/nummfit/mc_emin0.2
Usage: ../../.venv/bin/python -I scripts/threshold_study.py --base /exp/nova/data/users/$USER/nummfit/mc_emin0.2
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt, stats  # noqa: E402

UPPER = [0.4, 0.5, 0.7, 1.0, 1.43, 2.0, 3.0, 5.0]
THRESHOLDS = [0.3, 0.25, 0.2]
SCALE = 0.05               # the +-5 % EM-scale uncertainty (calibration); --scale to vary it
SCALE_NOW = [SCALE]
OTHER_FRAC = [0.0, 0.5, 1.0, 2.0]


def edges_for(lo):
    return np.array([x for x in (0.2, 0.25, 0.3) if x >= lo - 1e-9] + UPPER)


def hist(d, E, edges, w):
    m = (np.asarray(d["passV1Full"]) > 0.5) & (E > edges[0]) & (E <= edges[-1])
    return np.histogram(E[m], edges, weights=w[m])[0], np.histogram(E[m], edges, weights=w[m] ** 2)[0]


def inputs(d, edges):
    E = np.asarray(d["shwCalE"], float)
    w = np.asarray(d["w"], float)
    h, h2 = hist(d, E, edges, w)
    # flux templates as shifts: binned w * (r - 1) over the nominal selection
    flux = [(hist(d, E, edges, w * (np.asarray(d[f"rPC{k}up"]) - 1))[0],
             hist(d, E, edges, w * (np.asarray(d[f"rPC{k}dn"]) - 1))[0]) for k in range(8)]
    scale = tuple(hist(d, E * f, edges, w)[0] - h for f in (1 + SCALE_NOW[0], 1 - SCALE_NOW[0]))
    return h, h2, flux, scale


def mu(S, B, mcv, nB, nS):
    if not nB and mcv is None:            # no free parameter: the Gaussian covariance form (stat only)
        return stats.mu90(S, np.diag(B), z=stats.Z90_CLS)
    return stats.profile_mu90(S, B, nB if nB else None, nS if nS else None, mcv, z=stats.Z90_CLS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=nt.MERGED)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "step7"))
    ap.add_argument("--scale", type=float, default=SCALE)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    nt.memory_guard()
    SCALE_NOW[0] = a.scale
    os.makedirs(a.out, exist_ok=True)
    cols = nt.BASE_COLUMNS + nt.PC_COLUMNS
    filt = [("passV1Full", ">", 0.5)]
    sig = nt.component("sig", columns=cols, base=a.base, filters=filt)
    bkg = nt.component("ibkg", columns=cols, base=a.base, filters=filt)
    res = {"thresholds": {}, "note": "MC only; backgrounds = SM nu-on-e only; CLs; mu in 1e-9 mu_B"}

    # migration: selected signal in reco 0.2-0.3 by true electron energy
    Es, ts, ws = (np.asarray(sig[k], float) for k in ("shwCalE", "trueElecE_v1", "w"))
    sel = np.asarray(sig["passV1Full"]) > 0.5
    mig = {}
    for lo, hi in ((0.2, 0.25), (0.25, 0.3), (0.3, 0.4)):
        m = sel & (Es > lo) & (Es <= hi)
        tot = ws[m].sum()
        if tot <= 0:
            sys.exit(f"no selected signal in {lo}-{hi} GeV: collect with step6_collect.py --emin 0.2 into a separate --out "
                     "and pass it as --base (the default collection keeps shwCalE > 0.3 only)")
        mig[f"{lo}-{hi}"] = {"S": float(tot), "true<0.2": float(ws[m & (ts < 0.2)].sum() / tot),
                             "true 0.2-0.3": float(ws[m & (ts >= 0.2) & (ts < 0.3)].sum() / tot),
                             "true>=0.3": float(ws[m & (ts >= 0.3)].sum() / tot)}
    res["migration"] = mig

    for lo in THRESHOLDS:
        edges = edges_for(lo)
        S, S2, fS, scS = inputs(sig, edges)
        B, B2, fB, scB = inputs(bkg, edges)
        new = edges[:-1] < 0.3 - 1e-9                         # bins below v1's threshold
        r = {"edges": edges.tolist(), "S": S.tolist(), "B": B.tolist(), "mu90": {}}
        r["mu90"]["stat"] = mu(S, B, None, [], [])
        r["mu90"]["+MC stat"] = mu(S, B, B2, [], [])
        r["mu90"]["+flux"] = mu(S, B, B2, list(fB), list(fS))
        r["mu90"]["+flux +scale"] = mu(S, B, B2, list(fB) + [scB], list(fS) + [scS])
        # unknown other + MEC in the new bins: f x SM nu-on-e there, with the same relative flux and scale response
        r["other_sweep"] = {}
        for f in OTHER_FRAC:
            k = 1 + f * new
            r["other_sweep"][str(f)] = mu(S, B * k, B2 * k * k, [(u * k, d * k) for u, d in fB] + [(scB[0] * k, scB[1] * k)],
                                          list(fS) + [scS])
        res["thresholds"][str(lo)] = r
        print(f"threshold {lo}: S {S.sum():.1f} B {B.sum():.1f}  mu90 {r['mu90']}  sweep {r['other_sweep']}")

    base = res["thresholds"]["0.3"]
    L = ["# Threshold below 0.3 GeV? (MC study, Step 7)\n",
         "Generated by `scripts/threshold_study.py`. overlay_nominal only: signal and SM ν-on-e; **no \"other\" or "
         "MEC** (not below 0.3 GeV anywhere yet). v1 selection (`passV1Full`) at any energy; the ntuple keeps "
         "shwCalE > 0.2 GeV. μ₉₀ in 10⁻⁹ μ_B, CLs (D7), profile likelihood. Only the relative change between "
         "thresholds means something: the absolute values lack MEC, \"other\" and the detector samples.\n",
         "## Yields in the new bins\n", "| shwCalE bin (GeV) | signal | SM ν-on-e | S/B |", "|---|---:|---:|---:|"]
    t2 = res["thresholds"]["0.2"]
    for i in range(3):
        lo_, hi_ = t2["edges"][i], t2["edges"][i + 1]
        L.append(f"| {lo_}–{hi_} | {t2['S'][i]:.1f} | {t2['B'][i]:.1f} | {t2['S'][i] / t2['B'][i]:.2f} |")
    L.append(f"| 0.3–5 (all) | {sum(base['S']):.1f} | {sum(base['B']):.1f} | {sum(base['S']) / sum(base['B']):.3f} |")
    L += ["", "## Where the selected signal comes from (true electron energy)\n",
          "| reco bin (GeV) | signal | true < 0.2 | true 0.2–0.3 | true ≥ 0.3 |", "|---|---:|---:|---:|---:|"]
    for k, v in mig.items():
        L.append(f"| {k} | {v['S']:.1f} | {100 * v['true<0.2']:.0f} % | {100 * v['true 0.2-0.3']:.0f} % | {100 * v['true>=0.3']:.0f} % |")
    L += ["", "## μ₉₀ by threshold (CLs)\n", f"| threshold | stat | + MC stat | + flux | + flux + ±{100 * a.scale:g} % scale |", "|---|---:|---:|---:|---:|"]
    for lo, r in res["thresholds"].items():
        m = r["mu90"]
        L.append(f"| {lo} GeV | {m['stat']:.3f} | {m['+MC stat']:.3f} | {m['+flux']:.3f} | {m['+flux +scale']:.3f} |")
    L += ["", "Change relative to 0.3 GeV (all terms):", ""]
    for lo, r in res["thresholds"].items():
        L.append(f"- {lo} GeV: {100 * (r['mu90']['+flux +scale'] / base['mu90']['+flux +scale'] - 1):+.1f} %")
    L += ["", "## Unknown \"other\" + MEC in the new bins (× the SM ν-on-e there; all terms)\n",
          "| threshold | " + " | ".join(f"{f}×" for f in OTHER_FRAC) + " |", "|---|" + "---:|" * len(OTHER_FRAC)]
    for lo, r in res["thresholds"].items():
        L.append(f"| {lo} GeV | " + " | ".join(f"{r['other_sweep'][str(f)]:.3f}" for f in OTHER_FRAC) + " |")
    L.append("")
    with open(os.path.join(a.out, f"threshold{a.tag}.md"), "w") as f:
        f.write("\n".join(L))
    with open(os.path.join(a.out, f"threshold{a.tag}.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    print("\n".join(L))


if __name__ == "__main__":
    main()
