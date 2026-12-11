#!/usr/bin/env python3
"""Plan Step 8 (first version): binned-fit sensitivity from the v2 ntuples, both estimators. MC only.

Each component comes from the collected ntuples when its sample is there, and otherwise from v1's
simulation dumps (shower calE only), so the pipeline runs end to end at any stage of the grid
round: with only the pilot (overlay_nominal), signal and SM nu-on-e come from our ntuples and MEC
and "other" from v1. The source of every input is recorded in the output.

Inputs per component, on the v2 fit edges, scaled to 2.42e21 POT, v1 selection (passV1Full):
  * nominal template and MC variance;
  * flux: 8 PCs. Ntuple components: per-event ratios rPCk up/down (symmetrised). v1 components:
    v1's spectrum fractions (+1 sigma, symmetric), as Step 1;
  * detector: calib, Cherenkov, light-level pairs. Our shifted samples when collected
    (<family>_<shift>), otherwise v1's detector-shift dumps (shower calE only). "Other": total x
    nominal shape (C5, the default), as Step 1. One-sided calibshape / ageing when collected;
  * cross-section: the GENIE / 2024 systs (rXS_*) of ntuple components, where not all 1.
Estimator N0 needs every input from our ntuples; missing pieces are reported, not substituted.

Outputs: results/step8/fit_<est>.json and fit.md: the systematic ladder for counting (0.3-1.43,
0.3-5) and the 8-bin shape fit (covariance Asimov), the profile-likelihood cross-check (both sides
of every template, interpolated per side; the odd-part-only value is kept for comparison), the
impacts per systematic term (drop-one and alone; see impacts()), and the final result in both 90 %
CL conventions (stats.CONVENTIONS), with the one v2 quotes (QUOTED_CL = CLs, decision D7) marked.
Ladder and impacts are in v1's convention, CLs+b, for the comparison with v1.
fc_inputs_<est>.json: the profile likelihood's inputs (S, B, MC variance, (up, dn) templates), for
scripts/fc_limit.py.

Usage: ../../.venv/bin/python -I scripts/step8_fit.py [--base MERGED] [--out results/step8] [--est shwCalE,N0]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from nummfit import ntuple as nt, regions as rg, stats, v1ref as r  # noqa: E402

EDGES = np.array([0.3, 0.4, 0.5, 0.7, 1.0, 1.43, 2.0, 3.0, 5.0])
QUOTED_CL = "CLs"      # D7 (2026-12-10): v2 quotes CLs; v1 comparisons (ladder, impacts) stay in CLs+b; FC is a cross-check
STEP1_REF = 0.867      # Step 1: shape fit, all systematics, "other" detector as a normalisation (v1 dumps)
NB = len(EDGES) - 1
V1_SHIFT = {"calib": ("calibup", "calibdown"), "ckv": ("ckvup", "ckvdown"), "ll": ("llup", "lldown")}
FIT_FILTER = [("passV1Full", ">", 0.5), ("shwCalE", ">", 0.3), ("shwCalE", "<=", 5.0)]


def h(x, w):
    return nt.binned(x, w, EDGES)


class Inputs:
    def __init__(self, est, base):
        self.est, self.base = est, base
        self.src, self.missing = {}, []
        self.nom, self.var = {}, {}
        self.flux = {}          # comp -> list of (up, dn) per PC
        self.det = {}           # comp -> {pair: (up, dn)} ; one-sided under key 'os:<name>' -> (d, None)
        self.xsec = {}          # comp -> list of (up, dn)

    def ntuple_comp(self, comp, shift="nominal"):
        cols = list(dict.fromkeys([self.est, "shwCalE", "passV1Full"] + nt.PC_COLUMNS))
        return nt.component(comp, shift=shift, columns=cols, base=self.base, filters=FIT_FILTER)

    def build(self):
        fedges, FH = (None, None)
        for comp in ["sig"] + nt.BKG:
            d = self.ntuple_comp(comp)
            if d is not None:
                self.src[comp] = f"ntuples ({d['_sample']})"
                x, w = d[self.est], d["w"]
                self.nom[comp], self.var[comp] = h(x, w)
                self.flux[comp] = [(h(x, w * (d[f"rPC{k}up"] - 1))[0], h(x, w * (d[f"rPC{k}dn"] - 1))[0]) for k in range(8)]
                self.xsec[comp] = self.xsec_templates(comp, d["_sample"])
                if comp != "sig":
                    self.det[comp] = self.det_ntuple(comp, x, w)
                continue
            if self.est != "shwCalE":
                self.missing.append(f"{comp}: not collected (needed for {self.est})")
                continue
            self.src[comp] = "v1 dumps"
            v = r.load_nominal(comp)
            x, w = v["calE"], r.scaled_weights(v, r.COMPONENT_SAMPLE[comp])
            self.nom[comp], self.var[comp] = h(x, w)
            if fedges is None:
                fedges, FH = r.load_flux_spectra("final_flux_syst")
            spec = "ibkg" if comp == "sig" else comp
            fl = []
            for k in range(8):
                f = r.flux_fraction(fedges, FH, spec, k, +1)
                up = h(x, w * r.event_flux_factor(x, fedges, f))[0]
                fl.append((up, -up))
            self.flux[comp] = fl
            self.xsec[comp] = []
            if comp != "sig":
                self.det[comp] = self.det_v1(comp)
        return self

    def xsec_templates(self, comp, sample):
        xs = nt.xsec_columns(sample, self.base)
        if not xs:
            return []
        d = nt.component(comp, columns=[self.est, "shwCalE", "passV1Full"] + xs, base=self.base, filters=FIT_FILTER)
        out = []
        for n in sorted({c[4:-2] for c in xs}):
            up, dn = d[f"rXS_{n}up"], d[f"rXS_{n}dn"]
            if np.all(up == 1) and np.all(dn == 1):
                continue
            out.append((h(d[self.est], d["w"] * (up - 1))[0], h(d[self.est], d["w"] * (dn - 1))[0]))
        return out

    def det_ntuple(self, comp, x, w):
        fam = nt.COMPONENTS[comp]["family"]
        hn = h(x, w)[0]
        out = {}
        for pair, (u, dn) in nt.SHIFT_PAIRS[fam].items():
            du, dd = self.ntuple_comp(comp, u), self.ntuple_comp(comp, dn)
            if du is None or dd is None:
                if self.est == "shwCalE":       # fall back to v1's shifted dumps for this pair
                    out[pair] = self.det_v1(comp).get(pair)
                    self.src[f"{comp}:det:{pair}"] = "v1 dumps"
                else:
                    self.missing.append(f"{comp}: detector {pair} samples not collected")
                continue
            self.src[f"{comp}:det:{pair}"] = "ntuples"
            out[pair] = (self.other_mode(comp, hn, h(du[self.est], du["w"])[0]), self.other_mode(comp, hn, h(dd[self.est], dd["w"])[0]))
        for one in nt.SHIFT_ONESIDED[fam]:
            d1 = self.ntuple_comp(comp, one)
            if d1 is not None:
                out[f"os:{one}"] = (self.other_mode(comp, hn, h(d1[self.est], d1["w"])[0]), None)
                self.src[f"{comp}:det:{one}"] = "ntuples"
        return out

    @staticmethod
    def other_mode(comp, hn, hs):
        """C5: 'other' keeps only its total fractional change, spread with the nominal shape."""
        if comp == "obkg":
            return hn * (hs.sum() / hn.sum() - 1.0)
        return hs - hn

    def det_v1(self, comp):
        det = r.detsyst_scaled(comp)
        hn = h(*det["nominal"])[0]
        out = {}
        for pair, (u, dn) in V1_SHIFT.items():
            if det[u] is None and det[dn] is None:
                continue
            # a missing side (v1 has no MEC lldown) is the other side mirrored (Step 1 took it as zero)
            side = lambda sh: self.other_mode(comp, hn, h(*det[sh])[0]) if det[sh] is not None else None
            su, sd = side(u), side(dn)
            out[pair] = (su if su is not None else -sd, sd if sd is not None else -su)
            for sh in (u, dn):
                if det[sh] is None:
                    self.src[f"{comp}:det:{sh}"] = "missing in v1, mirrored from the other side"
        return out


def merge(x, groups):
    x = np.asarray(x)
    if x.ndim == 1:
        return np.array([x[g].sum() for g in groups])
    return np.array([[x[np.ix_(gi, gj)].sum() for gj in groups] for gi in groups])


def run(inp):
    bk = [c for c in nt.BKG if c in inp.nom]
    if "sig" not in inp.nom or len(bk) < 3:
        return {"skipped": "; ".join(inp.missing) or "inputs incomplete"}
    S = inp.nom["sig"]
    B = sum(inp.nom[c] for c in bk)
    mcvar = sum(inp.var[c] for c in bk)
    flux = [(sum(inp.flux[c][k][0] for c in bk), sum(inp.flux[c][k][1] for c in bk)) for k in range(8)]
    pairs = sorted({p for c in bk for p in inp.det.get(c, {}) if inp.det[c][p] is not None})
    det = {}
    for p in pairs:
        ups = [inp.det[c][p][0] for c in bk if inp.det.get(c, {}).get(p) is not None]
        dns = [inp.det[c][p][1] for c in bk if inp.det.get(c, {}).get(p) is not None]
        det[p] = (sum(ups), None if any(x is None for x in dns) else sum(dns))
    xsec = [t for c in bk for t in inp.xsec.get(c, [])]

    def cov(parts):
        V = np.zeros((NB, NB))
        if "stat" in parts:
            V += np.diag(B)
        if "mcstat" in parts:
            V += np.diag(mcvar)
        if "flux" in parts:
            for u, d in flux:
                V += stats.cov_updown(u, d)
        if "det" in parts:
            for u, d in det.values():
                V += stats.cov_updown(u, d) if d is not None else np.outer(u, u)
        if "xsec" in parts:
            for u, d in xsec:
                V += stats.cov_updown(u, d)
        return V

    nb = NB
    sr_bins = [i for i in range(nb) if EDGES[i + 1] <= 1.43 + 1e-9]
    layouts = {"count_sr": [sr_bins], "count_full": [list(range(nb))], "shape8": [[i] for i in range(nb)]}
    ladder = [("stat", ["stat"]), ("+MC stat", ["stat", "mcstat"]), ("+flux PCs", ["stat", "mcstat", "flux"]),
              ("+detector", ["stat", "mcstat", "flux", "det"]), ("+cross section", ["stat", "mcstat", "flux", "det", "xsec"])]
    res = {"edges": EDGES.tolist(), "S": S.tolist(), "B": B.tolist(), "B_components": {c: inp.nom[c].tolist() for c in bk},
           "detector_terms": pairs, "n_xsec": len(xsec), "ladder": {}}
    for name, parts in ladder:
        if name == "+cross section" and not xsec:
            continue
        res["ladder"][name] = {lay: stats.mu90(merge(S, g), merge(cov(parts), g)) for lay, g in layouts.items()}
    # profile likelihood: every template with both sides (interpolated per side, stats.interp)
    nB = [(u, d) for u, d in flux] + [(u, d) for u, d in det.values()] + [(u, d) for u, d in xsec]
    res["profile_shape8"] = stats.profile_mu90(S, B, nB, None, mcvar)
    # the same inputs for the Feldman-Cousins construction (scripts/fc_limit.py), saved by main()
    res["_fc"] = {"S": S, "B": B, "mc_var": mcvar, "templates": [stats.as_updown(t) for t in nB],
                  "names": [f"flux PC{k}" for k in range(8)] + [f"detector {p}" for p in det] + [f"xsec {i}" for i in range(len(xsec))]}
    odd = [0.5 * (u - d) if d is not None else u for u, d in nB]
    res["profile_shape8_oddonly"] = stats.profile_mu90(S, B, odd, None, mcvar)    # the earlier treatment
    res["final_shape8"] = list(res["ladder"].values())[-1]["shape8"]
    # the same final result in each 90 % CL convention (ladder and impacts stay in v1's CLs+b)
    final_parts = ladder[-1][1] if xsec else ladder[-2][1]
    res["conventions"] = {cl: {**{lay: stats.mu90(merge(S, g), merge(cov(final_parts), g), z=z) for lay, g in layouts.items()},
                               "profile_shape8": stats.profile_mu90(S, B, nB, None, mcvar, z=z)}
                          for cl, z in stats.CONVENTIONS.items()}
    res["quoted"] = {"convention": QUOTED_CL, **res["conventions"][QUOTED_CL]}
    res["impacts"] = impacts(S, B, mcvar, flux, det, xsec, layouts)
    return res


def impacts(S, B, mcvar, flux, det, xsec, layouts):
    """Impact of each systematic term on mu90, per layout, in two conventions:
    'drop'  = mu90(all) - mu90(all without the term)   (what removing it would gain);
    'alone' = mu90(stat + term) - mu90(stat)          (its cost on its own).
    The terms are not independent in their effect (they add in the covariance, mu90 is not
    additive), so the drops do not sum to the total; they rank the terms."""
    terms = {"MC stat": np.diag(mcvar)}
    for k, (u, d) in enumerate(flux):
        terms[f"flux PC{k}"] = stats.cov_updown(u, d)
    for p, (u, d) in det.items():
        terms[f"detector {p}"] = stats.cov_updown(u, d) if d is not None else np.outer(u, u)
    if xsec:
        terms[f"cross section ({len(xsec)} systs)"] = sum(stats.cov_updown(u, d) for u, d in xsec)
    Vstat = np.diag(B)
    Vall = Vstat + sum(terms.values())
    out = {}
    for lay, g in layouts.items():
        m = lambda V: stats.mu90(merge(S, g), merge(V, g))
        tot, st = m(Vall), m(Vstat)
        out[lay] = {"all": tot, "stat": st,
                    "terms": {n: {"drop": tot - m(Vall - V), "alone": m(Vstat + V) - st} for n, V in terms.items()}}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=nt.MERGED)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(HERE), "results", "step8"))
    ap.add_argument("--est", default="shwCalE,N0")
    a = ap.parse_args()
    nt.memory_guard()
    os.makedirs(a.out, exist_ok=True)
    L = ["# Step 8: binned-fit sensitivity from the v2 ntuples\n",
         f"Generated by `scripts/step8_fit.py` from `{a.base}`. MC only; {nt.POT_TARGET:.3g} POT; v1 selection; "
         f"fit edges {', '.join(f'{x:g}' for x in EDGES)} GeV. μ₉₀ in 10⁻⁹ μ_B, covariance (Gaussian) Asimov.\n"]
    for est in a.est.split(","):
        inp = Inputs(est, a.base).build()
        res = run(inp)
        res["sources"] = inp.src
        res["missing"] = inp.missing
        fcin = res.pop("_fc", None)
        if fcin is not None:
            with open(os.path.join(a.out, f"fc_inputs_{est}.json"), "w") as f:
                json.dump({"S": fcin["S"], "B": fcin["B"], "mc_var": fcin["mc_var"],
                           "U": [u for u, _ in fcin["templates"]], "D": [d for _, d in fcin["templates"]],
                           "names": fcin["names"], "profile_clsb": res["conventions"]["CLs+b"]["profile_shape8"],
                           "profile_cls": res["conventions"]["CLs"]["profile_shape8"], "sources": inp.src},
                          f, indent=1, default=lambda x: np.asarray(x).tolist())
        with open(os.path.join(a.out, f"fit_{est}.json"), "w") as f:
            json.dump(res, f, indent=1, default=float)
        L.append(f"## {est}\n")
        L.append("Sources: " + "; ".join(f"{k}: {v}" for k, v in inp.src.items()) + "\n")
        if "skipped" in res:
            L.append(f"Not computed: {res['skipped']}.\n")
            continue
        L += ["| rung | count 0.3–1.43 | count 0.3–5 | 8-bin shape |", "|---|---:|---:|---:|"]
        L += [f"| {n} | {row['count_sr']:.3f} | {row['count_full']:.3f} | {row['shape8']:.3f} |" for n, row in res["ladder"].items()]
        L.append("")
        L.append(f"Detector terms: {', '.join(res['detector_terms']) or 'none'}; cross-section systs: {res['n_xsec']}. "
                 f"Profile likelihood (shape, all terms, each template with both sides): {res['profile_shape8']:.3f} "
                 f"(odd part only, as before: {res['profile_shape8_oddonly']:.3f}).")
        q = res["quoted"]
        L += ["", f"**Quoted (v2, {q['convention']}, decision D7):** 8-bin shape μ₉₀ = **{q['shape8']:.3f}** "
              f"(profile {q['profile_shape8']:.3f}); counting 0.3–1.43: {q['count_sr']:.3f}. Feldman–Cousins is a "
              "cross-check (`fc_limit.py`).",
              "", "Final result in each 90 % CL convention (the ladder above and the impacts below are CLs+b, v1's):", "",
              "| convention | count 0.3–1.43 | count 0.3–5 | 8-bin shape | profile, shape |", "|---|---:|---:|---:|---:|"]
        L += [f"| {cl} | {r['count_sr']:.3f} | {r['count_full']:.3f} | {r['shape8']:.3f} | {r['profile_shape8']:.3f} |"
              for cl, r in res["conventions"].items()]
        imp = res["impacts"]
        order = sorted(imp["shape8"]["terms"], key=lambda n: -imp["shape8"]["terms"][n]["drop"])
        L += ["", "Impacts on μ₉₀ (drop = gain if the term were removed from all; alone = cost on top of stat only):", "",
              "| term | shape: drop | shape: alone | count 0.3–1.43: drop | count 0.3–1.43: alone |", "|---|---:|---:|---:|---:|"]
        for n in order:
            a8, sr = imp["shape8"]["terms"][n], imp["count_sr"]["terms"][n]
            L.append(f"| {n} | {a8['drop']:.3f} | {a8['alone']:.3f} | {sr['drop']:.3f} | {sr['alone']:.3f} |")
        L.append(f"| *all / stat only* | *{imp['shape8']['all']:.3f} / {imp['shape8']['stat']:.3f}* | | "
                 f"*{imp['count_sr']['all']:.3f} / {imp['count_sr']['stat']:.3f}* | |")
        L.append("")
        if est == "shwCalE":
            L.append(f"Step 1 (v1 dumps only, same method without cross sections): {STEP1_REF}. "
                     f"Here, up to the detector rung: {res['ladder']['+detector']['shape8']:.3f}. Step 1 takes v1's "
                     f"missing MEC light-level-down sample as zero shift; here it is the up shift mirrored.")
        L.append("")
    with open(os.path.join(a.out, "fit.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
