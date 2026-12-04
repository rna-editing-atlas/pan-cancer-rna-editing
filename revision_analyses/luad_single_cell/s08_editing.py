#!/usr/bin/env python3
"""D-058 E2 (plan E2a-E2e + E3) on Maynard Smart-seq2 pseudobulk groups. Run only after E1 is written and logged.
Index = sum G / sum (A+G) over sites measurable (>=10 reads, >=3 cells) in BOTH groups of a contrast. Cell x site cluster bootstrap
(1,000; resample cells within each group and sites jointly). Per-patient germline-like / noisy site exclusion as in the plan.
Usage: s08_editing.py <tag> [dd|raw]"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
D = Path("data/intermediate/luad_singlecell_2026-11-20/maynard")
tag = sys.argv[1] if len(sys.argv) > 1 else "tier1"; ST = sys.argv[2] if len(sys.argv) > 2 else "dd"
B = 1000; rng = np.random.default_rng(20261120)
cells = pd.read_csv(OUT / f"s06_cells_{tag.split('_')[0]}.tsv", sep="\t", index_col=0); cells = cells[cells.qc_pass]
sites = pd.read_csv(OUT / "s01_all_sites.tsv", sep="\t").set_index("site_id")
fz = pd.read_csv(OUT / "s00_frozen_sites.tsv", sep="\t").set_index("site_id")
SETS = {"dec591": set(fz.index[fz.set == "decrease"]), "rep196": set(fz.index[(fz.set == "decrease") & fz.replicated_P]),
        "inc467": set(fz.index[fz.set == "increase"]), "B0": set(sites.index[sites.set == "B0"])}
parts = []
for bd in sorted(D.iterdir()):
    f = bd / "site_counts.tsv.gz"
    if bd.name.startswith("TEST") or not f.exists(): continue
    parts.append(pd.read_csv(f, sep="\t", usecols=["site_id", "cell", f"A_{ST}", f"G_{ST}", f"other_{ST}"]))
c = pd.concat(parts).rename(columns={f"A_{ST}": "A", f"G_{ST}": "G", f"other_{ST}": "O"})
c = c[c.cell.isin(cells.index)].join(cells[["patient", "tissue", "group"]], on="cell")
c = c[(c.A + c.G) > 0]
# ---------------- per-patient site exclusion (germline-like, noisy)
NONEPI = {"endothelial", "fibroblast_stromal", "smooth_muscle_pericyte", "immune"}
excl = []
for p, d in c.groupby("patient"):
    g = d.groupby(["site_id", "tissue", "group"]).agg(A=("A", "sum"), G=("G", "sum"), O=("O", "sum")).reset_index()
    g["n"] = g.A + g.G; g["af"] = g.G / g.n
    for s, h in g.groupby("site_id"):
        h10 = h[h.n >= 10]; h20 = h[h.n >= 20]
        germ1 = (h10.af >= 0.9).sum() >= 2
        germ2 = len(h20) >= 2 and h20.af.between(0.35, 0.65).all() and h20.group.isin(NONEPI).any()
        noisy = h.O.sum() / max(h.A.sum() + h.G.sum() + h.O.sum(), 1) > 0.10
        if germ1 or germ2 or noisy:
            excl.append({"patient": p, "site_id": s, "germline_like": bool(germ1 or germ2), "noisy": bool(noisy)})
EX = pd.DataFrame(excl, columns=["patient", "site_id", "germline_like", "noisy"]); EX.to_csv(OUT / f"e2_site_exclusions_{tag}_{ST}.tsv", sep="\t", index=False)
exk = set(zip(EX.patient, EX.site_id)); c = c[[(p, s) not in exk for p, s in zip(c.patient, c.site_id)]]


def gmat(p, t, grp):
    """cells x sites A and G matrices for one pseudobulk group (grp may be a tuple of groups)."""
    grps = grp if isinstance(grp, tuple) else (grp,)
    d = c[(c.patient == p) & (c.tissue == t) & c.group.isin(grps)]
    return d


def measurable(d):
    g = d.groupby("site_id").agg(n=("A", lambda v: 0), ncell=("cell", "nunique"))
    tot = (d.A + d.G).groupby(d.site_id).sum()
    return set(tot.index[(tot >= 10) & (g.ncell.reindex(tot.index) >= 3)])


def mats(d, S):
    d = d[d.site_id.isin(S)]; ci = {x: i for i, x in enumerate(sorted(d.cell.unique()))}; si = {x: i for i, x in enumerate(sorted(S))}
    A = np.zeros((len(ci), len(si))); G = np.zeros_like(A)
    for r in d.itertuples(): A[ci[r.cell], si[r.site_id]] += r.A; G[ci[r.cell], si[r.site_id]] += r.G
    return A, G


def contrast(da, db, S, n_cells_a, n_cells_b):
    """returns estimate + bootstrap for index(b) - index(a) on shared sites S; also per-site median difference."""
    S = sorted(S); Aa, Ga = mats(da, S); Ab, Gb = mats(db, S)
    ia = Ga.sum() / (Ga.sum() + Aa.sum()); ib = Gb.sum() / (Gb.sum() + Ab.sum())
    la = Ga.sum(0) / np.maximum(Ga.sum(0) + Aa.sum(0), 1); lb = Gb.sum(0) / np.maximum(Gb.sum(0) + Ab.sum(0), 1)
    bs = np.empty(B)
    for k in range(B):
        ra = rng.integers(0, Aa.shape[0], Aa.shape[0]); rb = rng.integers(0, Ab.shape[0], Ab.shape[0]); rs = rng.integers(0, len(S), len(S))
        a_ = Aa[ra][:, rs].sum(); g_ = Ga[ra][:, rs].sum(); a2 = Ab[rb][:, rs].sum(); g2 = Gb[rb][:, rs].sum()
        bs[k] = g2 / max(g2 + a2, 1) - g_ / max(g_ + a_, 1)
    return {"n_sites": len(S), "index_a": ia, "index_b": ib, "delta_b_minus_a": ib - ia, "ci_low": float(np.percentile(bs, 2.5)), "ci_high": float(np.percentile(bs, 97.5)),
            "median_site_diff": float(np.median(lb - la)), "reads_a": int(Aa.sum() + Ga.sum()), "reads_b": int(Ab.sum() + Gb.sum()), "boot": bs}


ncell = cells.groupby(["patient", "tissue", "group"]).size()
elig = {k for k, v in ncell.items() if v >= 10}
rows, boots = [], {}
for p in sorted(cells.patient.unique()):
    tis = sorted({k[1] for k in elig if k[0] == p})
    specs = []
    for (pp, t, g) in sorted(elig):
        if pp != p: continue
        if t == "tumour" and (p, "TAT", g) in elig: specs.append(("E2a_within_type", ("TAT", g), ("tumour", g)))
    if (p, "tumour", "malignant_epithelial") in elig:
        for ref in (("AT2",), ("AT1", "AT2")):
            if all((p, "TAT", r) in elig for r in ref) or (len(ref) == 2 and any((p, "TAT", r) in elig for r in ref)):
                specs.append(("E2b_malignant_vs_TAT_alveolar", ("TAT", ref if len(ref) > 1 else ref[0]), ("tumour", "malignant_epithelial")))
    for t in tis:
        gs = sorted(g for (pp, tt, g) in elig if pp == p and tt == t)
        for i in range(len(gs)):
            for j in range(i + 1, len(gs)): specs.append(("E2c_between_types", (t, gs[i]), (t, gs[j])))
    for kind, (ta, ga), (tb, gb) in specs:
        da, db = gmat(p, ta, ga), gmat(p, tb, gb); Sa, Sb = measurable(da), measurable(db); sh = Sa & Sb
        for sn, sset in SETS.items():
            S = sh & sset
            key = (p, kind, f"{ta}:{ga}", f"{tb}:{gb}", sn)
            if len(S) < 5:
                rows.append({"patient": p, "kind": kind, "a": key[2], "b": key[3], "set": sn, "n_sites": len(S)}); continue
            r = contrast(da, db, S, None, None); boots[key] = r.pop("boot")
            rows.append({"patient": p, "kind": kind, "a": key[2], "b": key[3], "set": sn, **r})
R = pd.DataFrame(rows)
# difference in differences (decrease or replicated minus B0 / increases), bootstrap draws combined independently per set
did = []
for key in [k for k in boots if k[4] in ("dec591", "rep196")]:
    for ctl in ("B0", "inc467"):
        k2 = key[:4] + (ctl,)
        if k2 not in boots: continue
        d = boots[key] - boots[k2]
        est = float(R.set_index(["patient", "kind", "a", "b", "set"]).loc[key, "delta_b_minus_a"] - R.set_index(["patient", "kind", "a", "b", "set"]).loc[k2, "delta_b_minus_a"])
        did.append({"patient": key[0], "kind": key[1], "a": key[2], "b": key[3], "set": key[4], "minus": ctl, "did": est, "ci_low": float(np.percentile(d, 2.5)), "ci_high": float(np.percentile(d, 97.5))})
DID = pd.DataFrame(did)
R["ci_excludes_0"] = (R.ci_low > 0) | (R.ci_high < 0)
R.to_csv(OUT / f"e2_contrasts_{tag}_{ST}.tsv", sep="\t", index=False); DID.to_csv(OUT / f"e2_did_{tag}_{ST}.tsv", sep="\t", index=False)
# ---------------- E2e Kitagawa decomposition, TAT -> tumour pooled over all QC groups (read-weighted shares), per patient and set
dec = []
for p in sorted(cells[cells.tissue == "TAT"].patient.unique()):
    for sn, sset in SETS.items():
        dn = c[(c.patient == p) & (c.tissue == "TAT")]; dt = c[(c.patient == p) & (c.tissue == "tumour")]
        S = measurable(dn) & measurable(dt) & sset
        if len(S) < 5: dec.append({"patient": p, "set": sn, "n_sites": len(S)}); continue
        def comp(d):
            d = d[d.site_id.isin(S)]; g = d.groupby("group").agg(A=("A", "sum"), G=("G", "sum")); g["n"] = g.A + g.G
            return g.n / g.n.sum(), g.G / g.n, g.G.sum() / g.n.sum()
        wn, en, In = comp(dn); wt, et, It = comp(dt)
        allg = sorted(set(wn.index) | set(wt.index)); wn, wt = wn.reindex(allg, fill_value=0), wt.reindex(allg, fill_value=0)
        en = en.reindex(allg); et = et.reindex(allg); en = en.fillna(et); et = et.fillna(en)
        dec.append({"patient": p, "set": sn, "n_sites": len(S), "pooled_TAT": In, "pooled_tumour": It, "delta": It - In,
                    "composition_term": float(((wt - wn) * en).sum()), "within_term": float((wt * (et - en)).sum()),
                    "shares_TAT": ";".join(f"{k}:{v:.2f}" for k, v in wn.items()), "shares_tumour": ";".join(f"{k}:{v:.2f}" for k, v in wt.items())})
pd.DataFrame(dec).to_csv(OUT / f"e2e_decomposition_{tag}_{ST}.tsv", sep="\t", index=False)
# ---------------- E3 ADAR-family expression
e3 = cells.groupby(["patient", "tissue", "group"]).agg(cells=("gene_reads", "size"), gene_reads=("gene_reads", "sum"), median_reads_per_cell=("gene_reads", "median"),
     **{f"{g}_count": (f"{g}_count", "sum") for g in ("ADAR", "ADARB1", "ADARB2")}, **{f"{g}_det": (f"{g}_count", lambda v: float((v > 0).mean())) for g in ("ADAR", "ADARB1", "ADARB2")}).reset_index()
for g in ("ADAR", "ADARB1", "ADARB2"): e3[f"{g}_cpm"] = e3[f"{g}_count"] / e3.gene_reads * 1e6
e3.to_csv(OUT / f"e3_adar_expression_{tag}.tsv", sep="\t", index=False)
# ---------------- decision rules (plan E2)
verdict = {}
for kind in ("E2a_within_type", "E2b_malignant_vs_TAT_alveolar"):
    sub = R[(R.kind == kind) & (R.set == "dec591") & (R.n_sites >= 20)]
    for grp, h in sub.groupby("b"):
        pts = h.patient.unique(); neg = h[(h.ci_high < 0)]; pos = h[(h.ci_low > 0)]
        dd = DID[(DID.kind == kind) & (DID.b == grp) & (DID.set == "dec591") & (DID.minus == "B0")]
        did_neg = set(dd[dd.did < 0].patient)
        if len(pts) < 2: v = "cannot distinguish (fewer than 2 patients with >=20 shared sites)"
        elif len(neg) == len(pts) and set(neg.patient) <= did_neg: v = "within-type loss supported"
        elif len(pos) >= 2: v = "contradicted"
        else: v = "within-type loss not supported"
        verdict[f"{kind}|{grp}"] = {"patients": list(map(str, pts)), "n_negative_ci": int(len(neg)), "n_positive_ci": int(len(pos)), "verdict": v}
json.dump({"tag": tag, "setting": ST, "excluded_patient_sites": int(len(EX)), "verdicts": verdict}, open(OUT / f"e2_verdicts_{tag}_{ST}.json", "w"), indent=1)
print(json.dumps(verdict, indent=1)); print(R[R.set.isin(["dec591", "B0"]) & R.n_sites.ge(5)].round(4).to_string())
