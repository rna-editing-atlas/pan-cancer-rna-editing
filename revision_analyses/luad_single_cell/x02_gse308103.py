#!/usr/bin/env python3
"""D-058 X2 (plan X2 + amendment B6): GSE308103 Flex snRNA-seq, 23 patients, paired 'Normal' vs 'LUAD' libraries.
Pass 1: marker/ADAR gene rows + library sizes for every nucleus; annotate (fixed marker rule). Pass 2: pseudobulk sums per
(library, type) for every gene. Then expression / composition / decomposition tables and the X3 replication reference profile."""
import gzip, re, tarfile, io, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
TAR = ROOT / "data/external/luad_singlecell_2026-11-20/gse308103/GSE308103_RAW.tar"
INT = Path("data/intermediate/luad_singlecell_2026-11-20"); INT.mkdir(parents=True, exist_ok=True)
MK = {"endothelial": ["PECAM1", "CDH5", "VWF", "CLDN5"], "lymphatic": ["PROX1", "CCL21", "LYVE1"], "fibroblast_stromal": ["COL1A1", "COL1A2", "DCN", "LUM"],
      "smooth_muscle_pericyte": ["ACTA2", "MYH11", "RGS5"], "AT1": ["AGER", "RTKN2", "CAV1"], "AT2_like": ["SFTPC", "SFTPB", "NAPSA"],
      "other_epithelial": ["EPCAM", "KRT8", "KRT19"], "T_NK": ["CD3E", "CD2", "NKG7"], "B_cells": ["MS4A1", "CD79A"], "myeloid": ["CD68", "C1QB", "LYZ"],
      "mast": ["TPSAB1", "CPA3", "KIT"]}
G3 = ["ADAR", "ADARB1", "ADARB2"]; KEEP = sorted({g for v in MK.values() for g in v} | set(G3))
tf = tarfile.open(TAR)
mem = {re.match(r"GSM\d+_(P\d+)_(\w+)\.raw", m.name).groups(): m for m in tf.getmembers() if m.name.endswith(".gz")}
libs = [(p, t) for (p, t) in mem if t in ("Normal", "LUAD")]
pats = sorted({p for p, t in libs if (p, "Normal") in mem and (p, "LUAD") in mem}, key=lambda s: int(s[1:]))
libs = [(p, t) for p in pats for t in ("Normal", "LUAD")]


def rows(m):
    f = io.TextIOWrapper(gzip.GzipFile(fileobj=tf.extractfile(m)))
    bc = f.readline().rstrip("\n").split("\t")
    for line in f:
        g, rest = line.rstrip("\n").split("\t", 1); yield bc, g, rest


# pass 1
per = []
for (p, t) in libs:
    keep, lib, ngen, bc = {}, None, None, None
    for bc, g, rest in rows(mem[(p, t)]):
        v = np.fromstring(rest, sep="\t", dtype=np.float32)
        if lib is None: lib = np.zeros(len(v)); ngen = np.zeros(len(v))
        lib += v; ngen += v > 0
        if g in KEEP: keep[g] = v
    d = pd.DataFrame(keep, index=[f"{p}_{t}_{b}" for b in bc]); d["lib"] = lib; d["ngenes"] = ngen; d["patient"] = p; d["tissue"] = t; per.append(d)
    print("pass1", p, t, len(bc), flush=True)
X = pd.concat(per); X["qc"] = (X.ngenes >= 200) & (X.lib >= 300)
missing = {k: [g for g in v if g not in X.columns] for k, v in MK.items()}
Q = X[X.qc]; lc = {g: np.log1p(Q[g] / Q.lib * 1e4) for g in KEEP if g in Q.columns}
z = {g: (v - v.mean()) / (v.std() + 1e-9) for g, v in lc.items()}
sc = pd.DataFrame({k: np.mean([z[g] for g in v if g in z], axis=0) for k, v in MK.items()}, index=Q.index)
s = sc.to_numpy(); o = np.argsort(-s, 1); top = s[np.arange(len(s)), o[:, 0]]; sec = s[np.arange(len(s)), o[:, 1]]
X["type"] = "qc_fail"; X.loc[Q.index, "type"] = np.where((top > 0.5) & (top - sec > 0.25), np.array(list(MK))[o[:, 0]], "unassigned")
X[["patient", "tissue", "lib", "ngenes", "qc", "type"] + G3].to_csv(INT / "gse308103_nuclei.tsv.gz", sep="\t")
# pass 2: pseudobulk per (library, type)
pbs = {}
for (p, t) in libs:
    sub = X[(X.patient == p) & (X.tissue == t)]; ty = sub.type.to_numpy(); ut = sorted(set(ty) - {"qc_fail"})
    idx = {u: np.flatnonzero(ty == u) for u in ut}; acc = {u: [] for u in ut}; genes = []
    for bc, g, rest in rows(mem[(p, t)]):
        v = np.fromstring(rest, sep="\t", dtype=np.float32); genes.append(g)
        for u in ut: acc[u].append(v[idx[u]].sum())
    for u in ut: pbs[(p, t, u)] = pd.Series(acc[u], index=genes)
    print("pass2", p, t, flush=True)
PB = pd.DataFrame(pbs); PB.columns = ["|".join(c) for c in PB.columns]; PB.to_parquet(INT / "gse308103_pseudobulk.parquet")
# ---------------- analyses
Qn = X[X.qc]
agg = Qn.groupby(["patient", "tissue", "type"]).agg(cells=("lib", "size"), lib=("lib", "sum"), **{f"{g}_n": (g, "sum") for g in G3},
                                                     **{f"{g}_det": (g, lambda v: float((v > 0).mean())) for g in G3}).reset_index()
for g in G3: agg[f"{g}_cpm"] = agg[f"{g}_n"] / agg.lib * 1e6
agg.to_csv(OUT / "x02_expression_by_sample_type.tsv", sep="\t", index=False)
ex = []
for ty in sorted(agg.type.unique()):
    for g in G3:
        a = agg[(agg.type == ty) & (agg.cells >= 20)].pivot(index="patient", columns="tissue", values=f"{g}_cpm")
        if not {"Normal", "LUAD"} <= set(a.columns): ex.append({"type": ty, "gene": g, "n_pairs": 0}); continue
        a = a.dropna()
        if len(a) < 3: ex.append({"type": ty, "gene": g, "n_pairs": len(a)}); continue
        lt, ln = np.log2(a.LUAD + 1), np.log2(a.Normal + 1); p = stats.wilcoxon(lt, ln).pvalue if (lt != ln).any() else 1.0
        ex.append({"type": ty, "gene": g, "n_pairs": len(a), "median_cpm_normal": a.Normal.median(), "median_cpm_luad": a.LUAD.median(),
                   "median_log2_diff": float(np.median(lt - ln)), "n_lower_in_luad": int((lt < ln).sum()), "p_signed_rank": p})
ex = pd.DataFrame(ex)
for g in G3:
    m = (ex.gene == g) & ex.get("p_signed_rank", pd.Series(dtype=float)).notna()
    if m.any(): ex.loc[m, "bh_within_gene"] = multipletests(ex.loc[m, "p_signed_rank"], method="fdr_bh")[1]
ex.to_csv(OUT / "x02_expression_paired.tsv", sep="\t", index=False)
nb = agg[(agg.tissue == "Normal") & (agg.cells >= 20)].groupby("type").agg(n_samples=("patient", "nunique"), ADARB1_cpm_median=("ADARB1_cpm", "median"),
     ADAR_cpm_median=("ADAR_cpm", "median"), ADARB2_cpm_median=("ADARB2_cpm", "median"), ADARB1_det_median=("ADARB1_det", "median"))
nb = nb[nb.n_samples >= 5].sort_values("ADARB1_cpm_median", ascending=False); k = int(np.ceil(len(nb) / 3))
nb["ADARB1_high_tertile"] = [i < k for i in range(len(nb))]; nb.to_csv(OUT / "x02_normal_baseline_ADARB1_ranking.tsv", sep="\t")
cnt = Qn[Qn.type != "unassigned"].groupby(["patient", "tissue", "type"]).size().unstack(fill_value=0)
imm = {"T_NK", "B_cells", "myeloid", "mast"}; comp = []
for scope, cols in (("all_assigned", list(cnt.columns)), ("nonimmune_assigned", [c for c in cnt.columns if c not in imm])):
    sub = cnt[cols]; prop = sub.div(sub.sum(1), axis=0)
    for ty in cols:
        t = prop[ty].unstack("tissue").reindex(pats); n = sub.sum(1).unstack("tissue").reindex(pats); cc = sub[ty].unstack("tissue").reindex(pats)
        lr = np.log2((cc.LUAD + 0.5) / (n.LUAD + 1)) - np.log2((cc.Normal + 0.5) / (n.Normal + 1))
        p = stats.wilcoxon(t.LUAD, t.Normal).pvalue if (t.LUAD != t.Normal).any() else 1.0
        comp.append({"scope": scope, "type": ty, "n_pairs": len(pats), "median_prop_normal": t.Normal.median(), "median_prop_luad": t.LUAD.median(),
                     "median_log2_ratio": float(np.median(lr)), "n_lower_in_luad": int((t.LUAD < t.Normal).sum()), "p_signed_rank": p,
                     "ADARB1_high_tertile": bool(nb.ADARB1_high_tertile.get(ty, False))})
comp = pd.DataFrame(comp)
for scn in comp.scope.unique():
    m = comp.scope == scn; comp.loc[m, "bh"] = multipletests(comp.loc[m, "p_signed_rank"], method="fdr_bh")[1]
comp.to_csv(OUT / "x02_composition_paired.tsv", sep="\t", index=False)
dec = []
for p in pats:
    for g in ("ADARB1", "ADAR"):
        s_ = agg[(agg.patient == p) & (agg.type != "unassigned")].pivot(index="type", columns="tissue", values=["lib", f"{g}_n"]).fillna(0)
        L = s_["lib"]; U = s_[f"{g}_n"]; sh = L / L.sum(); e = (U / L.replace(0, np.nan) * 1e6).fillna(0)
        tn, tt = U.Normal.sum() / L.Normal.sum() * 1e6, U.LUAD.sum() / L.LUAD.sum() * 1e6
        compo = float(((sh.LUAD - sh.Normal) * e.Normal).sum()); within = float((sh.LUAD * (e.LUAD - e.Normal)).sum())
        top3 = ((sh.Normal - sh.LUAD) * e.Normal).sort_values(ascending=False).head(3)
        dec.append({"patient": p, "gene": g, "pooled_cpm_normal": tn, "pooled_cpm_luad": tt, "delta": tt - tn, "composition_term": compo, "within_term": within,
                    "top_composition_contributors": ";".join(f"{i}:{v:.2f}" for i, v in top3.items())})
pd.DataFrame(dec).to_csv(OUT / "x02_decomposition_pooled.tsv", sep="\t", index=False)
# reference profile for X3 replication (types with >=50 nuclei; per-library CPM, libraries with >=20 nuclei of the type)
ref = {}
for ty in sorted(set(Qn.type) - {"unassigned"}):
    cols = [c for c in PB.columns if c.endswith("|" + ty) and int(cnt.loc[tuple(c.split("|")[:2]), ty] if tuple(c.split("|")[:2]) in cnt.index else 0) >= 20]
    if (Qn.type == ty).sum() < 50 or not cols: continue
    Y = PB[cols]; ref[ty] = (Y.div(Y.sum(0), axis=1) * 1e6).mean(1)
REFP = pd.DataFrame(ref).rename(columns={"AT2_like": "AT2", "T_NK": "T_cells", "other_epithelial": "other_nonmalignant_epithelial"})
REFP.to_parquet(INT / "ref_profile_gse308103.parquet")
summ = {"patients_paired": len(pats), "nuclei_total": int(len(X)), "nuclei_qc": int(X.qc.sum()), "type_counts": Qn.type.value_counts().to_dict(),
        "missing_markers": missing, "ref_groups": list(REFP.columns)}
json.dump(summ, open(OUT / "x02_summary.json", "w"), indent=1, default=int); print(json.dumps(summ, indent=1, default=int))
print(ex.round(3).to_string()); print(comp.round(3).to_string()); print(nb.round(2).to_string()); print(pd.DataFrame(dec).round(2).to_string())
