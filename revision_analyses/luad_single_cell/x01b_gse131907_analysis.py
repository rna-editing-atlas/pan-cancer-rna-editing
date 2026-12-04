#!/usr/bin/env python3
"""D-058 X1 (plan X1a/X1b + amendment B3 X1c) on GSE131907 lung samples using the authors' annotation.
Inputs: x01a pseudobulk (all genes) + per-cell ADAR counts. Outputs: x01_* tables."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
INT = Path("data/intermediate/luad_singlecell_2026-11-20/gse131907")
G3 = ["ADAR", "ADARB1", "ADARB2"]


def harm(ct, sub):
    if ct == "Epithelial cells":
        if sub in ("tS1", "tS2", "tS3") or not isinstance(sub, str): return "tumour_sample_epithelial"   # amendment B5
        return {"Malignant cells": "malignant_epithelial", "AT2": "AT2", "AT1": "AT1"}.get(sub, "other_nonmalignant_epithelial")
    if isinstance(sub, str) and sub.endswith("ECs"): return "endothelial"
    if ct == "Endothelial cells": return "endothelial"
    if ct == "Fibroblasts": return "smooth_muscle_pericyte" if sub in ("Smooth muscle cells", "Pericytes") else ("mesothelial" if sub == "Mesothelial cells" else "fibroblast_stromal")
    return {"T lymphocytes": "T_cells", "B lymphocytes": "B_cells", "NK cells": "NK_cells", "Myeloid cells": "myeloid", "MAST cells": "mast"}.get(ct, "other")


pc = pd.read_csv(INT / "gse131907_percell_adar.tsv.gz", sep="\t", index_col=0)
pc = pc[pc.Sample_Origin.isin(["nLung", "tLung"])].copy()
pc["group"] = [harm(a, b) for a, b in zip(pc.Cell_type, pc.Cell_subtype)]
pc["patient"] = pc.Sample.str.replace("LUNG_N", "P").str.replace("LUNG_T", "P")
pc["tissue"] = np.where(pc.Sample_Origin == "tLung", "tumour", "normal")
pc["lymphatic"] = pc.Cell_subtype.eq("Lymphatic ECs")
paired = sorted(set(pc[pc.tissue == "tumour"].patient) & set(pc[pc.tissue == "normal"].patient))
# --- X1a expression per sample x group
agg = pc.groupby(["patient", "tissue", "group"]).agg(cells=("lib_umi", "size"), lib=("lib_umi", "sum"),
      **{f"{g}_umi": (g, "sum") for g in G3}, **{f"{g}_det": (g, lambda v: float((v > 0).mean())) for g in G3}).reset_index()
for g in G3: agg[f"{g}_cpm"] = agg[f"{g}_umi"] / agg.lib * 1e6
agg["mean_lib_per_cell"] = agg.lib / agg.cells
agg.to_csv(OUT / "x01_expression_by_sample_group.tsv", sep="\t", index=False)
rows = []
for grp in sorted(agg.group.unique()):
    for g in G3:
        a = agg[(agg.group == grp) & (agg.cells >= 20)].pivot(index="patient", columns="tissue", values=f"{g}_cpm").reindex(paired)
        a = a.dropna() if {"tumour", "normal"} <= set(a.columns) else a.iloc[0:0]
        d = agg[(agg.group == grp) & (agg.cells >= 20)].pivot(index="patient", columns="tissue", values=f"{g}_det").reindex(paired).dropna()
        if not {"tumour", "normal"} <= set(a.columns) or len(a) < 3: rows.append({"group": grp, "gene": g, "n_pairs": len(a)}); continue
        lt, ln = np.log2(a.tumour + 1), np.log2(a.normal + 1)
        p = stats.wilcoxon(lt, ln).pvalue if (lt != ln).any() else 1.0
        rows.append({"group": grp, "gene": g, "n_pairs": len(a), "median_cpm_normal": a.normal.median(), "median_cpm_tumour": a.tumour.median(),
                     "median_log2_diff": float(np.median(lt - ln)), "n_lower_in_tumour": int((lt < ln).sum()), "p_signed_rank": p,
                     "median_det_normal": d.normal.median() if len(d) else np.nan, "median_det_tumour": d.tumour.median() if len(d) else np.nan})
ex = pd.DataFrame(rows)
for g in G3:
    m = (ex.gene == g) & ex.p_signed_rank.notna(); ex.loc[m, "bh_within_gene"] = multipletests(ex.loc[m, "p_signed_rank"], method="fdr_bh")[1]
ex.to_csv(OUT / "x01_expression_paired.tsv", sep="\t", index=False)
# baseline (normal) ranking of groups by ADARB1, defined in nLung only
nb = agg[(agg.tissue == "normal") & (agg.cells >= 20)].groupby("group").agg(n_samples=("patient", "nunique"), ADARB1_cpm_median=("ADARB1_cpm", "median"),
      ADAR_cpm_median=("ADAR_cpm", "median"), ADARB2_cpm_median=("ADARB2_cpm", "median"), ADARB1_det_median=("ADARB1_det", "median"))
nb = nb[nb.n_samples >= 5].sort_values("ADARB1_cpm_median", ascending=False)
k = int(np.ceil(len(nb) / 3)); nb["ADARB1_high_tertile"] = False; nb.iloc[:k, nb.columns.get_loc("ADARB1_high_tertile")] = True
nb.to_csv(OUT / "x01_normal_baseline_ADARB1_ranking.tsv", sep="\t")
# --- X1b composition (all cells and non-immune cells)
imm = {"T_cells", "B_cells", "NK_cells", "myeloid", "mast"}
cnt = pc.groupby(["patient", "tissue", "group"]).size().unstack(fill_value=0)
comp = []
for scope, cols in (("all_cells", list(cnt.columns)), ("nonimmune_cells", [c for c in cnt.columns if c not in imm])):
    sub = cnt[cols]; prop = sub.div(sub.sum(1), axis=0)
    for grp in cols:
        t = prop[grp].unstack("tissue").reindex(paired); n = sub.sum(1).unstack("tissue").reindex(paired); cc = sub[grp].unstack("tissue").reindex(paired)
        lr = np.log2((cc.tumour + 0.5) / (n.tumour + 1)) - np.log2((cc.normal + 0.5) / (n.normal + 1))
        p = stats.wilcoxon(t.tumour, t.normal).pvalue if (t.tumour != t.normal).any() else 1.0
        comp.append({"scope": scope, "group": grp, "n_pairs": len(paired), "median_prop_normal": t.normal.median(), "median_prop_tumour": t.tumour.median(),
                     "median_log2_ratio": float(np.median(lr)), "n_lower_in_tumour": int((t.tumour < t.normal).sum()), "p_signed_rank": p,
                     "ADARB1_high_tertile": bool(nb.ADARB1_high_tertile.get(grp, False))})
comp = pd.DataFrame(comp)
for sc in comp.scope.unique():
    m = comp.scope == sc; comp.loc[m, "bh"] = multipletests(comp.loc[m, "p_signed_rank"], method="fdr_bh")[1]
comp.to_csv(OUT / "x01_composition_paired.tsv", sep="\t", index=False)
# malignant-assignment consistency checks
chk = pc.groupby(["tissue", "group"]).size().unstack(0, fill_value=0)
chk.to_csv(OUT / "x01_group_counts_by_tissue.tsv", sep="\t")
# --- X1c Kitagawa decomposition of pooled CPM change (per patient)
dec = []
for p in paired:
    for g in ("ADARB1", "ADAR"):
        s = agg[agg.patient == p].pivot(index="group", columns="tissue", values=["lib", f"{g}_umi"]).fillna(0)
        L = s["lib"]; U = s[f"{g}_umi"]; sh = L / L.sum(); e = (U / L.replace(0, np.nan) * 1e6).fillna(0)
        tot_n, tot_t = U.normal.sum() / L.normal.sum() * 1e6, U.tumour.sum() / L.tumour.sum() * 1e6
        compo = float(((sh.tumour - sh.normal) * e.normal).sum()); within = float((sh.tumour * (e.tumour - e.normal)).sum())
        top = ((sh.normal - sh.tumour) * e.normal).sort_values(ascending=False).head(3)
        dec.append({"patient": p, "gene": g, "pooled_cpm_normal": tot_n, "pooled_cpm_tumour": tot_t, "delta": tot_t - tot_n,
                    "composition_term": compo, "within_term": within, "check_sum": compo + within, "top_composition_contributors": ";".join(f"{i}:{v:.2f}" for i, v in top.items())})
dec = pd.DataFrame(dec); dec.to_csv(OUT / "x01_decomposition_pooled.tsv", sep="\t", index=False)
print("paired patients", paired); print(ex.to_string()); print(comp.to_string()); print(nb.to_string()); print(dec.to_string())
