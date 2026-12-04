#!/usr/bin/env python3
"""D-058 figure: single-cell evidence on the LUAD editing decrease (supplementary figure candidate).
A  GSE308103 (23 pairs): within-cell-type paired change in ADARB1 (log2 CPM+1, LUAD - Normal), dots = patients        [EX]
B  GSE308103: Kitagawa split of the pooled ADARB1 change into composition and within-type terms, per patient            [EX/CP]
C  composition change of non-immune groups (median log2 ratio), GSE308103 and GSE131907                                  [CP]
D  Maynard Smart-seq2: measurable frozen decrease sites per patient x tissue x cell group (coverage only)               [ED, coverage]
E  Maynard: decrease-site editing index by cell group and tissue (shared-site contrasts), per patient                    [ED]
F  Maynard: within-type tumour - TAT and between-type differences with bootstrap 95% intervals (decreases vs B0)         [ED]
All values from results/luad_singlecell_2026-11-20 tables; source data written next to the figure."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src/figures"))
import figstyle as fs
from figstyle import C, figure, panel_label, despine
R = ROOT / "results/luad_singlecell_2026-11-20"; FIG = R / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
TAG = sys.argv[1] if len(sys.argv) > 1 else "tier1"
NICE = {"AT1": "AT1", "AT2_like": "AT2-like", "AT2": "AT2", "endothelial": "Endothelial", "lymphatic": "Lymphatic", "fibroblast_stromal": "Fibroblast",
        "smooth_muscle_pericyte": "SMC/pericyte", "other_epithelial": "Other epith.", "T_NK": "T/NK", "B_cells": "B", "myeloid": "Myeloid", "mast": "Mast",
        "unassigned": "Unassigned", "malignant_epithelial": "Malignant epith.", "other_nonmalignant_epithelial": "Other epith.", "immune": "Immune"}
ex = pd.read_csv(R / "x02_expression_by_sample_type.tsv", sep="\t"); ep = pd.read_csv(R / "x02_expression_paired.tsv", sep="\t")
dec = pd.read_csv(R / "x02_decomposition_pooled.tsv", sep="\t"); c2 = pd.read_csv(R / "x02_composition_paired.tsv", sep="\t"); c1 = pd.read_csv(R / "x01_composition_paired.tsv", sep="\t")
cov = pd.read_csv(R / f"e1_coverage_by_group_{TAG}.tsv", sep="\t"); con = pd.read_csv(R / f"e2_contrasts_{TAG}_dd.tsv", sep="\t")
fig = figure(fs.WIDTH, 175); g0 = fig.add_gridspec(2, 1, hspace=0.55); gt = g0[0].subgridspec(1, 3, wspace=0.75); gb = g0[1].subgridspec(1, 3, wspace=1.05, width_ratios=[1.0, 1.0, 0.95])

# A
ax = fig.add_subplot(gt[0]); panel_label(ax, "A")
order = ep[(ep.gene == "ADARB1") & (ep.n_pairs >= 10)].sort_values("median_log2_diff").type.tolist(); order = [o for o in order if o != "unassigned"]
rows = []
for i, ty in enumerate(order):
    a = ex[(ex.type == ty) & (ex.cells >= 20)].pivot(index="patient", columns="tissue", values="ADARB1_cpm").dropna()
    d = np.log2(a.LUAD + 1) - np.log2(a.Normal + 1); jit = np.linspace(-0.25, 0.25, len(d))
    ax.scatter(d.values, i + jit, s=4, color=C["normal"], alpha=0.55, lw=0)
    ax.plot([d.median()] * 2, [i - 0.35, i + 0.35], color=C["ink"], lw=1.2)
    q = ep[(ep.gene == "ADARB1") & (ep.type == ty)].iloc[0]
    rows += [{"type": ty, "patient": p, "log2_diff": v, "bh": q.bh_within_gene} for p, v in d.items()]
ax.axvline(0, color=C["grey"], lw=0.6, ls="--"); ax.set_yticks(range(len(order))); ax.set_yticklabels([NICE.get(o, o) for o in order])
ax.set_xlabel("ADARB1, LUAD − normal\n(log2 CPM+1, per patient)"); ax.set_title("GSE308103 nuclei: within type", fontsize=7)
pd.DataFrame(rows).to_csv(SD / "SCFig_A.tsv", sep="\t", index=False); despine(ax)

# B
ax = fig.add_subplot(gt[1]); panel_label(ax, "B")
d = dec[dec.gene == "ADARB1"].sort_values("delta").reset_index(drop=True); x = np.arange(len(d))
ax.bar(x - 0.2, d.composition_term, color=C["grey"], width=0.4, label="composition term")
ax.bar(x + 0.2, d.within_term, color=C["normal"], width=0.4, label="within-type term")
ax.scatter(x, d.delta, s=5, color=C["ink"], zorder=3, label="total change")
ax.axhline(0, color=C["grey"], lw=0.6); ax.set_xticks([]); ax.set_xlabel("patients (n = 23), ordered by change"); ax.set_ylabel("pooled ADARB1 change (CPM)")
ax.set_title("GSE308103: decomposition", fontsize=7); ax.legend(loc="lower right", fontsize=6); d.to_csv(SD / "SCFig_B.tsv", sep="\t", index=False); despine(ax)

# C
ax = fig.add_subplot(gt[2]); panel_label(ax, "C")
a = c2[c2.scope == "nonimmune_assigned"].set_index("type").median_log2_ratio
b = c1[c1.scope == "nonimmune_cells"].set_index("group").median_log2_ratio.rename({"AT2": "AT2_like"})
types = ["AT1", "AT2_like", "endothelial", "fibroblast_stromal", "smooth_muscle_pericyte", "lymphatic"]
y = np.arange(len(types))
ax.barh(y + 0.18, [a.get(t, np.nan) for t in types], height=0.34, color=C["val"], label="GSE308103 (23 pairs; nuclei)")
ax.barh(y - 0.18, [np.clip(b.get(t, np.nan), -4, 4) for t in types], height=0.34, color=C["disc"], label="GSE131907 (10 pairs; cells)")
ax.axvline(0, color=C["grey"], lw=0.6); ax.set_yticks(y); ax.set_yticklabels([NICE.get(t, t) for t in types]); ax.set_xlim(-4.3, 3.2)
ax.set_xlabel("median log2 (tumour / normal share)\nnon-immune cells; clipped at ±4"); ax.legend(loc="upper right", fontsize=5.8, frameon=False)
ax.set_title("Composition (capture-biased)", fontsize=7)
pd.DataFrame({"type": types, "gse308103": [a.get(t, np.nan) for t in types], "gse131907": [b.get(t, np.nan) for t in types]}).to_csv(SD / "SCFig_C.tsv", sep="\t", index=False); despine(ax)

# D: coverage heatmap
ax = fig.add_subplot(gb[0]); panel_label(ax, "D")
GO = ["AT1", "AT2", "endothelial", "fibroblast_stromal", "smooth_muscle_pericyte", "malignant_epithelial", "immune"]
cv = cov[(cov.setting == "dd")].copy(); cv["row"] = cv.patient + " " + cv.tissue
rows_ = sorted(cv.row.unique()); M = np.full((len(rows_), len(GO)), np.nan)
for r in cv[cv.eligible].itertuples():
    if r.group in GO: M[rows_.index(r.row), GO.index(r.group)] = r.measurable_dec591
im = ax.imshow(M, cmap="Blues", vmin=0, vmax=500, aspect="auto")
for i in range(len(rows_)):
    for j in range(len(GO)):
        ax.text(j, i, "–" if np.isnan(M[i, j]) else f"{int(M[i, j])}", ha="center", va="center", fontsize=5, color="white" if (not np.isnan(M[i, j]) and M[i, j] > 300) else C["ink"])
ax.set_xticks(range(len(GO))); ax.set_xticklabels([NICE.get(x, x) for x in GO], rotation=55, ha="right", fontsize=6); ax.set_yticks(range(len(rows_))); ax.set_yticklabels(rows_)
ax.set_title("Maynard: measurable decrease sites (of 591)", fontsize=7); cv.to_csv(SD / "SCFig_D.tsv", sep="\t", index=False)
for sp in ax.spines.values(): sp.set_visible(False)
ax.tick_params(length=0)

def forest(ax, sel, title, xl):
    labs = list(dict.fromkeys(sel.lab)); y = {l: i for i, l in enumerate(labs)}
    for st, col, off, nm in (("dec591", C["normal"], 0.17, "591 decreases"), ("B0", C["grey"], -0.17, "background B0")):
        q = sel[sel.set == st]
        ax.errorbar(q.delta_b_minus_a, [y[l] + off for l in q.lab], xerr=[q.delta_b_minus_a - q.ci_low, q.ci_high - q.delta_b_minus_a], fmt="o", ms=2.5, color=col, lw=0.7, label=nm)
    ax.axvline(0, color=C["grey"], lw=0.6, ls="--"); ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs); ax.invert_yaxis()
    ax.set_xlabel(xl); ax.set_title(title, fontsize=7); ax.legend(fontsize=6, loc="upper left", bbox_to_anchor=(0.0, -0.3), ncol=2); despine(ax)

SH = {"AT1": "AT1", "AT2": "AT2", "endothelial": "Endo", "fibroblast_stromal": "Fib", "malignant_epithelial": "Malig"}
short = lambda s: SH.get(s.split(":", 1)[1], NICE.get(s.split(":", 1)[1], s.split(":", 1)[1])) if "(" not in s else "AT1+AT2"
# E: baseline differences between cell types (TAT: vs AT2; tumour: malignant vs stroma)
ax = fig.add_subplot(gb[1]); panel_label(ax, "E")
e = con[(con.kind == "E2c_between_types") & con.set.isin(["dec591", "B0"])].copy()
keep = (((e.a == "TAT:AT2") & e.b.isin(["TAT:endothelial", "TAT:fibroblast_stromal"])) |
        ((e.a == "TAT:AT1") & (e.b == "TAT:AT2")) |
        (e.a.isin(["tumour:endothelial", "tumour:fibroblast_stromal"]) & (e.b == "tumour:malignant_epithelial")))
e = e[keep & (e.n_sites >= 20)].copy()
e["lab"] = e.patient + " " + e.a.str.split(":").str[0].str.replace("tumour", "T") + " " + e.b.map(short) + "−" + e.a.map(short)
e = e.sort_values(["a", "b", "patient"])
forest(ax, e, "Between cell types, same sample", "editing-index difference\n(shared sites; 95% cell × site bootstrap)")
e.drop(columns="lab").to_csv(SD / "SCFig_E.tsv", sep="\t", index=False)
# F: within type tumour - TAT, and malignant vs TAT alveolar
ax = fig.add_subplot(gb[2]); panel_label(ax, "F")
f = con[con.kind.isin(["E2a_within_type", "E2b_malignant_vs_TAT_alveolar"]) & con.set.isin(["dec591", "B0"]) & (con.n_sites >= 20)].copy()
f = f[(f.kind == "E2b_malignant_vs_TAT_alveolar") | f.b.isin(["tumour:AT2", "tumour:endothelial", "tumour:fibroblast_stromal"])]
f = f[~((f.kind == "E2b_malignant_vs_TAT_alveolar") & f.a.str.contains("AT1"))]
f["lab"] = f.patient + "  " + np.where(f.kind == "E2b_malignant_vs_TAT_alveolar", "Malig(T)−AT2(TAT)", f.b.map(short))
f = f.sort_values(["kind", "b", "patient"])
forest(ax, f, "Tumour − TAT, same patient", "editing-index difference\n(95% cell × site bootstrap)")
f.drop(columns="lab").to_csv(SD / "SCFig_F.tsv", sep="\t", index=False)
fs.save(fig, "SCFig_singlecell_evidence")
