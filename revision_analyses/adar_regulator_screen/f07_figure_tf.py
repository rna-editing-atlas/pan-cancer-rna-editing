#!/usr/bin/env python3
"""D-059 supplementary figure: transcriptional-regulator screen for ADAR, ADARB1 and ADARB2 in LUAD.
A  screen funnel per target: TFs tested, discovery candidates (TCGA-LUAD, K = 10 expression PCs), replicated in both
   study cohorts, Tier 1                                                                                   [expression]
B  discovery (TCGA) vs validation (fixed-effect meta of GSE40419 + GSE87340) standardised coefficients     [expression]
C  within-cell-type partial correlation of ADAR with interferon-set TFs, GSE308103 pseudobulk (23 pairs)    [expression]
D  candidate and reference genes vs editing outcomes: standardised coefficient and 95% CI                  [editing]
All values from results/adar_regulator_screen; source data written next to the figure."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
from figstyle import C, figure, panel_label, despine
R = ROOT / "results/adar_regulator_screen"; FIG = R / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
NICE = {"AT1": "AT1", "AT2_like": "AT2-like", "endothelial": "Endothelial", "lymphatic": "Lymphatic", "fibroblast_stromal": "Fibroblast",
        "smooth_muscle_pericyte": "SMC/pericyte", "other_epithelial": "Other epith.", "T_NK": "T/NK", "B_cells": "B", "myeloid": "Myeloid", "mast": "Mast", "unassigned": "Unassigned"}
T = pd.read_csv(R / "f05_tf_all.tsv.gz", sep="\t")
D1 = pd.read_csv(R / "f01_D1_discovery_tcga.tsv.gz", sep="\t")
V = pd.read_csv(R / "f03_celltype_validation.tsv.gz", sep="\t")
L = pd.read_csv(R / "f06_regulator_editing.tsv", sep="\t")
fig = figure(fs.WIDTH, 150); g0 = fig.add_gridspec(2, 2, hspace=0.62, wspace=1.05, width_ratios=[1, 1])

# ---------------- A funnel
ax = fig.add_subplot(g0[0, 0]); panel_label(ax, "A")
stages = ["TFs tested", "Discovery\n(TCGA, FDR < 0.05)", "Replicated in\nboth cohorts", "Tier 1"]
rows = []
tg = ["ADAR", "ADARB1", "ADARB2"]; cols = {"ADAR": C["tumor"], "ADARB1": C["normal"], "ADARB2": C["grey"]}
for i, g in enumerate(tg):
    s = T[T.target == g]
    v = [len(s), int(s.disc_candidate.sum()), int(s.replicated.sum()), int((s.tier == "Tier 1").sum())]
    rows += [{"target": g, "stage": st.replace("\n", " "), "count": c} for st, c in zip(stages, v)]
    y = np.arange(len(stages))[::-1] + (1 - i) * 0.26
    ax.barh(y, [max(c, 0.6) for c in v], height=0.24, color=cols[g], edgecolor="none", label=g)
    for yy, c in zip(y, v):
        ax.text(max(c, 0.6) * 1.18, yy, f"{c:,}", va="center", fontsize=6)
ax.set_xscale("log"); ax.set_xlim(0.5, 2.0e4); ax.set_yticks(np.arange(len(stages))[::-1]); ax.set_yticklabels(stages, fontsize=6)
ax.set_xlabel("TFs (log scale)"); ax.set_title("Screen funnel", fontsize=7)
ax.legend(loc="lower right", fontsize=6, handlelength=0.9)
pd.DataFrame(rows).to_csv(SD / "TFFig_A_funnel.tsv", sep="\t", index=False); despine(ax)

# ---------------- B discovery vs validation
ax = fig.add_subplot(g0[0, 1]); panel_label(ax, "B")
s = T[T.disc_candidate & T.target.isin(["ADAR", "ADARB1"])].copy()
for g, mk in (("ADAR", "o"), ("ADARB1", "s")):
    u = s[s.target == g]
    ax.scatter(u[~u.replicated].disc_beta, u[~u.replicated].meta_beta, s=9, marker=mk, facecolor="white", edgecolor=cols[g], lw=0.6, label=f"{g}, not replicated")
    if u.replicated.any():
        ax.scatter(u[u.replicated].disc_beta, u[u.replicated].meta_beta, s=10, marker=mk, color=cols[g], lw=0, label=f"{g}, replicated")
lab = s[(s.target == "ADAR") & s.tf.isin(["STAT1"])]
for r in lab.itertuples():
    ax.annotate(r.tf, (r.disc_beta, r.meta_beta), xytext=(8, -10), textcoords="offset points", fontsize=6, fontstyle="italic",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=C["ink"]))
lim = (-0.45, 1.0)
ax.plot(lim, lim, color=C["grey"], lw=0.5, ls=(0, (3, 2))); ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5)
ax.set_xlim(lim); ax.set_ylim(-0.6, 1.05)
ax.set_xlabel("discovery coefficient (TCGA-LUAD)"); ax.set_ylabel("validation coefficient\n(GSE40419 + GSE87340)")
ax.set_title("Discovery candidates", fontsize=7)
ax.legend(loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.2, labelspacing=0.25)
s[["target", "tf", "disc_beta", "disc_fdr", "beta_V1", "beta_V2", "meta_beta", "meta_q_candidates", "replicated", "tier"]].to_csv(SD / "TFFig_B_discovery_validation.tsv", sep="\t", index=False)
despine(ax)

# ---------------- C within-type heatmap (ADAR vs IFN set), GSE308103
ax = fig.add_subplot(g0[1, 0]); panel_label(ax, "C")
ifn = ["STAT1", "STAT2", "IRF9", "IRF7", "IRF1", "IRF2", "IRF3"]
h = V[(V.dataset == "GSE308103") & (V.target == "ADAR") & V.tf.isin(ifn)]
cts = [c for c in ["AT1", "AT2_like", "endothelial", "fibroblast_stromal", "smooth_muscle_pericyte", "lymphatic", "myeloid", "T_NK", "B_cells", "mast", "other_epithelial"] if c in set(h.celltype)]
M = h.pivot(index="tf", columns="celltype", values="prho").reindex(index=ifn, columns=cts)
P = h.pivot(index="tf", columns="celltype", values="p").reindex(index=ifn, columns=cts)
from matplotlib.colors import LinearSegmentedColormap
cmap = LinearSegmentedColormap.from_list("div", [C["normal"], "#F2F2F2", C["tumor"]])
im = ax.imshow(M.to_numpy(float), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if P.iloc[i, j] < 0.05:
            ax.text(j, i, "•", ha="center", va="center", fontsize=6, color=C["ink"])
ax.set_xticks(range(len(cts))); ax.set_xticklabels([NICE.get(c, c) for c in cts], rotation=60, ha="right", fontsize=6)
ax.set_yticks(range(len(ifn))); ax.set_yticklabels(ifn, fontsize=6, fontstyle="italic")
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03); cb.set_label("partial ρ", fontsize=6); cb.ax.tick_params(labelsize=6)
ax.set_title("ADAR vs interferon TFs within cell types\n(GSE308103; • P < 0.05)", fontsize=7)
h[["celltype", "tf", "samples", "prho", "p", "prho_ePC3", "p_ePC3"]].to_csv(SD / "TFFig_C_within_type.tsv", sep="\t", index=False)

# ---------------- D links
ax = fig.add_subplot(g0[1, 1]); panel_label(ax, "D", dy=1.27)
outs = [("L1", "TCGA-LUAD tumours (REDIportal AEI)", "Global editing, TCGA"), ("L1", "GSE40419 tumours", "Global editing, GSE40419"),
        ("L1", "GSE87340 tumours", "Global editing, GSE87340"), ("L3", "GSE87340 pairs", "Replicated decreases,\nGSE87340 (out-of-sample)"),
        ("L4", "GSE87340 pairs", "ADARB1-tracking decreases,\nGSE87340")]
genes = [("STAT1", C["tumor"]), ("IRF9", C["dependent"]), ("ADAR", C["disc"]), ("ADARB1", C["normal"])]
rows = []
for j, (lk, dat, lab) in enumerate(outs):
    for k, (g, col) in enumerate(genes):
        r = L[(L.link == lk) & (L.data == dat) & (L.gene == g)]
        if r.empty:
            continue
        r = r.iloc[0]; y = len(outs) - 1 - j + (1.5 - k) * 0.17
        ax.errorbar(r.beta, y, xerr=1.96 * r.se, fmt="o", ms=3, color=col, lw=0.8, capsize=0, label=g if j == 0 else None)
        rows.append({"outcome": lab.replace("\n", " "), "gene": g, "beta": r.beta, "se": r.se, "p": r.p, "n": r.n})
ax.axvline(0, color=C["grey"], lw=0.6, ls="--")
ax.set_yticks(range(len(outs))[::-1]); ax.set_yticklabels([o[2] for o in outs], fontsize=6)
ax.set_xlabel("standardised coefficient (95% CI)"); ax.set_title("Genes vs editing outcomes", fontsize=7, pad=16)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, fontsize=6, handletextpad=0.2, columnspacing=0.8, borderaxespad=0.1)
ax.set_xlim(-1.6, 1.9)
pd.DataFrame(rows).to_csv(SD / "TFFig_D_links.tsv", sep="\t", index=False); despine(ax)
fs.save(fig, "TFFig_regulator_screen")
