#!/usr/bin/env python3
"""Figure 7 — No statistically supported tumour-versus-normal rewiring of editing-associated correlations.
a permutation p-value distribution for one representative cancer/layer with the attainable resolution and the
  Benjamini-Hochberg bound at the permutation floor
b enrichment of edges at the permutation floor over the null expectation, per cancer and layer, with the implied
  BH-FDR at the floor (no layer reaches 0.05)
c hub candidates: discovery rewiring z vs validation rewiring z (independent cohorts, same cancer)
d site-level rewiring z concordance between discovery and validation cohorts of the same cancer
Source: results/tables/discovery/{rewiring_statistical_assessment,rewiring_functional_universe_summary,
        rewiring_variance_diagnostics}.tsv, results/tables/validation/hub_evidence_updated.tsv,
        processed/{discovery,validation}_rewiring/*/hub_dimensions.tsv.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RA = pd.read_csv(TAB / "discovery/rewiring_statistical_assessment.tsv", sep="\t")
FU = pd.read_csv(TAB / "discovery/rewiring_functional_universe_summary.tsv", sep="\t")
HE = pd.read_csv(TAB / "validation/hub_evidence_updated.tsv", sep="\t")
VD = pd.read_csv(TAB / "discovery/rewiring_variance_diagnostics.tsv", sep="\t")

fig = figure(WIDTH, 96)
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], hspace=0.64, wspace=0.36)

# ---------------- a: permutation p distribution ----------------
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
e = pd.read_csv(DATA / "processed/discovery/rewiring/STAD/rewiring_L1cis.tsv.gz", sep="\t", usecols=["p_perm", "fdr"])
bins = np.linspace(0, 1, 51)
ax.hist(e.p_perm, bins=bins, color=C["lgrey"], edgecolor="none")
exp = len(e) / 50
ax.axhline(exp, color=C["grey"], lw=0.7, ls=(0, (3, 2)))
ax.text(0.98, exp * 1.06, "uniform expectation", fontsize=6, color=C["ink"], ha="right")
floor = e.p_perm.min(); nfloor = int((e.p_perm <= floor).sum())
ax.set_ylim(0, exp * 1.75)
exp_floor = len(e) / 1001.0                      # null expectation for the single smallest attainable P
ax.annotate(f"permutation floor (P = 1/1001)\n{nfloor:,} edges, {nfloor/exp_floor:.1f}$\\times$ the null expectation",
            xy=(floor + 0.012, exp * 1.30), xytext=(0.20, exp * 1.30), fontsize=6, color=C["hi"], va="center",
            arrowprops=dict(arrowstyle="-|>", mutation_scale=5, lw=0.7, color=C["hi"]))
ax.set_xlabel("permutation P (tumour vs normal $\\Delta$z)"); ax.set_ylabel("edges")
ax.set_title("Edge-level resolution (STAD, cis layer)")
ax.text(0.97, 0.06, f"{len(e):,} edges tested\nminimum attainable FDR = {e.fdr.min():.2f}",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=C["ink"])
ax.set_xlim(-0.02, 1.02)
despine(ax)

# ---------------- b: floor enrichment ----------------
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
layers = ["L1cis", "L1trans", "L2"]; disp = {"L1cis": "cis", "L1trans": "trans", "L2": "co-editing"}
cancers = sorted(RA.cancer.unique())
x = np.arange(len(cancers)); w = 0.26
for j, l in enumerate(layers):
    d = RA[RA.layer == l].set_index("cancer").reindex(cancers)
    ax.bar(x + (j - 1) * w, d.enrichment_at_floor, width=w * 0.92,
           color=[C["ink"], C["grey"], C["lgrey"]][j], edgecolor="none", label=disp[l])
ax.axhline(1, color="#1b1b1b", lw=0.6)
for xi, c in enumerate(cancers):
    d = RA[RA.cancer == c]
    if float(d.enrichment_at_floor.max()) == 0:
        ax.text(xi, 0.08, "0", ha="center", fontsize=6, color=C["ink"])
ax.set_xticks(x); ax.set_xticklabels(cancers, rotation=90)
ax.set_ylabel("floor enrichment\n(observed / null)")
ax.set_title("Excess at the permutation floor")
ax.set_ylim(0, 4.9)
ax.text(0.98, 0.86, f"0 of {RA.edges.sum()/1e6:.1f} M edges at FDR < 0.05", transform=ax.transAxes, ha="right", va="top", fontsize=6, color=C["ink"])
ax.legend(loc="upper left", bbox_to_anchor=(-0.01, 1.02), fontsize=6, ncol=3, columnspacing=0.8); despine(ax)

# ---------------- c: hub replication ----------------
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
h = HE.dropna(subset=["v4_best_z"])
ax.scatter(h.rewiring_z, h.v4_best_z, s=16, c=[CANCER.get(c, C["grey"]) for c in h.cancer],
           edgecolor="white", linewidth=0.5, zorder=4)
ax.axhline(1.64, color=C["bad"], lw=0.7, ls=(0, (3, 2)))
ax.axhline(0, color=C["grey"], lw=0.5)
lim = (0, max(h.rewiring_z.max(), 7) * 1.05)
ax.plot(lim, lim, color=C["grey"], lw=0.6, ls=(0, (1, 2)))
ax.set_xlim(lim); ax.set_ylim(-0.6, 6.6)
ax.set_xlabel("discovery rewiring z"); ax.set_ylabel("validation rewiring z")
ax.set_title("Hub candidates in validation")
ax.text(0.97, 0.95, f"{int((h.v4_replicated > 0).sum())} / {len(h)} testable hubs replicate\n"
                    "(z $\\geq$ 1.64 and degree $\\geq$ 80th pct)", transform=ax.transAxes, ha="right", va="top",
        fontsize=6, color=C["ink"])
ax.text(0.03, (1.64 - (-0.6)) / (6.6 - (-0.6)) + 0.02, "replication threshold (z = 1.64)", transform=ax.transAxes,
        fontsize=6, color=C["ink"], bbox=dict(facecolor="white", edgecolor="none", pad=0.4))
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=CANCER[c], label=c, markersize=3.2)
                   for c in sorted(h.cancer.unique())], loc="upper left", bbox_to_anchor=(0.0, 1.0), fontsize=6)
despine(ax)

# ---------------- d: site-level z concordance ----------------
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
rows = []
for c in ["HNSC", "KIRC", "LIHC", "LUAD"]:
    a = pd.read_csv(DATA / f"processed/discovery/rewiring/{c}/hub_dimensions.tsv", sep="\t").set_index("site_id").rewiring_z
    b = pd.read_csv(DATA / f"processed/validation/rewiring/{c}/hub_dimensions.tsv", sep="\t").set_index("site_id").rewiring_z
    i = a.index.intersection(b.index); m = a[i].notna() & b[i].notna()
    rows.append((c, int(m.sum()), stats.spearmanr(a[i][m], b[i][m])[0], float(a[i][m].median()), float(b[i][m].median())))
D = pd.DataFrame(rows, columns=["cancer", "n_sites", "rho", "median_disc", "median_val"])
y = np.arange(len(D))[::-1]
ax.barh(y, D.rho, height=0.5, color=[CANCER[c] for c in D.cancer], edgecolor="none")
ax.axvline(0, color="#1b1b1b", lw=0.6)
for yy, r in zip(y, D.itertuples()):
    ax.text(r.rho + (0.006 if r.rho >= 0 else -0.006), yy, f"{r.rho:.3f}".replace("-", "\u2212"), va="center",
            ha="left" if r.rho >= 0 else "right", fontsize=6, color="#232323")
ax.set_yticks(y); ax.set_yticklabels([f"{c}\nn = {n:,}" for c, n in zip(D.cancer, D.n_sites)], fontsize=6)
ax.set_xlim(-0.3, 0.3)
ax.set_xlabel("Spearman $\\rho$, discovery vs validation rewiring z")
ax.set_title("Site-level score concordance")
despine(ax)

save(fig, "Figure7_network_negative_result")
out = REPO / "results/figures/source_data"
RA.to_csv(out / "Fig7b_floor_enrichment.tsv", sep="\t", index=False)
h[["cancer", "site_id", "gene_name", "classification", "rewiring_z", "v4_best_z", "v4_best_degpct", "v4_replicated"]].to_csv(out / "Fig7c_hub_replication.tsv", sep="\t", index=False)
D.to_csv(out / "Fig7d_z_concordance.tsv", sep="\t", index=False)
print(D.round(3).to_string(index=False)); print("hubs testable", len(h), "replicating", int((h.v4_replicated > 0).sum()))
