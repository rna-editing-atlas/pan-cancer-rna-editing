#!/usr/bin/env python3
"""Figure 6 — Functional annotation of the replicated events and their relation to ADAR isoforms.
a genomic-region and repeat-context composition: all union sites vs the activity-independent set vs the replicated subset
b predicted functional consequences (recoding, splice-proximal, 3'UTR miRNA-seed change, pre-miRNA) — predictions only
c ADAR isoform association of the activity-independent sites: within-patient Delta-editing vs Delta-ADAR1 / Delta-ADARB1
d FLNA editing vs expression signatures in tumours (ISG, proliferation), with partial correlation given AEI
Source: processed/annotation/discovery_sites.annot.tsv.gz, results/tables/discovery/{pancancer_editing_tn_adjusted_shared,
        s_tn_adar_dependence}.tsv, results/tables/validation/validation_candidates_scored.tsv, results/tables/signatures/*.
All functional annotations are sequence-based predictions; no experimental binding or perturbation data are used.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ann = pd.read_csv(DATA / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", low_memory=False,
                  usecols=["site_id", "region", "repeat_class", "recoding", "splice_region_le8nt",
                           "UTR3_seed_sites_gained", "UTR3_seed_sites_lost", "pre_miRNA", "miRNA_seed_position", "gene_name"])
for c in ("recoding", "splice_region_le8nt"):
    ann[c] = ann[c].astype(str).eq("True")
ann["seed_change"] = ann.UTR3_seed_sites_gained.fillna("").astype(str).ne("") | ann.UTR3_seed_sites_lost.fillna("").astype(str).ne("")
ann["premirna"] = ann.pre_miRNA.fillna("").astype(str).ne("") | ann.miRNA_seed_position.fillna("").astype(str).ne("")
S = pd.read_csv(TAB / "discovery/pancancer_editing_tn_adjusted_shared.tsv", sep="\t")
V = pd.read_csv(TAB / "validation/validation_candidates_scored.tsv", sep="\t")
rep_sites = set(V[(V.verdict == "replicated") & (V.set.isin(["S_TN", "C_cis", "C_cis_all"]))].site_id)
AD = pd.read_csv(TAB / "discovery/s_tn_adar_dependence.tsv", sep="\t")
S4 = pd.read_csv(TAB / "signatures/sa4_candidate_sites_vs_signatures.tsv", sep="\t")
FLNA = "chrX:154351582:-:T>C"

fig = figure(WIDTH, 104)
gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1, 1], hspace=0.85, wspace=0.34)

sets = {"all union sites": ann, "adjusted-significant (39)": ann[ann.site_id.isin(S.site_id)],
        "replicated (n = %d)" % len(rep_sites): ann[ann.site_id.isin(rep_sites)]}

# ---------------- a: region composition ----------------
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
regions = ["UTR3", "intron", "exon_nc", "CDS", "UTR5", "intergenic"]
disp = {"UTR3": "3'UTR", "intron": "intron", "exon_nc": "non-coding exon", "CDS": "CDS", "UTR5": "5'UTR", "intergenic": "intergenic"}
cols = ["#1F2933", "#D5DADE", "#8C959D", "#5B6670", "#B9C0C6", "#EEF0F2"]
left = np.zeros(len(sets))
for reg, col in zip(regions, cols):
    v = [100 * (d.region == reg).mean() for d in sets.values()]
    ax.barh(np.arange(len(sets)), v, left=left, height=0.56, color=col, edgecolor="none", label=disp[reg])
    for i, (vi, li) in enumerate(zip(v, left)):
        if vi > 7:
            ax.text(li + vi / 2, i, f"{vi:.0f}", ha="center", va="center", fontsize=6,
                    color="white" if col in ("#1F2933", "#8C959D", "#5B6670") else C["ink"], fontweight="bold")
    left += np.array(v)
ax.set_yticks(np.arange(len(sets))); ax.set_yticklabels(list(sets), fontsize=6)
ax.set_xlabel("sites (%)"); ax.set_xlim(0, 100); ax.invert_yaxis()
ax.set_title("Genomic context")
ax.legend(loc="lower center", bbox_to_anchor=(0.45, -0.62), ncol=6, fontsize=6, columnspacing=0.9, handletextpad=0.3)
despine(ax)

# ---------------- b: predicted consequences ----------------
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.11)
feats = [("recoding", "protein\nrecoding"), ("splice_region_le8nt", "splice region\n($\\leq$8 nt)"),
         ("seed_change", "3'UTR miRNA-\nseed change")]
x = np.arange(len(feats)); w = 0.26
for j, (name, d) in enumerate(sets.items()):
    v = [100 * d[f].mean() for f, _ in feats]
    ax.bar(x + (j - 1) * w, v, width=w, color=[C["lgrey"], C["independent"], C["val"]][j], edgecolor="none", label=name)
    for xi, vi in zip(x, v):
        ax.text(xi + (j - 1) * w, vi * 1.08 + 0.4, f"{vi:.1f}", ha="center", fontsize=6, color=C["ink"])
ax.set_xticks(x); ax.set_xticklabels([l for _, l in feats], fontsize=6)
ax.set_ylabel("sites (%)")
ax.set_title("Predicted consequences")
ax.legend(loc="upper left", bbox_to_anchor=(-0.01, 1.04), fontsize=6)
ax.set_ylim(0, 78)
despine(ax)

# ---------------- c: ADAR isoform association ----------------
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
A = AD[AD.site_id != "__cohort__"]
g = A.groupby(["site_id", "gene"]).agg(k=("cancer", "nunique"), a1=("rho_dADAR1", "median"), b1=("rho_dADARB1", "median")).reset_index()
ax.scatter(g.a1, g.b1, s=11, color=C["lgrey"], linewidth=0, label="activity-independent sites")
fl = g[g.site_id == FLNA]
ax.scatter(fl.a1, fl.b1, s=26, color=C["ink"], linewidth=0, zorder=5)
if len(fl):
    ax.annotate("FLNA", (fl.a1.iloc[0], fl.b1.iloc[0]), textcoords="offset points", xytext=(6, 2),
                fontsize=6, color=C["ink"], fontstyle="italic")
ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5)
ax.set_xlabel("$\\rho$ ($\\Delta$editing, $\\Delta$ADAR1)")
ax.set_ylabel("$\\rho$ ($\\Delta$editing, $\\Delta$ADARB1)")
ax.set_title("ADAR isoform association")
ax.set_xlim(-0.65, 0.65); ax.set_ylim(-0.65, 0.65)
despine(ax)

# ---------------- d: FLNA vs signatures ----------------
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
f = S4[(S4.gene_name == "FLNA") & (S4.signature.isin(["ISG", "PROLIF", "IMM", "STRO"]))]
sig_order = ["PROLIF", "ISG", "IMM", "STRO"]
labels = {"PROLIF": "proliferation", "ISG": "IFN / ISG", "IMM": "immune", "STRO": "stromal"}
cancers = sorted(f.cancer.unique())
x = np.arange(len(sig_order)); w = 0.8 / max(len(cancers), 1)
for i, c in enumerate(cancers):
    d = f[f.cancer == c].set_index("signature").reindex(sig_order)
    ax.bar(x + (i - (len(cancers) - 1) / 2) * w, d.rho.fillna(0), width=w * 0.92, color=CANCER.get(c, C["grey"]),
           edgecolor="none", label=c)
    for xi, (rho, fdr) in enumerate(zip(d.rho.fillna(0), d.fdr)):
        if pd.notna(fdr) and fdr < 0.05:
            ax.text(xi + (i - (len(cancers) - 1) / 2) * w, rho + (0.03 if rho > 0 else -0.08), "*",
                    ha="center", fontsize=7, color="#232323")
ax.axhline(0, color="#1b1b1b", lw=0.6)
ax.set_xticks(x); ax.set_xticklabels([labels[s] for s in sig_order], fontsize=6)
ax.set_ylabel("Spearman $\\rho$")
ax.set_title("FLNA editing vs expression signatures")
ax.set_ylim(-1.0, 1.0)
ax.legend(loc="lower right", bbox_to_anchor=(1.03, -0.03), ncol=4, fontsize=6, columnspacing=0.8, handletextpad=0.3)
ax.text(0.02, 0.95, "* FDR < 0.05", transform=ax.transAxes, fontsize=6, ha="left", va="top", color=C["ink"])
despine(ax)

save(fig, "Figure6_function_and_adar")
out = REPO / "results/figures/source_data"
comp = pd.DataFrame({name: [100 * (d.region == r).mean() for r in regions] for name, d in sets.items()}, index=regions)
comp.to_csv(out / "Fig6a_region_composition.tsv", sep="\t")
pd.DataFrame({name: [100 * d[f].mean() for f, _ in feats] for name, d in sets.items()},
             index=[l for _, l in feats]).to_csv(out / "Fig6b_predicted_consequences.tsv", sep="\t")
g.to_csv(out / "Fig6c_adar_isoform.tsv", sep="\t", index=False)
f.to_csv(out / "Fig6d_FLNA_signatures.tsv", sep="\t", index=False)
print(comp.round(1).to_string()); print("replicated sites in annotation:", len(sets[[k for k in sets if k.startswith("replicated")][0]]))
