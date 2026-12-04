#!/usr/bin/env python3
"""Figure 4 — Independent replication (validation cohorts; candidates, models and criteria frozen before the data).
A  directional agreement with discovery per validation cohort (points) and pooled (bars), for the 39 adjusted-significant
   sites and the 2,150 unadjusted-shared sites, each under the adjusted and the unadjusted model
B  sites at meta FDR < 0.05 in discovery and, independently, in validation: unadjusted, adjusted (pooled-residual,
   pre-specified) and adjusted (paired-difference regression; sensitivity analysis added after the frozen tests)
C  FLNA Q2341R: per-cancer adjusted effects in discovery and validation, 95 % CI
D  AZIN1 S367G: validation effects under both models, 95 % CI (same axis range as C)
Source: results/tables/validation/{set_verdicts,validation_candidates_scored}.tsv; results/tables/audit/adjustment_sensitivity_*.tsv;
        processed/discovery/pancancer/pancancer_editing_tn_adjusted.tsv.gz. Protocol v0.7 (frozen 2026-10-22).
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

SV = pd.read_csv(TAB / "validation/set_verdicts.tsv", sep="\t")
V = pd.read_csv(TAB / "validation/validation_candidates_scored.tsv", sep="\t")
SD = pd.read_csv(TAB / "audit/adjustment_sensitivity_discovery.tsv", sep="\t").set_index("model")
SVv = pd.read_csv(TAB / "audit/adjustment_sensitivity_validation.tsv", sep="\t").set_index("model")
disc = pd.read_csv(DATA / "processed/discovery/pancancer/pancancer_editing_tn_adjusted.tsv.gz", sep="\t")
FLNA = "chrX:154351582:-:T>C"; AZIN1 = "chr8:102829408:-:T>C"
COH = ["HNSC", "LUAD", "LIHC", "KIRC"]; MK = {"HNSC": "o", "LUAD": "s", "LIHC": "^", "KIRC": "v"}

fig = figure(WIDTH, 118)
gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0], height_ratios=[1, 1.12], hspace=0.70, wspace=0.42)

# ---------------- A: sign agreement per cohort and pooled ----------------
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
rows = [("S_TN", "V2_adjusted", C["independent"]), ("S_TN", "V2_unadjusted", C["dependent"]),
        ("S_TN_u", "V2_adjusted", C["independent"]), ("S_TN_u", "V2_unadjusted", C["dependent"])]
ypos = [3.0, 2.5, 1.2, 0.7]; src = []
for (st, te, col), yy in zip(rows, ypos):
    r = SV[(SV.set == st) & (SV.test == te)].iloc[0]
    ax.barh(yy, r.sign_agreement, height=0.40, color=col, alpha=0.35, edgecolor="none")
    ax.plot([r.sign_agreement] * 2, [yy - 0.2, yy + 0.2], color=col, lw=1.6, solid_capstyle="butt")
    d = V[(V.set == st) & (V.test == te) & (V.status == "tested")]
    for c in COH:
        x = d[d.cancer == c]
        if len(x):
            f = float((np.sign(x.val_effect) == np.sign(x.disc_effect)).mean())
            ax.scatter([f], [yy], s=13, marker=MK[c], facecolor="white", edgecolor=C["ink"], linewidth=0.7, zorder=5)
            src.append((st, te, c, len(x), f))
    ax.text(1.02, yy, f"{r.sign_agreement:.3f}  {fmt_p(r.binomial_p)}  (n = {int(r.testable):,})", va="center", fontsize=6, color=C["ink"])
    src.append((st, te, "pooled", int(r.testable), float(r.sign_agreement)))
ax.axvline(0.5, ymax=0.74, color=C["grey"], lw=0.7, ls=(0, (3, 2)))
ax.set_yticks([2.75, 0.95]); ax.set_yticklabels(["39 adjusted-\nsignificant sites", "2,150 unadjusted-\nshared sites"])
ax.set_xlim(0, 1.72); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_ylim(0.3, 4.7)
ax.set_xlabel("fraction of testable site–cohort tests with the discovery direction")
ax.set_title("Directional replication")
h = [Patch(facecolor=C["independent"], alpha=0.5, label="adjusted model"), Patch(facecolor=C["dependent"], alpha=0.5, label="unadjusted model")] + \
    [Line2D([], [], marker=MK[c], ls="", markerfacecolor="white", markeredgecolor=C["ink"], markersize=3.6, label=c) for c in COH]
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(-0.02, 1.04), ncol=3, fontsize=6, columnspacing=0.9, handletextpad=0.3, labelspacing=0.25)
despine(ax)

# ---------------- B: independent meta counts ----------------
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
models = [("M0_unadjusted", C["dependent"], None, "unadjusted"), ("M1_primary_AEI+ADAR1+depth", C["independent"], None, "adjusted, pooled-residual"),
          ("PD1_dAEI+dADAR1+ddepth", "white", "////", "adjusted, paired-difference")]
x = np.arange(2); w = 0.26
for j, (m, col, hatch, lab) in enumerate(models):
    vals = [SD.meta_fdr05[m], SVv.meta_fdr05[m]]
    ax.bar(x + (j - 1) * w, vals, width=w * 0.92, color=col, edgecolor=C["independent"] if hatch else "none", linewidth=0.8 if hatch else 0, hatch=hatch, label=lab)
    for xi, v in zip(x, vals):
        ax.text(xi + (j - 1) * w, v * 1.18, f"{int(v):,}", ha="center", fontsize=6, color=C["ink"])
ax.set_yscale("log"); ax.set_ylim(5, 2e5)
ax.set_xticks(x); ax.set_xticklabels([f"discovery\n(7 cancers; {int(SD.sites_tested['M0_unadjusted']):,} sites)", f"validation\n(4 cancers; {int(SVv.sites_tested['M0_unadjusted']):,} sites)"])
ax.set_ylabel("sites at meta FDR < 0.05"); ax.set_title("Independent meta-analyses")
ax.legend(loc="upper right", bbox_to_anchor=(1.04, 1.04), fontsize=6, labelspacing=0.3); despine(ax)

# ---------------- C: FLNA forest ----------------
XL = 1.3
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
rows = []
r = disc[disc.site_id == FLNA].iloc[0]
for c in ["BRCA", "HNSC", "KIRC", "LIHC", "LUAD", "STAD", "THCA"]:
    if pd.notna(r.get(f"effect_{c}")) and pd.notna(r.get(f"se_{c}")):
        rows.append(("discovery", c, r[f"effect_{c}"], r[f"se_{c}"], int(r[f"npairs_{c}"])))
rows.append(("discovery", "meta", r.effect_re, r.se_re, int(r.k_cancers)))
for q in V[(V.site_id == FLNA) & (V.test == "V2_adjusted") & (V.status == "tested")].itertuples():
    rows.append(("validation", q.cancer, q.val_effect, q.val_se, int(q.n)))
F1 = pd.DataFrame(rows, columns=["set", "cancer", "effect", "se", "n"]); yp = np.arange(len(F1))[::-1]
for (i, q), yy in zip(F1.iterrows(), yp):
    col = C["disc"] if q.set == "discovery" else C["val"]
    ax.plot([q.effect - 1.96 * q.se, q.effect + 1.96 * q.se], [yy, yy], color=col, lw=1.2 if q.cancer == "meta" else 0.9, solid_capstyle="round")
    ax.plot([q.effect], [yy], marker="D" if q.cancer == "meta" else "o", color=col, markersize=4.5 if q.cancer == "meta" else 3.0, ls="none")
ax.axvline(0, color=C["ink"], lw=0.6); ax.set_xlim(-XL, XL)
ax.set_yticks(yp); ax.set_yticklabels([f"{c} ({n})" if c != "meta" else f"meta ({n} cancers)" for c, n in zip(F1.cancer, F1.n)])
nd = int((F1.set == "discovery").sum()); ax.axhline(yp[nd - 1] - 0.5, color=C["grey"], lw=0.5, ls=(0, (3, 2)))   # discovery rows above, validation rows below
ax.set_xlabel("adjusted effect, tumour – normal (logit; 95 % CI)")
ax.set_title("FLNA Q2341R")
ax.legend(handles=[Line2D([], [], color=C["disc"], lw=1.2, marker="o", markersize=3, label="discovery"),
                   Line2D([], [], color=C["val"], lw=1.2, marker="o", markersize=3, label="validation")],
          loc="upper right", bbox_to_anchor=(1.03, 1.03), fontsize=6)
despine(ax)

# ---------------- D: AZIN1 forest ----------------
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
rows = []
for model, lab in (("V2_unadjusted", "unadjusted"), ("V2_adjusted", "adjusted")):
    for q in V[(V.site_id == AZIN1) & (V.test == model) & (V.status == "tested")].itertuples():
        rows.append((lab, q.cancer, q.val_effect, q.val_se, int(q.n), q.verdict))
Fz = pd.DataFrame(rows, columns=["model", "cancer", "effect", "se", "n", "verdict"])
order = list(Fz.cancer.unique()); yy = {c: i for i, c in enumerate(order[::-1])}
for q in Fz.itertuples():
    off = 0.18 if q.model == "unadjusted" else -0.18; col = C["dependent"] if q.model == "unadjusted" else C["independent"]
    ax.plot([q.effect - 1.96 * q.se, q.effect + 1.96 * q.se], [yy[q.cancer] + off] * 2, color=col, lw=0.9, solid_capstyle="round")
    ax.plot([q.effect], [yy[q.cancer] + off], "o", color=col, markersize=3)
ax.axvline(0, color=C["ink"], lw=0.6); ax.set_xlim(-XL, XL); ax.set_ylim(-0.6, len(order) - 0.1)
ax.set_yticks(list(yy.values())); ax.set_yticklabels([f"{c} ({int(Fz[Fz.cancer == c].n.iloc[0])})" for c in yy])
ax.set_xlabel("effect, tumour – normal (logit; 95 % CI)"); ax.set_title("AZIN1 S367G (validation)")
ax.legend(handles=[Line2D([], [], color=C["dependent"], lw=1.2, marker="o", markersize=3, label="unadjusted"),
                   Line2D([], [], color=C["independent"], lw=1.2, marker="o", markersize=3, label="adjusted")],
          loc="upper left", bbox_to_anchor=(-0.03, 1.03), fontsize=6)
despine(ax)

save(fig, "Figure4_independent_replication")
out = OUT / "source_data"
pd.DataFrame(src, columns=["set", "test", "cohort", "n_testable", "sign_agreement"]).to_csv(out / "Fig4a_sign_agreement.tsv", sep="\t", index=False)
pd.DataFrame({"model": [m for m, *_ in models], "discovery_fdr05": [int(SD.meta_fdr05[m]) for m, *_ in models],
              "validation_fdr05": [int(SVv.meta_fdr05[m]) for m, *_ in models]}).to_csv(out / "Fig4b_meta_counts.tsv", sep="\t", index=False)
F1.to_csv(out / "Fig4c_FLNA_forest.tsv", sep="\t", index=False); Fz.to_csv(out / "Fig4d_AZIN1_forest.tsv", sep="\t", index=False)
(out / "Fig4a_set_verdicts.tsv").unlink(missing_ok=True)
print(pd.DataFrame(src, columns=["set", "test", "cohort", "n", "agree"]).round(3).to_string(index=False))
