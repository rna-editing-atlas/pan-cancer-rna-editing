#!/usr/bin/env python3
"""Figure 3 — Separating global-activity-associated from site-specific tumour-normal editing differences (discovery).
A  pan-cancer paired tumour-normal effects, unadjusted (volcano)
B  the same sites after adjustment for AEI, ADAR1 expression and depth (pre-specified pooled-residual estimator)
C  number of sites at meta FDR < 0.05 under alternative covariate sets and under two estimators
   (pooled-residual, pre-specified; paired-difference regression, unbiased for a site-specific effect)
D  per-cancer retention of the unadjusted effect after adjustment, against the retention expected for a purely
   site-specific effect (spike-in): 1.0 for the paired-difference estimator, 1 - R2(tumour status ~ covariates) for the
   pooled-residual estimator
E  spike-in detection probability of a site-specific effect of size delta (power of the adjusted analyses)
F  unadjusted vs adjusted meta effect for sites significant without adjustment (FLNA, AZIN1 marked)
Source: processed/discovery/pancancer/*.tsv.gz; results/tables/audit/{adjustment_sensitivity,observed_retention,
        spikein_recovery}_discovery.tsv (src/audit/estimator_sensitivity.py; D-040). Adjustment is a statistical decomposition.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

P = DATA / "processed/discovery/pancancer"
U = pd.read_csv(P / "pancancer_editing_tn_unadjusted.tsv.gz", sep="\t")
A = pd.read_csv(P / "pancancer_editing_tn_adjusted.tsv.gz", sep="\t")
SENS = pd.read_csv(TAB / "audit/adjustment_sensitivity_discovery.tsv", sep="\t").set_index("model")
RET = pd.read_csv(TAB / "audit/observed_retention_discovery.tsv", sep="\t")
SPK = pd.read_csv(TAB / "audit/spikein_recovery_discovery.tsv", sep="\t")
FLNA = "chrX:154351582:-:T>C"; AZIN1 = "chr8:102829408:-:T>C"

fig = figure(WIDTH, 124)
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], width_ratios=[1, 1, 0.9], hspace=0.66, wspace=0.72)


def volcano(ax, D, title, col, hl, tx=0.98, ha="right"):
    d = D.dropna(subset=["effect_re", "fdr_re"]).copy(); d["y"] = -np.log10(np.clip(d.fdr_re, 1e-13, 1)); sig = d.fdr_re < 0.05
    ax.scatter(d.effect_re[~sig], d.y[~sig], s=1.2, color=C["lgrey"], linewidth=0, rasterized=True)
    ax.scatter(d.effect_re[sig], d.y[sig], s=3.0, color=col, linewidth=0, rasterized=True)
    ax.axhline(-np.log10(0.05), color=C["grey"], lw=0.5, ls=(0, (3, 2))); ax.axvline(0, color=C["grey"], lw=0.5)
    for s, lab, dx, dy, ha in hl:
        if s in d.site_id.values:
            r = d[d.site_id == s].iloc[0]
            ax.scatter([r.effect_re], [r.y], s=16, facecolor="none", edgecolor=C["ink"], linewidth=0.8, zorder=5)
            ax.annotate(lab, (r.effect_re, r.y), textcoords="offset points", xytext=(dx, dy), fontsize=6, color=C["ink"], ha=ha, fontstyle="italic")
    ax.set_xlabel("meta effect, tumour – normal (logit)"); ax.set_ylabel("–log$_{10}$ FDR"); ax.set_title(title)
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-0.4, 13.5)
    ax.text(tx, 0.97, f"{int(sig.sum()):,} of {len(d):,}\nsites, FDR < 0.05", transform=ax.transAxes, fontsize=6, va="top", ha=ha, color=C["ink"], bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    despine(ax)


ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
volcano(ax, U, "Unadjusted", C["dependent"], [(FLNA, "FLNA", -6, -9, "right"), (AZIN1, "AZIN1", 7, 6, "left")], tx=0.03, ha="left")
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
volcano(ax, A, "Adjusted", C["independent"], [(FLNA, "FLNA", 7, -2, "left"), (AZIN1, "AZIN1", 7, 4, "left")], tx=0.03, ha="left")

# ---------------- C: model sensitivity ----------------
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
rows = [("no adjustment", "M0_unadjusted", None),
        ("depth", "M4_depth_only", "PD4_ddepth_only"),
        ("AEI", "M2_AEI_only", "PD2_dAEI_only"),
        ("ADAR1", "M3_ADAR1_only", "PD3_dADAR1_only"),
        ("AEI + ADAR1 + depth", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"),
        ("… + ADARB1", "M5_primary+ADARB1", "PD5_dAEI+dADAR1+dADARB1+ddepth")]
y = np.arange(len(rows))[::-1]
for yy, (lab, m, pdm) in zip(y, rows):
    if pdm is None:
        ax.barh(yy, SENS.meta_fdr05[m], height=0.62, color=C["dependent"], edgecolor="none")
        ax.text(SENS.meta_fdr05[m] * 1.15, yy, f"{int(SENS.meta_fdr05[m]):,}", va="center", fontsize=6)
    else:
        ax.barh(yy + 0.17, SENS.meta_fdr05[m], height=0.32, color=C["independent"], edgecolor="none")
        ax.barh(yy - 0.17, SENS.meta_fdr05[pdm], height=0.32, color="white", edgecolor=C["independent"], linewidth=0.8, hatch="////")
        ax.text(SENS.meta_fdr05[m] * 1.15, yy + 0.17, f"{int(SENS.meta_fdr05[m]):,}", va="center", fontsize=6)
        ax.text(SENS.meta_fdr05[pdm] * 1.15, yy - 0.17, f"{int(SENS.meta_fdr05[pdm]):,}", va="center", fontsize=6)
ax.set_xscale("log"); ax.set_xlim(5, 6e4); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
ax.set_xlabel("sites at meta FDR < 0.05"); ax.set_title("Model sensitivity")
ax.legend(handles=[Patch(facecolor=C["independent"], label="pooled-residual"),
                   Patch(facecolor="white", edgecolor=C["independent"], hatch="////", label="paired-difference")],
          loc="lower right", bbox_to_anchor=(1.06, -0.02), fontsize=6)
despine(ax)

# ---------------- D: retention observed vs expected ----------------
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d")
cancers = ["BRCA", "HNSC", "KIRC", "LIHC", "LUAD", "STAD", "THCA"]
pdm = RET[RET.model == "PD1_dAEI+dADAR1+ddepth"].set_index("cancer").reindex(cancers)
pool = RET[RET.model == "M1_primary_AEI+ADAR1+depth"].set_index("cancer").reindex(cancers)
exp_pool = SPK[(SPK.model.str.startswith("M1")) & (SPK.delta_logit == 0.3)].iloc[0]
x = np.arange(len(cancers))
ax.axhline(1.0, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color=C["grey"], lw=0.5)
ax.scatter(x - 0.13, pdm.retention_slope, s=20, marker="D", facecolor="white", edgecolor=C["independent"], linewidth=0.9, zorder=4, label="paired-difference")
ax.scatter(x + 0.13, pool.retention_slope, s=20, marker="o", color=C["independent"], linewidth=0, zorder=4, label="pooled-residual")
ax.scatter(x + 0.13, [exp_pool[f"retained_{c}"] for c in cancers], s=46, marker="_", color=C["ink"], linewidth=1.1, zorder=3,
           label="pooled-residual, expected\nif site-specific")
ax.set_xticks(x); ax.set_xticklabels(cancers, rotation=90)
ax.set_ylabel("fraction of unadjusted\neffect retained"); ax.set_ylim(-0.08, 1.75); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_title("Effect retention")
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6, handletextpad=0.3, borderaxespad=0.2, labelspacing=0.3)
despine(ax)

# ---------------- E: power (spike-in detection) ----------------
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e")
for mname, ls, mk, lab in (("M1", "-", "o", "pooled-residual"), ("PD1", (0, (4, 2)), "D", "paired-difference")):
    d = SPK[SPK.model.str.startswith(mname)]
    ax.plot(d.delta_logit, d.detected_at_study_threshold, color=C["independent"], ls=ls, marker=mk, markersize=3.5,
            markerfacecolor=C["independent"] if mname == "M1" else "white", label=f"{lab}, study threshold")
    ax.plot(d.delta_logit, d.detected_nominal_p05, color=C["grey"], ls=ls, marker=mk, markersize=3.5,
            markerfacecolor=C["grey"] if mname == "M1" else "white", label=f"{lab}, P < 0.05")
ax.set_xlabel("spiked site-specific effect $\\delta$ (logit)"); ax.set_ylabel("detection probability")
ax.set_xticks([0.2, 0.3, 0.5]); ax.set_ylim(0, 1.25); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xlim(0.15, 0.55)
ax.set_title("Power of adjusted tests")
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6, labelspacing=0.3); despine(ax)

# ---------------- F: unadjusted vs adjusted effect ----------------
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
m = U[["site_id", "effect_re", "fdr_re"]].rename(columns={"effect_re": "e_u", "fdr_re": "f_u"}).merge(
    A[["site_id", "effect_re", "fdr_re"]].rename(columns={"effect_re": "e_a", "fdr_re": "f_a"}), on="site_id")
sig_u = m[m.f_u < 0.05]; both = sig_u[sig_u.f_a < 0.05]
ax.scatter(sig_u.e_u, sig_u.e_a, s=1.8, color=C["dependent"], alpha=0.35, linewidth=0, rasterized=True, label="unadjusted only")
ax.scatter(both.e_u, both.e_a, s=7, color=C["independent"], linewidth=0, label="also adjusted")
lim = 1.8
ax.plot([-lim, lim], [-lim, lim], color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5)
for s, lab, dx, dy in ((FLNA, "FLNA", -4, 6), (AZIN1, "AZIN1", 5, -8)):
    r = m[m.site_id == s]
    if len(r):
        r = r.iloc[0]; ax.scatter([r.e_u], [r.e_a], s=16, facecolor="none", edgecolor=C["ink"], linewidth=0.8, zorder=5)
        ax.annotate(lab, (r.e_u, r.e_a), textcoords="offset points", xytext=(dx, dy), fontsize=6, color=C["ink"], fontstyle="italic")
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
ax.set_xlabel("unadjusted effect (logit)"); ax.set_ylabel("adjusted effect (logit)"); ax.set_title("Effect attenuation")
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), markerscale=2.0, fontsize=6, handletextpad=0.2, title="FDR < 0.05", title_fontsize=6)
despine(ax)

save(fig, "Figure3_global_vs_site_specific")
out = OUT / "source_data"
m.to_csv(out / "Fig3f_attenuation.tsv.gz", sep="\t", index=False, compression="gzip")
SENS.reset_index()[["model", "sites_tested", "meta_fdr05", "FLNA_effect", "FLNA_fdr", "AZIN1_effect", "AZIN1_fdr"]].to_csv(out / "Fig3c_model_sensitivity.tsv", sep="\t", index=False)
RET.to_csv(out / "Fig3d_retention.tsv", sep="\t", index=False); SPK.to_csv(out / "Fig3de_spikein.tsv", sep="\t", index=False)
for f in ("Fig3c_attenuation.tsv.gz", "Fig3d_classes.tsv", "Fig3e_flow.tsv"):
    (out / f).unlink(missing_ok=True)
print(SENS.meta_fdr05.to_dict())
