#!/usr/bin/env python3
"""r01: figures redrawn for the restructured manuscript (2026-11-20). Writes ONLY results/figure_restructuring/figures
(+ source_data/). Every value is read from the authoritative result files of D-049/D-051/D-053; nothing is recomputed
statistically. Panel code is adapted from revision_analyses/replication_audit/f01_figures_fu.py (FuFigS_adar_adjustment A, B, F)
and revision_analyses/adar1_perturbation_binding/y07_figures.py (AdFigS1); those scripts and their outputs are unchanged.

  ReFig4_activity_linked_increases   main Fig. 4: A ADAR expression associations by class; B effect retention vs ADAR1
                                      association; C change in significance under adjustment (attenuation vs uncertainty);
                                      D ADAR1 depletion response of replicated increases vs patient-tested background
  ReFigS_adar1_cell_line_evidence    supplement: A testability/support per layer (informativeness label corrected to the
                                      mean of the two compared arms); B binding endpoints vs matched background; C assembly
                                      audit; D ADAR mRNA in the perturbation datasets
"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
from figstyle import C, figure, panel_label, despine
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
fs._KEEP = re.compile(fs._KEEP.pattern[:-1] + r"|si[A-Z]|iCLIP|p1[15]0|vs\b|κ)")
OUT = ROOT / "results/figure_restructuring"; FIG = OUT / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
R49 = ROOT / "results/adjustment_reassessment"; Y = ROOT / "results/adar1_perturbation_binding"

# ---------------------------------------------------------------- inputs (authoritative tables)
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); C1 = T[T.in_C1_unadj_sig].copy()
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
Ld = T2[(T2.cancer == "LUAD") & (T2.disc_effect < 0)]
S6 = pd.read_csv(R49 / "r04_attenuation_vs_uncertainty_summary.tsv", sep="\t").set_index("model").loc[["M1", "PD1", "M5", "PD5", "M3", "M4"]]
E = pd.read_csv(Y / "y06_candidate_evidence_table.tsv", sep="\t", index_col=0)
A = pd.read_csv(Y / "y03_a549_stranded_site_stats.tsv.gz", sep="\t", index_col=0)
H = pd.read_csv(Y / "y03_hek_agnostic_site_stats.tsv.gz", sep="\t", index_col=0)
R = pd.read_csv(Y / "y05_set_level.tsv", sep="\t")
QC = pd.read_csv(Y / "y03_library_qc.tsv", sep="\t"); AU = pd.read_csv(Y / "y01_assembly_audit.tsv", sep="\t")
U = pd.read_csv(Y / "y00_universe_U.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "S1", "B", "gene_name"])
up = C1.M0_effect > 0
assert len(C1) == 2656 and int(up.sum()) == 2573 and len(Ld) == 591 and int(U.S1.sum()) == 1203

# ================================================================ Fig. 4
fig = figure(fs.WIDTH, 132); gs = fig.add_gridspec(2, 2, wspace=0.42, hspace=0.62, left=0.09, right=0.98, top=0.94, bottom=0.11)
# A expression associations by class
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
srcA = []
for nm, s_, col, sz in (("Pan-cancer increases", C1[up], C["pos"], 2), ("LUAD decreases", Ld, C["normal"], 3), ("Pan-cancer decreases", C1[~up], C["ink"], 6)):
    ax.scatter(s_.assoc_rho_dADAR1, s_.assoc_rho_dADARB1, s=sz, c=col, alpha=0.5 if sz < 5 else 0.9, lw=0, rasterized=True, label=f"{nm} ({len(s_):,})")
    srcA += [{"class": nm, "site_id": i, "rho_dADAR1": a, "rho_dADARB1": b} for i, a, b in zip(s_.index if "site_id" not in s_ else s_.site_id, s_.assoc_rho_dADAR1, s_.assoc_rho_dADARB1)]
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlim(-0.8, 0.9); ax.set_ylim(-0.8, 0.9)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("ρ, Δediting vs ΔADARB1"); ax.set_title("Association with ADAR expression change")
ax.legend(loc="lower left", markerscale=3, fontsize=6, framealpha=0.85); despine(ax)
pd.DataFrame(srcA).to_csv(SD / "ReFig4A_associations.tsv.gz", sep="\t", index=False, compression="gzip")
# B retention vs ADAR1 association (PD estimator)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); ok = C1.PD1_retention.between(-1, 2)
ax.scatter(C1.assoc_rho_dADAR1[ok & up], C1.PD1_retention[ok & up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True, label="increases")
ax.scatter(C1.assoc_rho_dADAR1[ok & ~up], C1.PD1_retention[ok & ~up], s=5, c=C["neg"], lw=0, label="decreases")
rho_ = stats.spearmanr(C1.assoc_rho_dADAR1[ok], C1.PD1_retention[ok])[0]
ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5); ax.text(0.97, 0.95, f"ρ = {rho_:.2f}", transform=ax.transAxes, ha="right", fontsize=6)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("Effect retained (PD / unadjusted)"); ax.set_title("Effect retained after adjustment (PD)")
ax.legend(loc="lower left", fontsize=6, markerscale=3); despine(ax)
C1.loc[ok, ["gene_name", "M0_effect", "PD1_effect", "PD1_retention", "assoc_rho_dADAR1"]].to_csv(SD / "ReFig4B_retention.tsv.gz", sep="\t", compression="gzip")
# C change in significance under six adjusted models
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c"); xs = np.arange(len(S6))
ax.bar(xs, S6.lost_attenuation_dominant, color=C["dependent"], width=0.7, label="lost: attenuation-dominant")
ax.bar(xs, S6.lost_uncertainty_dominant, bottom=S6.lost_attenuation_dominant, color=C["val"], width=0.7, label="lost: uncertainty-dominant")
ax.bar(xs, S6.kept, bottom=S6.lost, color=C["adj"], width=0.7, label="still FDR < 0.05")
for x, k in zip(xs, S6.kept): ax.text(x, 2656 + 40, f"{int(k):,}", ha="center", fontsize=6)
ax.set_xticks(xs); ax.set_xticklabels(["PR", "PD", "PR + ADARB1", "PD + ADARB1", "ADAR1 only", "Depth only"], rotation=35, ha="right", fontsize=6)
ax.set_ylim(0, 3700); ax.set_yticks([0, 500, 1000, 1500, 2000, 2500]); ax.set_ylabel("Pan-cancer candidates (2,656)"); ax.set_title("Significance after adjustment (common universe)")
ax.legend(loc="upper left", fontsize=6, ncol=2, columnspacing=0.8, handlelength=1.2, frameon=False); despine(ax)
S6.to_csv(SD / "ReFig4C_significance_change.tsv", sep="\t")
# D ADAR1 depletion: replicated increases vs patient-tested background (informative sites)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d"); srcD = []; pos = 0; ticks = []
for nm, P, lab in (("a549", A, "A549 siADAR1\n(GSE147487)"), ("hek", H, "HEK293T ADAR1-KO\n(GSE99249)")):
    P = P.reindex(U.index); inf = P.informative.fillna(False).astype(bool)
    for grp, m, col in (("replicated increases", U.S1 & inf, C["tumor"]), ("background", U.B & inf, C["lgrey"])):
        v = P.delta_logit[m].dropna()
        bp = ax.boxplot(v, positions=[pos], widths=0.6, showfliers=False, patch_artist=True, medianprops={"color": C["ink"], "lw": 0.8}, boxprops={"lw": 0.5}, whiskerprops={"lw": 0.5}, capprops={"lw": 0.5})
        bp["boxes"][0].set_facecolor(col); srcD += [{"dataset": lab.replace("\n", " "), "group": grp, "site_id": s, "delta_logit": x} for s, x in v.items()]
        ax.text(pos, 1.0, f"n = {len(v):,}", ha="center", fontsize=6); pos += 1
    r = R[(R.family == "F3") & (R.endpoint == f"{nm}_dl") & (R.set == "S1") & (R.variant == "primary")].iloc[0]
    ax.text(pos - 1.5, -8.9, f"D = {r.D:.2f}\n({r.D_lo:.2f} to {r.D_hi:.2f})", ha="center", fontsize=6)
    ticks.append(pos - 1.5); pos += 0.6
ax.set_xticks(ticks); ax.set_xticklabels(["A549 siADAR1\n(GSE147487)", "HEK293T ADAR1-KO\n(GSE99249)"], fontsize=6); ax.axhline(0, color=C["grey"], lw=0.6, ls="--")
ax.set_ylim(-9.6, 1.6); ax.set_ylabel("Δlogit editing (depleted − control)"); ax.set_title("Response to ADAR1 depletion (informative sites)")
ax.legend(handles=[Patch(facecolor=C["tumor"], label="replicated increases"), Patch(facecolor=C["lgrey"], label="patient-tested background")], fontsize=6, loc="lower center", bbox_to_anchor=(0.5, 0.17), ncol=1)
despine(ax); pd.DataFrame(srcD).to_csv(SD / "ReFig4D_depletion.tsv.gz", sep="\t", index=False, compression="gzip")
fs.save(fig, "ReFig4_activity_linked_increases")

# ================================================================ Fig. S (ADAR1 cell-line evidence)
fig = figure(fs.WIDTH, 150)
g1 = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.62, left=0.17, right=0.98, top=0.95, bottom=0.62)
g2 = fig.add_gridspec(1, 2, wspace=0.5, left=0.12, right=0.80, top=0.36, bottom=0.08)
S1 = E[E.set_S1]
PAIR = "pair_mean_below_0.05"
layers = [("A549 siADAR1", "a549_response", ["responder_decrease", "adequately_measured_nonresponse", "opposite_increase", "low_baseline", "inadequate_coverage", "not_quantified"]),
          ("HEK293T ADAR1-KO", "hek_response", ["responder_decrease", "adequately_measured_nonresponse", "opposite_increase", "low_baseline", "inadequate_coverage", "not_quantified"]),
          ("CLIP (U87MG)", "clip_category", ["overlap", "proximal", "gene_only", "none_detected", "not_evaluable"]),
          ("iCLIP (HEK293)", "iclip_category", ["overlap", "proximal", "gene_only", "none_detected", "not_evaluable"]),
          ("RIP p110 (HEK293)", "rip110_category", ["overlap", "gene_only", "none_detected"]), ("RIP p150 (HEK293)", "rip150_category", ["overlap", "gene_only", "none_detected"])]
CC = {"responder_decrease": C["tumor"], "adequately_measured_nonresponse": "#E3A6A7", "opposite_increase": C["normal"], "low_baseline": C["lgrey"], "inadequate_coverage": "#ECEFF1", "not_quantified": "white",
      "overlap": C["normal"], "proximal": "#7FA3BF", "gene_only": "#D2DFEA", "none_detected": "#ECEFF1", "not_evaluable": "white"}
LBL = {"responder_decrease": "decrease (FDR < 0.10)", "adequately_measured_nonresponse": "measured, not significant", "opposite_increase": "increase", "low_baseline": "mean of the two arms < 0.05",
       "inadequate_coverage": "< 2 libraries per arm with ≥10 reads", "not_quantified": "no reads", "overlap": "crosslink overlap / inside RIP peak", "proximal": "proximal (CLIP ≤100 nt, iCLIP ≤50 nt)",
       "gene_only": "same gene only", "none_detected": "none detected", "not_evaluable": "not evaluable"}
ax = fig.add_subplot(g1[0, 0]); srcA = []
for i, (nm, col, cats) in enumerate(layers):
    left = 0
    for c in cats:
        n = int((S1[col] == c).sum()); ax.barh(i, n, left=left, color=CC[c], edgecolor=C["grey"] if CC[c] == "white" else "none", lw=0.3, height=0.7)
        if n >= 60: ax.text(left + n / 2, i, f"{n}", ha="center", va="center", fontsize=6, color="white" if CC[c] in (C["tumor"], C["normal"]) else C["ink"])
        left += n; srcA.append({"layer": nm, "category": PAIR if c == "low_baseline" else c, "n_replicated_increases": n})
ax.set_yticks(range(len(layers))); ax.set_yticklabels([l[0] for l in layers], fontsize=6); ax.invert_yaxis(); ax.set_xlim(0, len(S1)); ax.set_xlabel(f"Replicated pan-cancer increases (n = {len(S1):,})")
used = []
for _, _, cats in layers: used += [c for c in cats if c not in used]
fig.legend(handles=[Patch(facecolor=CC[c], edgecolor=C["grey"] if CC[c] == "white" else "none", label=LBL[c]) for c in used], fontsize=6, ncol=3, loc="upper left", bbox_to_anchor=(0.02, 0.535))
panel_label(ax, "a", dx=-0.42, dy=1.1); pd.DataFrame(srcA).to_csv(SD / "ReFigS_adar1_A_testability.tsv", sep="\t", index=False)
ax = fig.add_subplot(g1[0, 1])
EP = [("clip_overlap", "CLIP overlap (primary)"), ("iclip_le50", "iCLIP ≤50 nt"), ("rip110_inside", "inside RIP p110 peak"), ("rip150_inside", "inside RIP p150 peak")]
VAR = [("primary", "o", C["ink"], 4), ("one_site_per_locus", "s", C["grey"], 3), ("no_detectability_strata", "^", C["grey"], 3), ("plus_gene_length_strata", "D", C["grey"], 2.6)]
srcB = []
for i, (ep, nm) in enumerate(EP):
    for j, (v, mk, col, ms) in enumerate(VAR):
        r = R[(R.set == "S1") & (R.background == "B_U") & (R.endpoint == ep) & (R.variant == v)]
        if r.empty: continue
        r = r.iloc[0]; y = i + (j - 1.5) * 0.17
        ax.errorbar(100 * r.D, y, xerr=[[100 * (r.D - r.D_lo)], [100 * (r.D_hi - r.D)]], fmt=mk, color=col, ms=ms, lw=0.7, capsize=0)
        srcB.append({"endpoint": ep, "variant": v, "n_cand": r.n_cand, "n_cand_pos": r.n_cand_pos, "n_bg": r.n_bg, "n_bg_pos": r.n_bg_pos, "p_cand": r.cand_value, "p_bg_weighted": r.bg_value_weighted,
                     "D_pp": 100 * r.D, "lo_pp": 100 * r.D_lo, "hi_pp": 100 * r.D_hi, "P_boot": r.P_boot, "P_adj": r.P_adj})
    rp = R[(R.set == "S1") & (R.background == "B_U") & (R.endpoint == ep) & (R.variant == "primary")].iloc[0]
    EP[i] = (ep, f"{nm}\n{100*rp.cand_value:.1f}% vs {100*rp.bg_value_weighted:.1f}%")
ax.axvline(0, color=C["grey"], lw=0.6, ls="--"); ax.set_yticks(range(len(EP))); ax.set_yticklabels([e[1] for e in EP], fontsize=6); ax.invert_yaxis()
ax.set_xlim(-10, 30); ax.set_xlabel("Difference vs matched background (pp)")
ax.legend(handles=[Line2D([], [], ls="", marker=m, color=c, label=l) for (v, m, c, _), l in zip(VAR, ["primary", "one site per locus", "no detectability strata", "+ gene-length strata"])], fontsize=6, loc="upper right")
panel_label(ax, "b", dx=-0.62, dy=1.1); pd.DataFrame(srcB).to_csv(SD / "ReFigS_adar1_B_binding.tsv", sep="\t", index=False)
ax = fig.add_subplot(g2[0, 0]); srcC = []
ds = [("GSE55361_ADAR1_CLIP_U87MG", "CLIP"), ("GSE230844_iCLIP_ADAR1", "iCLIP"), ("GSE188937_RIP_p110", "p110 RIP"), ("GSE188937_RIP_p150", "p150 RIP")]
for i, (d, nm) in enumerate(ds):
    for j, (interp, col) in enumerate((("native_GRCh38", C["grey"]), ("hg19_lifted_to_GRCh38", C["normal"]))):
        v = AU[(AU.dataset == d) & (AU.interpretation == interp)].sense_to_antisense_only.iloc[0]
        ax.bar(i + (j - 0.5) * 0.38, v, width=0.36, color=col); srcC.append({"dataset": d, "interpretation": interp, "sense_to_antisense_only_ratio": v})
ax.set_yscale("log"); ax.set_xticks(range(len(ds))); ax.set_xticklabels([d[1] for d in ds], fontsize=6, rotation=35, ha="right"); ax.set_ylabel("Sense : antisense-only\ngene overlap")
ax.legend(handles=[Patch(facecolor=C["grey"], label="read as GRCh38"), Patch(facecolor=C["normal"], label="lifted from hg19")], fontsize=6, loc="upper center", ncol=1, frameon=False)
panel_label(ax, "c", dx=-0.42, dy=1.12); pd.DataFrame(srcC).to_csv(SD / "ReFigS_adar1_C_assembly.tsv", sep="\t", index=False)
ax = fig.add_subplot(g2[0, 1]); srcE = []
for i, (coh, arms) in enumerate((("A549", ["A549_control", "A549_siADAR1"]), ("HEK293T", ["WT", "ADAR1KO"]))):
    for j, a in enumerate(arms):
        v = QC[(QC.cohort == coh) & (QC.arm == a)].cpm_ADAR; x = i * 2.6 + j
        ax.scatter(np.full(len(v), x), v, s=10, color=C["grey"] if j == 0 else C["tumor"], edgecolor="white", lw=0.3, zorder=3); ax.plot([x - 0.25, x + 0.25], [v.mean()] * 2, color=C["ink"], lw=0.8)
        srcE += [{"cohort": coh, "arm": a, "cpm_ADAR": c} for c in v]
ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels(["control", "siADAR1", "WT", "KO"], rotation=35, ha="right"); ax.set_ylabel("ADAR mRNA (CPM)"); ax.set_ylim(0, 600)
ax.text(0.5, 585, "A549", ha="center", fontsize=6, va="top"); ax.text(3.1, 585, "HEK293T", ha="center", fontsize=6, va="top"); despine(ax)
panel_label(ax, "d", dx=-0.42, dy=1.12); pd.DataFrame(srcE).to_csv(SD / "ReFigS_adar1_D_adar_expression.tsv", sep="\t", index=False)
fs.save(fig, "ReFigS_adar1_cell_line_evidence")
print("figures written to", FIG)
