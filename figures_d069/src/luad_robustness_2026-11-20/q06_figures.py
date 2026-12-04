#!/usr/bin/env python3
"""D-057 figures. Writes only to results/luad_robustness_2026-11-20/figures.
  RbFig6_robustness                 new main figure: robustness of the LUAD replication and separability of alternative explanations
  RbFigS_adjustment_audit_corrected Fig. S9 of D-056 (FigureS7_adjustment_audit) redrawn with the sentinel-corrected D-040 audit (amendment A3);
                                    the panel code is the frozen code of src/figures/figS_supplementary.py, executed unchanged except for the
                                    two input paths and the output name."""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src/figures"))
import figstyle as fs
from figstyle import C, CANCER, figure, panel_label, despine
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
R = ROOT / "results/luad_robustness_2026-11-20"; FIG = R / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
WIDTH = fs.WIDTH

# ============================================================================ corrected Fig. S9 (frozen panel code)
src = (ROOT / "src/figures/figS_supplementary.py").read_text()
seg = src[src.index("# ---------------- S7: statistical audit of the adjustment"): src.index('save(fig, "FigureS7_adjustment_audit")') + len('save(fig, "FigureS7_adjustment_audit")')]
FIXD = R / "q09_d040_sentinel_fixed"
for a, b in (('TAB / "audit/collinearity_gate3.tsv"', 'FIXD / "collinearity_gate3.tsv"'), ('TAB / "audit/collinearity_gate3b.tsv"', 'FIXD / "collinearity_gate3b.tsv"'),
             ('TAB / "audit/adjustment_sensitivity_gate3.tsv"', 'FIXD / "adjustment_sensitivity_gate3.tsv"'), ('TAB / "audit/adjustment_sensitivity_gate3b.tsv"', 'FIXD / "adjustment_sensitivity_gate3b.tsv"'),
             ('save(fig, "FigureS7_adjustment_audit")', 'fs.save(fig, "RbFigS_adjustment_audit_corrected")')):
    assert seg.count(a) == 1, a; seg = seg.replace(a, b)
exec(seg, {"pd": pd, "np": np, "TAB": fs.TAB, "FIXD": FIXD, "figure": figure, "panel_label": panel_label, "despine": despine, "C": C, "WIDTH": WIDTH, "fs": fs, "save": fs.save})

# ============================================================================ main Fig. 6
R3 = pd.read_csv(R / "q01_R3_summary.tsv", sep="\t"); BT = pd.read_csv(R / "q01_R2_bootstrap.tsv.gz", sep="\t"); NV = pd.read_csv(R / "q02_G5_signflip_validation.tsv", sep="\t")
G2 = pd.read_csv(R / "q02_G2_covariate_sets.tsv", sep="\t"); G2 = G2[G2.set == "validation"]; G3 = pd.read_csv(R / "q02_G3_technical.tsv", sep="\t")
C5 = pd.read_csv(R / "q03b_C5_corrected.tsv", sep="\t"); C3 = pd.read_csv(R / "q03_C3_partial.tsv", sep="\t")
GT = pd.read_csv(R / "q04_C7_gtex_sites.tsv.gz", sep="\t"); S1 = pd.read_csv(R / "q05_S1_subsamples.tsv.gz", sep="\t")
fig = figure(WIDTH, 200); outer = fig.add_gridspec(3, 1, hspace=0.62)
r1 = outer[0].subgridspec(1, 3, wspace=0.62, width_ratios=[1, 1, 1.05]); r2 = outer[1].subgridspec(1, 2, wspace=0.95); r3 = outer[2].subgridspec(1, 2, wspace=0.42)

# A: replication by validation sample size, bootstrap and sign-flip null
ax = fig.add_subplot(r1[0]); panel_label(ax, "A")
rs = R3[R3.design == "random subset"].sort_values("k_pairs"); lt = R3[R3.design == "leave-two-out"].iloc[0]
ax.fill_between(rs.k_pairs, rs.rep_q025, rs.rep_q975, color=C["val"], alpha=0.18, lw=0)
ax.plot(rs.k_pairs, rs.rep_median, color=C["val"], marker="o", ms=3, label="random subsets (median, 95%)")
ax.errorbar([25], [lt.rep_median], yerr=[[lt.rep_median - lt.rep_q025], [lt.rep_q975 - lt.rep_median]], fmt="s", ms=3, color=C["val"], mfc="white", capsize=1.5, lw=0.8, label="leave-two-out")
lo, hi = np.percentile(BT.replicated, [2.5, 97.5])
ax.errorbar([27], [196], yerr=[[196 - lo], [hi - 196]], fmt="D", ms=3.5, color=C["ink"], capsize=1.5, lw=0.8, label="all 27 pairs (patient bootstrap)")
ax.scatter([27.6], [np.percentile(NV.replicated, 95)], marker="_", s=40, color=C["grey"], lw=1.2, label="sign-flip null, 95th percentile")
ax.set_xlim(8, 29); ax.set_ylim(-8, 330); ax.set_yticks([0, 50, 100, 150, 200, 250]); ax.set_xticks([10, 15, 20, 24, 27]); ax.set_xlabel("Validation pairs"); ax.set_ylabel("Replicated decreases (of 318)")
ax.set_title("Replication and uncertainty"); ax.legend(loc="upper left", fontsize=6); despine(ax)
pd.concat([rs.assign(panel="subsets"), R3[R3.design == "leave-two-out"].assign(panel="leave-two-out")]).to_csv(SD / "RbFig6_A.tsv", sep="\t", index=False)

# B: effect retention vs significance retention across activity covariates (validation)
ax = fig.add_subplot(r1[1]); panel_label(ax, "B")
lab = {"(a) AEI only": "a", "(b) ADAR1 only": "b", "(c) depth only": "c", "(d) LOCO-chromosome Alu index + ADAR1 + depth": "d",
       "(e) leave-candidates-out global index + ADAR1 + depth": "e", "(f) primary + log measurable sites + duplicate fraction": "f", "primary (reference)": "P"}
for est, mk in (("PD", "D"), ("PR", "o")):
    g = G2[G2.estimator == est]
    ax.scatter(g.median_retention_decreases, g.replicated_decreases / 318, marker=mk, s=16, facecolor=C["normal"] if est == "PR" else "white", edgecolor=C["normal"], lw=0.8, zorder=3)
    ax.scatter(g.median_retention_increases, g.replicated_increases / 174, marker=mk, s=16, facecolor=C["tumor"] if est == "PR" else "white", edgecolor=C["tumor"], lw=0.8, zorder=3)
    for r in g.itertuples():
        ax.annotate(lab[r.covariates], (r.median_retention_decreases, r.replicated_decreases / 318), xytext=(3, 1), textcoords="offset points", fontsize=6, color=C["ink"])
ax.axhline(196 / 318, color=C["normal"], lw=0.6, ls=(0, (3, 2))); ax.axhline(60 / 174, color=C["tumor"], lw=0.6, ls=(0, (3, 2)))
ax.set_xlim(0.3, 1.25); ax.set_ylim(0, 1.45); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8]); ax.set_xlabel("Median effect retained"); ax.set_ylabel("Fraction replicated")
ax.set_title("Activity adjustment")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C["normal"], ms=3.5, label="LUAD decreases (318)"), Line2D([], [], marker="o", ls="", color=C["tumor"], ms=3.5, label="LUAD increases (174)"),
                   Line2D([], [], marker="o", ls="", mfc=C["grey"], mec=C["grey"], ms=3.5, label="PR"), Line2D([], [], marker="D", ls="", mfc="white", mec=C["grey"], ms=3.5, label="PD"),
                   Line2D([], [], color=C["grey"], ls=(0, (3, 2)), lw=0.6, label="unadjusted")], loc="upper left", fontsize=6, ncol=1, handletextpad=0.3); despine(ax)
G2.to_csv(SD / "RbFig6_B.tsv", sep="\t", index=False)

# C: technical sensitivity
ax = fig.add_subplot(r1[2]); panel_label(ax, "C", dx=-0.62)
short = ["D-056 primary", "≥50 reads", "Δcoverage", "balanced meas.", "Δ editing level", "Wilcoxon", "REDIportal", "Alu only"]
y = np.arange(len(G3))[::-1]; fr = G3.replicated_decreases / G3.testable_decreases
ax.barh(y, fr, color=[C["ink"]] + [C["normal"]] * (len(G3) - 1), height=0.62)
for yy, r, f in zip(y, G3.itertuples(), fr): ax.text(f + 0.01, yy, f"{r.replicated_decreases}/{r.testable_decreases}", va="center", fontsize=6)
ax.set_yticks(y); ax.set_yticklabels(short, fontsize=6); ax.set_xlim(0, 1.0); ax.set_xlabel("Fraction replicated"); ax.set_title("Technical choices"); despine(ax)
G3.to_csv(SD / "RbFig6_C.tsv", sep="\t", index=False)

# D: composition / ADARB1 in the validation PD model
ax = fig.add_subplot(r2[0]); panel_label(ax, "D", dx=-0.42)
nm = ["PD primary", "ΔADARB1", "Δendo + ΔAT1 + ΔAT2", "composition PC1+2", "primary + Δendo", "primary + ΔADARB1"]
y = np.arange(len(C5))[::-1]
ax.barh(y + 0.18, C5.replicated_decreases / 318, height=0.34, color=C["normal"], label="fraction replicated")
ax.barh(y - 0.18, C5.median_retention_decreases, height=0.34, color="white", edgecolor=C["normal"], hatch="////", lw=0.6, label="median effect retained")
for yy, r in zip(y, C5.itertuples()):
    ax.text(max(r.replicated_decreases / 318, r.median_retention_decreases) + 0.03, yy, f"{r.replicated_decreases}/318; SE ×{r.median_se_ratio_decreases:.1f}", va="center", fontsize=6)
ax.set_yticks(y); ax.set_yticklabels(nm, fontsize=6); ax.set_xlim(0, 3.5); ax.set_xticks([0, 0.5, 1, 1.5]); ax.axvline(1, color=C["grey"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlabel("Fraction replicated (solid); median effect retained (hatched)"); ax.set_title("ADARB1 and composition covariates")
ax.text(0.98, 0.55, "27/27 patients:\nlower ADARB1,\nendothelial and\nAT1 signatures", transform=ax.transAxes, ha="right", va="center", fontsize=6, color=C["ink"]); despine(ax)
C5.to_csv(SD / "RbFig6_D.tsv", sep="\t", index=False)

# E: partial associations per patient (C3)
ax = fig.add_subplot(r2[1]); panel_label(ax, "E", dx=-0.62)
rows = [("ADARB1", "compPC1 + compPC2", "ΔADARB1 | comp. PC1+2"), ("endothelial", "ADARB1", "Δendothelial | ΔADARB1"), ("AT2", "ADARB1", "ΔAT2 | ΔADARB1"),
        ("smooth muscle/pericyte", "ADARB1", "Δsmooth muscle | ΔADARB1"), ("ciliated/club", "ADARB1", "Δciliated/club | ΔADARB1"), ("compPC1", "ADARB1", "comp. PC1 | ΔADARB1")]
yy = np.arange(len(rows))[::-1]
for off, st, col in ((0.15, "discovery", C["disc"]), (-0.15, "validation", C["val"])):
    for y0, (t, g, _) in zip(yy, rows):
        r = C3[(C3.set == st) & (C3.target == t) & (C3.given == g)].iloc[0]
        ax.errorbar(r.partial_rho, y0 + off, xerr=[[r.partial_rho - r.ci_low], [r.ci_high - r.partial_rho]], fmt="o", ms=3, color=col, capsize=1.2, lw=0.8, label=st if y0 == yy[0] else None)
ax.axvline(0, color=C["grey"], lw=0.6); ax.set_yticks(yy); ax.set_yticklabels([r[2] for r in rows], fontsize=6); ax.set_xlim(-0.75, 1.0)
ax.set_xlabel("Rank partial ρ, patient mean Δlogit (95% CI)"); ax.set_title("ADARB1 versus composition, per patient"); ax.legend(loc="lower right", fontsize=6); despine(ax)
C3.to_csv(SD / "RbFig6_E.tsv", sep="\t", index=False)

# F: GTEx cross-tissue tracking of ADARB1
ax = fig.add_subplot(r3[0]); panel_label(ax, "F", dx=-0.12)
grp = [("591 decreases", C["normal"], "LUAD decreases"), ("467 increases", C["tumor"], "LUAD increases"), ("background", C["grey"], "background")]
for k, (scope, x0) in enumerate((("all mapped tissues", 0), ("excluding brain (A2)", 4))):
    for j, (cls, col, lb) in enumerate(grp):
        v = GT.loc[GT["class"] == cls, f"rho_ADARB1__{scope}"].dropna().to_numpy()
        bp = ax.boxplot([v], positions=[x0 + j], widths=0.6, patch_artist=True, showfliers=False, medianprops=dict(color=C["ink"], lw=1.0), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
        bp["boxes"][0].set_facecolor(col); bp["boxes"][0].set_alpha(0.75); bp["boxes"][0].set_linewidth(0.5)
        ax.text(x0 + j, -0.98, f"{len(v):,}", ha="center", fontsize=6)
ax.set_xticks([1, 5]); ax.set_xticklabels(["47 GTEx tissues", "34 non-brain tissues"]); ax.axhline(0, color=C["grey"], lw=0.5)
ax.set_ylim(-1.05, 1.5); ax.set_yticks([-1, -0.5, 0, 0.5, 1]); ax.set_ylabel("ρ with tissue ADARB1"); ax.set_title("Cross-tissue ADARB1 tracking (GTEx; exploratory)")
ax.legend(handles=[Patch(facecolor=c, alpha=0.75, label=l) for _, c, l in grp], loc="upper right", fontsize=6, ncol=3); despine(ax)
GT.drop(columns=[c for c in GT.columns if c.startswith("tissues__")]).to_csv(SD / "RbFig6_F.tsv.gz", sep="\t", index=False, compression="gzip")

# G: power-matched per-cancer decreases
ax = fig.add_subplot(r3[1]); panel_label(ax, "G", dx=-0.12)
order = ["LUAD", "HNSC", "LIHC", "STAD", "THCA", "BRCA", "KIRC"]
for k, (n_, x0) in enumerate(((50, 0), (11, 6))):
    g = S1[S1.n_pairs == n_]; cs = [c for c in order if c in set(g.cancer)]
    for j, c in enumerate(cs):
        v = g.loc[g.cancer == c, "decreases"].to_numpy() + 0.5; xs = x0 + j + np.random.default_rng(1).uniform(-0.18, 0.18, len(v))
        ax.scatter(xs, v, s=2.5, color=CANCER[c], alpha=0.5, lw=0); ax.plot([x0 + j - 0.3, x0 + j + 0.3], [np.median(v)] * 2, color=C["ink"], lw=1.0)
        ax.text(x0 + j, 0.3, c, rotation=90, ha="center", va="top", fontsize=6)
    ax.text(x0 + (len(cs) - 1) / 2, 3000, f"{n_} pairs", ha="center", fontsize=6)
ax.set_yscale("log"); ax.set_ylim(0.12, 6000); ax.set_xticks([]); ax.set_xlim(-0.8, 13.6); ax.spines["bottom"].set_visible(False)
ax.set_ylabel("Decreases, FDR < 0.05 (+0.5)"); ax.set_title("Decreases at equal sample size (100 subsamples)"); despine(ax); ax.spines["bottom"].set_visible(False)
S1.to_csv(SD / "RbFig6_G.tsv.gz", sep="\t", index=False, compression="gzip")
fs.save(fig, "RbFig6_robustness")
print("figures written to", FIG)
