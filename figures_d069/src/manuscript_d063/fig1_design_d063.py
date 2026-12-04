#!/usr/bin/env python3
"""D-063 Figure 1 — study design (both independent LUAD validation cohorts) and data quality.
Derived from src/figures/fig1_design_qc.py (unchanged) by src/manuscript_d063/derive_fig1.py; output D063Fig1_design_and_quality
in results/manuscript_d063/figures (the original Figure 1 files are not overwritten).
a horizontal design/workflow diagram (counts from the analysed sample sheets and QC verdicts; text + boxes only)
b per-sample QC gate outcomes, discovery vs validation (results/qc/*/gate_results.tsv)
c ADAR1-knockout control: Alu Editing Index in WT vs ADAR1-KO HEK293T (results/qc/gate1_controls/control_eval.tsv)
d quantifier validation: mpileup vs REDItools3 (results/qc/quant_method_validation/summary.tsv)
e measurable sites per library (matrix_summary.tsv, discovery and validation)
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "figures"))
from figstyle import *
import figstyle as _fs
_fs.OUT = REPO / "results/manuscript_d063/figures"; _fs.OUT.mkdir(parents=True, exist_ok=True); (_fs.OUT / "source_data").mkdir(exist_ok=True)
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D

disc = pd.read_csv(DATA / "intermediate/gate3_sheet.tsv", sep="\t")          # the 716 analysed discovery libraries
val = pd.read_csv(REPO / "metadata/gate3b_samples.tsv", sep="\t")
gate3 = pd.read_csv(QC / "gate3/gate_results.tsv", sep="\t")
gate3b = pd.read_csv(QC / "gate3b/gate_results.tsv", sep="\t")
gate140 = pd.read_csv(QC / "gse140343/gate_results.tsv", sep="\t")
val2 = pd.read_csv(REPO / "metadata/gse140343_samples.tsv", sep="\t"); excl140 = pd.read_csv(QC / "gse140343/exclusions.tsv", sep="\t")
excl3 = pd.read_csv(QC / "gate3/exclusions.tsv", sep="\t")
ctrl = pd.read_csv(QC / "gate1_controls/control_eval.tsv", sep="\t")
qv = pd.read_csv(QC / "quant_method_validation/summary.tsv", sep="\t")
nd, nv = disc.sample_id.nunique(), val.sample_id.nunique()


def npairs(df):
    g = df.groupby("patient_id").tumor_normal.nunique()
    return int((g >= 2).sum())


fig = figure(WIDTH, 122)
gs = fig.add_gridspec(2, 4, height_ratios=[0.68, 1.0], hspace=0.42, wspace=0.62)

# ---------------- a: horizontal design diagram ----------------
ax = fig.add_subplot(gs[0, :]); ax.set_axis_off(); panel_label(ax, "a", dx=-0.012, dy=1.12)
ax.set_xlim(0, 1); ax.set_ylim(0, 1)


def box(x, y, w, h, title, lines, fc="#FFFFFF", ec=C["ink"], tsize=7, lsize=6):
    """Title + body lines laid out inside the box: body occupies the lower 72 % of the height."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.02",
                                linewidth=0.7, edgecolor=ec, facecolor=fc, transform=ax.transAxes, clip_on=False))
    ax.text(x + w / 2, y + h - 0.045 * h / 0.46, title, transform=ax.transAxes, fontsize=tsize, fontweight="bold",
            va="top", ha="center", color=ec)
    n = max(len(lines), 1); top = y + h * 0.70; step = (h * 0.60) / n
    for i, t in enumerate(lines):
        ax.text(x + w / 2, top - i * step, t, transform=ax.transAxes, fontsize=lsize, va="top", ha="center", color="#232323")


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), transform=ax.transAxes, arrowstyle="-|>", mutation_scale=6,
                                 linewidth=0.7, color=C["ink"], clip_on=False, shrinkA=0, shrinkB=0))


W, Y, H = 0.165, 0.50, 0.46
box(0.0, Y, W, H, "Open repositories", ["GEO / SRA / ENA", "tumour + matched", "adjacent normal", "no controlled access"])
arrow(W + 0.004, Y + H / 2, 0.198, Y + H / 2)
box(0.201, Y, 0.205, H, "Uniform processing", ["STAR, unique reads (NH = 1)", "REDItools3 + JACUSA2", "dbSNP / REDIportal / repeats", "mpileup quantification"])
arrow(0.410, Y + H / 2, 0.437, Y + H / 2)
box(0.440, Y, 0.175, H, "Discovery set", [f"{nd} libraries, 10 cancers", f"{npairs(disc)} tumour/normal pairs",
                                              "LUAD: GSE40419", f"QC: PASS, {len(excl3)} excluded"], fc="#EEF0F2", ec=C["disc"])
arrow(0.619, Y + H / 2, 0.646, Y + H / 2)
box(0.649, Y, 0.165, H, "Validation set 1", [f"{nv} libraries, 4 cancers", f"{npairs(val)} pairs (frozen)",
                                           "LUAD: 27 pairs", "QC: PASS, 0 excluded"], fc="#F1ECF5", ec=C["val"])
box(0.835, Y, 0.165, H, "Validation set 2", [f"{val2.sample_id.nunique()} libraries, LUAD", f"{npairs(val2)} pairs (GSE140343)",
                                           "frozen set and test", f"QC: PASS, {len(excl140)} excluded"], fc="#F1ECF5", ec=C["val"])
arrow(0.30, Y - 0.005, 0.30, Y - 0.10)
arrow(0.73, Y - 0.005, 0.73, Y - 0.10)
arrow(0.915, Y - 0.005, 0.915, Y - 0.10)
box(0.0, 0.0, 0.555, 0.40, "Discovery analyses", [
    "global activity (Alu Editing Index, ADAR1/ADARB1)",
    "paired tumour–normal site differences per cancer",
    "LUAD: 591 decrease sites frozen with model and test"], fc="#EEF0F2", ec=C["disc"])
arrow(0.56, 0.20, 0.592, 0.20)
box(0.595, 0.0, 0.405, 0.40, "Independent LUAD tests", [
    "GSE87340: 196 of 318 testable replicated",
    "GSE140343: 395 of 481 testable replicated",
    "both separately: 172; pooled: 420"], fc="#F1ECF5", ec=C["val"])

# ---------------- b: QC gate outcomes ----------------
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "b")
gates = ["Q01", "Q02", "Q03", "Q05", "Q06", "Q07", "Q10", "Q14"]
x = np.arange(len(gates)); h = 0.38
for i, (nm, g) in enumerate([("discovery", gate3), ("validation", gate3b)]):
    d = g[g.gate.isin(gates)].groupby("gate").status.agg(
        warn=lambda s: (s == "WARN").mean(), fail=lambda s: s.str.startswith("FAIL").mean()).reindex(gates)
    ax.bar(x + (i - 0.5) * h, d.warn.fillna(0) * 100, width=h, color=C["lgrey"], edgecolor="none",
           label="WARN" if i == 0 else None)
    ax.bar(x + (i - 0.5) * h, d.fail.fillna(0) * 100, width=h, bottom=d.warn.fillna(0) * 100, color=C["ink"],
           edgecolor="none", label="FAIL" if i == 0 else None)
ax.set_xticks(x); ax.set_xticklabels(gates, rotation=90)
ax.set_ylabel("libraries (%)"); ax.set_ylim(0, 30)
ax.set_title("QC gate outcomes")
ax.text(0.98, 0.80, "left bar: discovery\nright bar: validation", transform=ax.transAxes, fontsize=6, color=C["ink"], ha="right", va="top")
ax.legend(loc="upper right", bbox_to_anchor=(1.02, 1.0)); despine(ax)

# ---------------- c: ADAR1-KO control ----------------
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "c")
row = ctrl[ctrl.cell_line.str.contains("HEK", case=False, na=False)].iloc[0]
vals = [row.AEI_unstranded_wt, row.AEI_unstranded_ko]
ax.bar([0, 1], vals, width=0.5, color=[C["grey"], C["ink"]], edgecolor="none")
for i, v in enumerate(vals):
    ax.text(i, v + max(vals) * 0.03, f"{v:.2f}", ha="center", va="bottom", fontsize=6)
ax.set_xticks([0, 1]); ax.set_xticklabels([f"HEK293T WT\n(n = {int(row.n_wt)})", f"ADAR1-KO\n(n = {int(row.n_ko)})"])
ax.set_ylabel("Alu Editing Index (%)"); ax.set_ylim(0, max(vals) * 1.42)
ax.set_title("ADAR1-knockout control")
ax.text(0.5, 0.88, f"KO/WT = {row.AEI_unstranded_ratio:.2f}", transform=ax.transAxes, ha="center", fontsize=6, color=C["hi"])
despine(ax)

# ---------------- d: quantifier validation ----------------
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "d")
ax.scatter(qv.pearson, qv.slope, s=16, c=[C["tumor"] if t == "tumor" else C["normal"] for t in qv.tumor_normal],
           edgecolor="white", linewidth=0.5, zorder=3)
ax.axhline(1.0, color=C["grey"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlabel("Pearson r vs REDItools3"); ax.set_ylabel("regression slope")
ax.set_xlim(0.9945, 0.9985); ax.set_ylim(0.975, 1.005)
ax.set_xticks([0.995, 0.997, 0.999])
ax.set_title("Quantifier agreement")
ax.text(0.03, 0.05, f"median |$\\Delta$| = {qv.median_abs_delta.median():.3f}\np99 |$\\Delta$| = {qv.p99_abs_delta.median():.3f}",
        transform=ax.transAxes, fontsize=6, va="bottom", color=C["ink"])
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C["tumor"], label="tumour", markersize=3.2),
                   Line2D([], [], marker="o", ls="", color=C["normal"], label="normal", markersize=3.2)],
          loc="upper left", bbox_to_anchor=(-0.01, 1.02)); despine(ax)

# ---------------- e: measurability ----------------
ax = fig.add_subplot(gs[1, 3]); panel_label(ax, "e")
ms = pd.read_csv(DATA / "intermediate/sa1_gate3_cohort/matrix/matrix_summary.tsv", sep="\t")
ms_v = pd.read_csv(DATA / "intermediate/sa1_gate3b_cohort/matrix/matrix_summary.tsv", sep="\t")
parts = [np.log10(ms.measurable.replace(0, np.nan).dropna()), np.log10(ms_v.measurable.replace(0, np.nan).dropna())]
bp = ax.boxplot(parts, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color="white", lw=1.0))
for p, col in zip(bp["boxes"], [C["disc"], C["val"]]):
    p.set_facecolor(col); p.set_edgecolor("none")
rng = np.random.default_rng(1)
for i, p in enumerate(parts):
    ax.scatter(rng.normal(i + 1, 0.055, len(p)), p, s=1.5, color="#2b2b2b", alpha=0.3, zorder=3, linewidth=0)
ax.set_xticks([1, 2]); ax.set_xticklabels([f"discovery\n(n = {len(parts[0])})", f"validation\n(n = {len(parts[1])})"])
ax.set_ylabel("sites with $\\geq$10 reads per library (log$_{10}$)")
ax.set_title("Site measurability")
despine(ax)

save(fig, "D063Fig1_design_and_quality")
print("discovery libs", nd, "pairs", npairs(disc), "| validation libs", nv, "pairs", npairs(val))
