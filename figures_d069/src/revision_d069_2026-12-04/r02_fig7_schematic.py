#!/usr/bin/env python3
"""D-069 main Fig. 7: conceptual schematic (no data plotted; every number printed is taken from the manuscript's verified results
and asserted against the result logs below). Solid boxes/connectors = observed in this study; dashed = possible, unresolved routes.
No direct ADAR1-ADAR2 competition and no established causal pathway are drawn.
Output: <out>/D069Fig7_schematic.{pdf,png,svg} and <out>/source_data/D069Fig7_schematic_values.tsv (values printed in the figure)."""
import argparse, json, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/figures"))
import figstyle as fs
from figstyle import C, figure
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
import pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); a = ap.parse_args()
OUT = Path(a.out); (OUT / "source_data").mkdir(parents=True, exist_ok=True); fs.OUT = OUT

# ---- values printed in the schematic, checked against the result logs
v1 = json.load(open(ROOT / "results/validation_gse140343_2026-11-23/v01_GSE140343_log.json"))
a2 = json.load(open(ROOT / "results/revision_2026-11-18_followup/a02_log.json"))
assert (v1["V1"]["replicated"], v1["V1"]["testable"], v1["V7"]["replicated_in_both_individually"]) == (395, 481, 172)
assert (a2["primary_replicated_decreases"], a2["primary_testable_decreases"]) == (196, 318)
VALS = [("LUAD discovery decreases", "591 sites", "Supplementary Table cancerlevel / Fig. 2"),
        ("GSE87340 replicated / testable", "196/318", "a02_log.json"), ("GSE140343 replicated / testable", "395/481", "v01_GSE140343_log.json"),
        ("replicated in both cohorts separately", "172", "v01_GSE140343_log.json V7"),
        ("per-patient Spearman rho, mean change at decreases vs change in ADARB1 (discovery, GSE87340, GSE140343)", "0.65, 0.80, 0.69", "Fig. 3D; manuscript Results"),
        ("single-cell full-length data", "3 patients", "Supplementary Table singlecell"), ("single-nucleus data", "23 patients", "Supplementary Table singlecell")]
pd.DataFrame(VALS, columns=["item", "value_printed", "source"]).to_csv(OUT / "source_data/D069Fig7_schematic_values.tsv", sep="\t", index=False)

W, H = fs.WIDTH, 78
fig = figure(W, H); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
OBS_FILL, OBS_EDGE, HYP_EDGE = "#EAF1F6", C["normal"], C["grey"]


def box(x, y, w, h, title, body, dashed=False, fill=OBS_FILL, edge=OBS_EDGE, lw=0.8, tsize=7, bsize=6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.6", facecolor="white" if dashed else fill,
                                edgecolor=HYP_EDGE if dashed else edge, lw=lw, ls=(0, (3.2, 2.2)) if dashed else "-", zorder=2))
    ax.text(x + 2.4, y + h - 2.6, title, ha="left", va="top", fontsize=tsize, fontweight="bold", color=C["ink"], zorder=3)
    ax.text(x + 2.4, y + h - 7.4, body, ha="left", va="top", fontsize=bsize, color=C["ink"], linespacing=1.35, zorder=3)


def arrow(p, q, dashed=False, both=False, rad=0.0, color=None):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=("<|-|>" if both else "-|>") if not both or True else "-", mutation_scale=7,
                                 connectionstyle=f"arc3,rad={rad}", lw=0.9, ls=(0, (3.2, 2.2)) if dashed else "-",
                                 color=color or (HYP_EDGE if dashed else C["ink"]), shrinkA=0, shrinkB=0, zorder=4))


def line(p, q, dashed=False, color=None):
    ax.add_line(Line2D([p[0], q[0]], [p[1], q[1]], lw=0.9, ls=(0, (3.2, 2.2)) if dashed else "-", color=color or (HYP_EDGE if dashed else C["ink"]), zorder=4))


# column headers
ax.text(6, H - 3.5, "Observed in patient tissue", ha="left", va="top", fontsize=7, fontweight="bold", color=C["normal"])
ax.text(112, H - 3.5, "Possible routes (unresolved)", ha="left", va="top", fontsize=7, fontweight="bold", color=C["grey"])
ax.add_line(Line2D([6, 98], [H - 8.6, H - 8.6], lw=0.6, color=C["normal"])); ax.add_line(Line2D([112, W - 5], [H - 8.6, H - 8.6], lw=0.6, ls=(0, (3.2, 2.2)), color=C["grey"]))

# observed (solid)
box(6, 46, 92, 21, "Site-selective loss of A-to-I editing in LUAD",
    "591 sites lower in tumour than in matched normal lung\n(LUAD discovery, 58 pairs), against a pan-cancer\nbackground in which most changes are increases that\nfollow ADAR1-associated activity", edge=C["ink"], lw=1.0)
box(6, 12, 44, 24, "Replicated in independent\npatients",
    "\nReplicated of testable sites:\nGSE87340, 196 of 318\nGSE140343, 395 of 481\n172 replicated in both cohorts")
box(54, 12, 44, 24, "Lower ADARB1 (ADAR2)\nexpression in tumours",
    "\nPer patient, editing loss tracks\nthe ADARB1 decrease\n(Spearman ρ 0.65, 0.80, 0.69)")
arrow((28, 46), (28, 36.4))                                     # set -> replication (tested)
line((76, 46), (76, 36.4)); ax.text(77.4, 41.2, "association", ha="left", va="center", fontsize=6, color=C["ink"])
ax.text(29.4, 41.2, "tested in", ha="left", va="center", fontsize=6, color=C["ink"])

# hypotheses (dashed)
box(112, 46, W - 117, 21, "Change in tissue composition",
    "Cancer cells replace endothelial- and alveolar-\nrich lung; editing at these sites is higher in\nfibroblasts and endothelial cells than in AT2\nand cancer cells (single-cell, 3 patients)", dashed=True)
box(112, 12, W - 117, 24, "Lower ADAR2 activity within cells",
    "ADARB1 lower within fibroblasts, endothelial\nand AT1 cells (single-nucleus, 23 patients);\na within-cell-type editing decrease did not\nmeet the pre-specified rule", dashed=True)
arrow((112, 56.5), (98.6, 56.5), dashed=True); ax.text(105.3, 58.2, "?", ha="center", va="bottom", fontsize=7, fontweight="bold", color=C["grey"])
arrow((112, 27), (99.0, 50), dashed=True, rad=-0.12); ax.text(108.6, 40.5, "?", ha="center", va="center", fontsize=7, fontweight="bold", color=C["grey"])
line((112, 21), (98.6, 21), dashed=True)                      # within-cell route would also explain the ADARB1 observation
ax.text(140.5, 41.2, "not separable with these data", ha="center", va="center", fontsize=6, style="italic", color=C["grey"],
        bbox=dict(facecolor="white", edgecolor="none", pad=0.8), zorder=5)

# key
ky = 4.2
ax.add_line(Line2D([6, 14], [ky, ky], lw=0.9, color=C["ink"])); ax.text(15.5, ky, "observed in this study", ha="left", va="center", fontsize=6, color=C["ink"])
ax.add_line(Line2D([52, 60], [ky, ky], lw=0.9, ls=(0, (3.2, 2.2)), color=C["grey"])); ax.text(61.5, ky, "possible route, not tested causally", ha="left", va="center", fontsize=6, color=C["ink"])
ax.text(W - 5, ky, "Mechanism unproven; the routes are not mutually exclusive", ha="right", va="center", fontsize=6, fontweight="bold", color=C["ink"])
fs.save(fig, "D069Fig7_schematic")
