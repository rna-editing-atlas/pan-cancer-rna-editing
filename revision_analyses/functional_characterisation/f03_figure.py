#!/usr/bin/env python3
"""D-063 supplementary figure D063FigS_functional (values read from results/manuscript_assets/tables/d063_set_tests.tsv and
the f01/f02 logs; source data per panel saved). Set value (dot) vs matched-background 95% interval (grey bar)."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "figures"))
from figstyle import *                                                         # noqa
import figstyle as _fs
import matplotlib.pyplot as plt
_fs.OUT = ROOT / "results/functional_characterisation/figures"; _fs.OUT.mkdir(parents=True, exist_ok=True); (_fs.OUT / "source_data").mkdir(exist_ok=True)
D63 = ROOT / "results/functional_characterisation"
ST = pd.read_csv(ROOT / "results/manuscript_assets/tables/d063_set_tests.tsv", sep="\t")
ST = ST[ST.weighting == "per site"]


def pick(ws, s, t):
    r = ST[(ST.workstream == ws) & (ST.set == s) & (ST.test == t)]
    assert len(r) == 1, (ws, s, t, len(r)); return r.iloc[0]


def rowplot(ax, items, xlabel, title, xlim=None, zero=False):
    rows = []
    for i, (lab, r) in enumerate(items):
        y = len(items) - 1 - i
        ax.plot([r.matched_ci95_low, r.matched_ci95_high], [y, y], color=C["lgrey"], lw=5, solid_capstyle="butt", zorder=1)
        ax.plot([r.matched_mean], [y], marker="|", color=C["grey"], ms=7, zorder=2)
        ax.plot([r.observed], [y], "o", color=C["val"], ms=4, zorder=3)
        rows.append({"label": lab, "observed": r.observed, "matched_mean": r.matched_mean, "ci_low": r.matched_ci95_low, "ci_high": r.matched_ci95_high, "p": r.p_two_sided})
    ax.set_yticks(range(len(items))); ax.set_yticklabels([lab for lab, _ in items][::-1])
    ax.set_xlabel(xlabel); ax.set_title(title)
    if xlim: ax.set_xlim(*xlim)
    if zero: ax.axvline(0, color=C["grey"], lw=0.5, ls=(0, (3, 2)))
    despine(ax); return pd.DataFrame(rows)


fig = figure(WIDTH, 150)
gs = fig.add_gridspec(2, 3, hspace=0.75, wspace=1.25)
src = {}
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.62)
src["A"] = rowplot(ax, [(c, pick("A", "R172", f"rho ({c})")) for c in ("GSE40419", "GSE87340", "GSE140343")],
                   "mean editing–expression ρ", "Host-gene coupling", xlim=(-0.08, 0.12), zero=True)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b", dx=-0.62)
src["B"] = rowplot(ax, [("R172", pick("B", "R172", "any_change")), ("R420", pick("B", "R420", "any_change"))],
                   "fraction with miRNA site change", "MicroRNA target sites", xlim=(0, 0.35))
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c", dx=-0.62)
src["C"] = rowplot(ax, [("P(paired), ±100 nt", pick("C", "R172", "ppaired_ref_100")), ("inverted Alu ≤2 kb", pick("C", "R172", "inverted_alu_2kb")), ("unpaired (plfold)", pick("C", "R172", "plfold_unpaired"))],
                   "value (R172)", "Local RNA structure", xlim=(0, 1))
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d", dx=-0.62)
PR = pd.read_csv(D63 / "d01_per_rbp.tsv", sep="\t"); PR = PR[(PR.set == "R172") & (PR.fdr < 0.05)].sort_values("frac_set")
items = [("any RBP", pick("D", "R172", "any_rbp")), ("any RBP, Alu", pick("D", "R172", "any_rbp_Alu")), ("any RBP, non-Alu", pick("D", "R172", "any_rbp_nonAlu"))]
src["D"] = rowplot(ax, items, "fraction in eCLIP peak", "RBP crosslinking", xlim=(0, 0.6))
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e", dx=-0.62)
y = np.arange(len(PR))
ax.barh(y + 0.18, PR.frac_set, height=0.36, color=C["val"], label="R172")
ax.barh(y - 0.18, PR.frac_matched, height=0.36, color=C["lgrey"], label="matched")
ax.set_yticks(y); ax.set_yticklabels(PR.rbp); ax.set_xlabel("fraction of sites in peak"); ax.set_title("Enriched RBPs (FDR < 0.05)")
ax.legend(loc="lower right", frameon=False); despine(ax)
src["E"] = PR[["rbp", "n_set_overlap", "frac_set", "frac_matched", "p", "fdr", "log2cpm_LUAD_tumour", "log2cpm_LUAD_normal"]]
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f", dx=-0.62)
f1 = json.load(open(D63 / "f01_log.json"))["F_results"]; f2 = json.load(open(D63 / "f02_log.json"))["F2_results"]
cl = [("smoking, GSE40419", f1["GSE40419_smoking"]), ("smoking, GSE140343", f2["smoking_replication"]), ("stage II+, GSE40419", f1["GSE40419_stage"]),
      ("stage II+, GSE140343", f2["exploratory_family"]["score~stage_II_plus"]), ("EGFR, GSE140343", f2["exploratory_family"]["score~EGFR_mut"]),
      ("TP53, GSE140343", f2["exploratory_family"]["score~TP53_mut"])]
rows = []
for i, (lab, r) in enumerate(cl):
    yy = len(cl) - 1 - i
    ax.plot(r["ci95"], [yy, yy], color=C["ink"], lw=0.8); ax.plot([r["beta"]], [yy], "s", color=C["ink"], ms=3.5)
    rows.append({"label": lab, "beta": r["beta"], "ci_low": r["ci95"][0], "ci_high": r["ci95"][1], "p": r["p"], "n": r["n"]})
ax.axvline(0, color=C["grey"], lw=0.5, ls=(0, (3, 2))); ax.set_yticks(range(len(cl))); ax.set_yticklabels([c[0] for c in cl][::-1])
ax.set_xlim(-0.45, 0.45); ax.set_xlabel("β, tumour score (logit)"); ax.set_title("Clinical features"); despine(ax)
src["F"] = pd.DataFrame(rows)
for k, df in src.items(): df.to_csv(_fs.OUT / "source_data" / f"D063FigS_functional_{k}.tsv", sep="\t", index=False)
save(fig, "D063FigS_functional")
