#!/usr/bin/env python3
"""D-061 main figure: replication of the frozen LUAD decrease set in a second independent cohort (GSE140343).
Usage: v02_figure.py [TAG]   (TAG = v01 output folder; default GSE140343. Any other tag writes a *_<TAG> test figure.)
Writes results/validation_gse140343_2026-11-23/figures/V2Fig4_second_cohort[.png/.pdf/.svg] and source data."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as ss
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src/figures"))
import figstyle as fs
from figstyle import C, figure, panel_label, despine
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

TAG = sys.argv[1] if len(sys.argv) > 1 else "GSE140343"
R = ROOT / "results/validation_gse140343_2026-11-23"; X = R / TAG; FIG = R / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
NAME = "V2Fig4_second_cohort" + ("" if TAG == "GSE140343" else f"_{TAG}")
L = json.load(open(R / f"v01_{TAG}_log.json"))
S = pd.read_csv(X / "V1_site_results.tsv.gz", sep="\t", index_col=0)
RB = ROOT / "results/luad_robustness_2026-11-20"; BT87 = pd.read_csv(RB / "q01_R2_bootstrap.tsv.gz", sep="\t")
B140 = pd.read_csv(X / "V2_bootstrap.tsv.gz", sep="\t")
sys.path.insert(0, str(ROOT / "src/luad_robustness_2026-11-20")); import qlib  # noqa: E402
r87 = qlib.rep(qlib.TS["M0"]).reindex(S.index)
dec = (S.candidate == "decrease").to_numpy(); t140 = (S.val_cohorts_testable > 0).to_numpy(); t87 = (r87.val_cohorts_testable > 0).to_numpy()
rep140 = S.replicated.to_numpy(bool); e140 = S.val_LUAD_effect.to_numpy(); e87 = r87.val_LUAD_effect.to_numpy(); ed = S.discovery_effect.to_numpy()
V140 = "#8A63A6"
fig = figure(fs.WIDTH, 128); gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.55)

# A: fraction replicated with patient-bootstrap intervals, both validation cohorts
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "A")
rows = []
for i, (nm, rep_, tst_, bt) in enumerate((("GSE87340\n(27 pairs)", 196, 318, BT87), (f"{TAG.replace('_', ' ')}\n({L['cohort']['pairs']} pairs)", L["V1"]["replicated"], L["V1"]["testable"], B140))):
    f = rep_ / tst_; frac_bt = bt.replicated / bt.testable; lo, hi = np.percentile(frac_bt, [2.5, 97.5])
    ax.bar(i, f, width=0.6, color=V140 if i == 0 else "white", edgecolor=V140, hatch=None if i == 0 else "////", lw=1.0)
    ax.errorbar(i, f, yerr=[[f - lo], [hi - f]], color=C["ink"], capsize=2, lw=0.8)
    ax.text(i, hi + 0.03, f"{rep_}/{tst_}", ha="center", va="bottom", fontsize=6, color=C["ink"])
    rows.append({"cohort": nm.replace("\n", " "), "replicated": rep_, "testable": tst_, "fraction": f, "boot_lo": lo, "boot_hi": hi})
ax.axhline(0.5, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axhline(0.25, color=C["grey"], lw=0.6, ls=(0, (1, 2)))
ax.set_xticks([0, 1]); ax.set_xticklabels([r["cohort"].replace(" (", "\n(") for r in rows], fontsize=6); ax.set_ylim(0, 1); ax.set_xlim(-0.6, 1.6)
ax.set_ylabel("Testable decreases replicated"); ax.set_title("Frozen 591-site decrease set"); despine(ax)
pd.DataFrame(rows).to_csv(SD / f"{NAME}_A.tsv", sep="\t", index=False)

# B: new cohort vs discovery effects
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "B")
for msk, col in ((dec, C["neg"]), (~dec, C["pos"])):
    m = msk & t140
    ax.scatter(ed[m & ~rep140], e140[m & ~rep140], s=5, facecolor="white", edgecolor=col, lw=0.4, alpha=0.7, rasterized=True)
    ax.scatter(ed[m & rep140], e140[m & rep140], s=5, color=col, lw=0, alpha=0.85, rasterized=True)
lim = np.nanmax(np.abs(np.r_[ed[t140], e140[t140]])) * 1.05   # all points inside the balanced axes (no clipping)
ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5); ax.plot([-lim, lim], [-lim, lim], color=C["grey"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel("Discovery effect (Δlogit)"); ax.set_ylabel(f"{TAG.replace('_', ' ')} effect (Δlogit)")
rho = L["V6"]["vs_discovery_all_candidates"]["spearman"]; ax.text(0.97, 0.03, f"ρ = {rho:.2f}\n{int(t140.sum())} sites", transform=ax.transAxes, va="bottom", ha="right", fontsize=6)
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C["neg"], ms=3, label="decrease"), Line2D([], [], marker="o", ls="", color=C["pos"], ms=3, label="increase"),
                   Line2D([], [], marker="o", ls="", mfc="white", mec=C["grey"], ms=3, label="not replicated")],
          loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.1, frameon=False)   # empty corner (x < 0, y > 1.3)
ax.set_title("Against discovery"); despine(ax)
pd.DataFrame({"site_id": S.index, "candidate": S.candidate, "discovery_effect": ed, "effect": e140, "testable": t140, "replicated": rep140})[t140].to_csv(SD / f"{NAME}_B.tsv", sep="\t", index=False)

# C: new cohort vs GSE87340 effects
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "C")
m2 = t140 & t87
for msk, col in ((dec, C["neg"]), (~dec, C["pos"])):
    ax.scatter(e87[m2 & msk], e140[m2 & msk], s=5, color=col, lw=0, alpha=0.75, rasterized=True)
lim = np.nanmax(np.abs(np.r_[e87[m2], e140[m2]])) * 1.05
ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5); ax.plot([-lim, lim], [-lim, lim], color=C["grey"], lw=0.5, ls=(0, (3, 2)))
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel("GSE87340 effect (Δlogit)"); ax.set_ylabel(f"{TAG.replace('_', ' ')} effect (Δlogit)")
rho2 = float(ss.spearmanr(e87[m2], e140[m2])[0]); ax.text(0.03, 0.97, f"ρ = {rho2:.2f}\n{int(m2.sum())} sites", transform=ax.transAxes, va="top", fontsize=6)
ax.set_title("Between validation cohorts"); despine(ax)
pd.DataFrame({"site_id": S.index[m2], "candidate": S.candidate[m2], "effect_GSE87340": e87[m2], "effect_new": e140[m2]}).to_csv(SD / f"{NAME}_C.tsv", sep="\t", index=False)

# D: per-patient breadth
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "D")
pp = pd.read_csv(X / "V4_per_patient.tsv", sep="\t"); y = pp.frac_decreasing.to_numpy()
xj = np.random.default_rng(1).uniform(-0.18, 0.18, len(y))
ax.scatter(xj, y, s=7, color=V140, alpha=0.8, lw=0); ax.hlines(np.nanmedian(y), -0.3, 0.3, color=C["ink"], lw=1.2)
ax.axhline(0.5, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.set_xlim(-0.6, 0.6); ax.set_xticks([0]); ax.set_xticklabels([TAG.replace("_", " ")]); ax.set_ylim(0, 1)
ax.text(0, 0.04, f"{L['V4']['patients_frac_gt_0.5']}/{L['V4']['patients']} > 0.5", ha="center", fontsize=6)
ax.set_ylabel("Fraction of testable decrease\nsites lower in tumour"); ax.set_title("Per patient"); despine(ax)
pp.to_csv(SD / f"{NAME}_D.tsv", sep="\t", index=False)

# E: batch / global-shift check
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "E")
bg = pd.read_csv(X / "T1_background_effects.tsv.gz", sep="\t", index_col=0).effect.to_numpy()
data = [e140[dec & t140], bg, e140[~dec & t140]]; labs = ["Decreases", "Background", "Increases"]; cols = [C["neg"], C["grey"], C["pos"]]
bp = ax.boxplot(data, widths=0.55, showfliers=False, patch_artist=True, medianprops={"color": C["ink"], "lw": 1})
for p_, c_ in zip(bp["boxes"], cols): p_.set_facecolor("white"); p_.set_edgecolor(c_)
for k_ in ("whiskers", "caps"):
    for i_, l_ in enumerate(bp[k_]): l_.set_color(cols[i_ // 2])
ax.axhline(0, color=C["grey"], lw=0.5); ax.set_xticks([1, 2, 3]); ax.set_xticklabels([f"{l}\n({len(d)})" for l, d in zip(labs, data)], fontsize=6, rotation=30, ha="right")
ax.set_ylabel("Tumour − normal (Δlogit)"); ax.set_title("Global-shift check"); despine(ax)
pd.DataFrame({"set": np.repeat(labs, [len(d) for d in data]), "effect": np.concatenate(data)}).to_csv(SD / f"{NAME}_E.tsv", sep="\t", index=False)

# F: adjustment: fraction replicated and median effect retained
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "F")
mods = [("Unadjusted", L["V1"]["replicated"], L["V1"]["testable"], 1.0), ("PR", L["V5"]["M1"]["replicated"], L["V5"]["M1"]["testable"], L["V5"]["M1"]["median_effect_retention_testable_decreases"]),
        ("PD", L["V5"]["PD1"]["replicated"], L["V5"]["PD1"]["testable"], L["V5"]["PD1"]["median_effect_retention_testable_decreases"])]
for m in L["C1"]["adjusted_models"]:
    mods.append(({"(a) dADARB1": "PD ΔADARB1", "(b) dendothelial + dAT1 + dAT2": "PD composition", "(c) composition PC1 + PC2 (uncentred)": "PD comp. PCs", "(e) primary + dADARB1": "PD + ΔADARB1"}[m["model"]], m["replicated_decreases"], m["testable_decreases"], m["median_retention_decreases"]))
xx = np.arange(len(mods))
ax.bar(xx - 0.18, [r / t for _, r, t, _ in mods], width=0.36, color=C["adj"], label="fraction replicated")
ax.bar(xx + 0.18, [ret for *_, ret in mods], width=0.36, facecolor="white", edgecolor=C["adj"], hatch="////", lw=0.8, label="median effect retained")
ax.set_xticks(xx); ax.set_xticklabels([m[0] for m in mods], rotation=40, ha="right", fontsize=6); ax.set_ylim(0, 1.35); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.legend(loc="upper right", fontsize=6, ncol=1); ax.set_title("Adjustment"); despine(ax)
pd.DataFrame(mods, columns=["model", "replicated", "testable", "median_retention"]).to_csv(SD / f"{NAME}_F.tsv", sep="\t", index=False)

fs.save(fig, NAME); print("saved", NAME)
