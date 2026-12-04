#!/usr/bin/env python3
"""D-062 supplementary figure: technical robustness of the GSE140343 replication. Every value is read from n01b / n02 outputs or
the D-061 v01 log; source data per panel in results/novelty_d062_2026-11-26/figures/source_data/.
A  unspliced fragment length, tumour vs own normal, both validation cohorts (the tissue-batch marker)
B  per patient: mean change at testable decreases minus matched background (GSE140343)
C  fraction of testable decreases replicated under each sensitivity analysis (exact 95% CI)
D  fraction replicated when a uniform site-selective shift b (towards zero) is added to every decrease
E  fraction replicated when every decrease is attenuated by a fraction f"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats as ss
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src/figures"))
import figstyle as fs
from figstyle import C, figure, panel_label, despine

R = ROOT / "results/novelty_d062_2026-11-26"; FIG = R / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
NAME = "D062_FigS_technical_robustness"
L2 = json.load(open(R / "n02_log.json"))["results"]; V = json.load(open(ROOT / "results/validation_gse140343_2026-11-23/v01_GSE140343_log.json"))
FL = pd.read_csv(R / "n01b_fragment_length.tsv", sep="\t", index_col=0)
fig = figure(fs.WIDTH, 120)
gs = fig.add_gridspec(2, 6, hspace=0.75, wspace=1.9)

# A ---------------------------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 0:3]); panel_label(ax, "A", dx=-0.2)
rowsA = []
for k, coh in enumerate(("GSE87340", "GSE140343")):
    sub = FL[FL.cohort == coh].copy(); sub["pid"] = sub.index.str[:-1]; sub["tn"] = sub.index.str[-1]
    W = sub.pivot(index="pid", columns="tn", values="frag_unspliced_median").dropna()
    x0, x1 = 2 * k, 2 * k + 1
    for _, r in W.iterrows():
        ax.plot([x0, x1], [r["N"], r["T"]], color=C["lgrey"], lw=0.5, zorder=1)
    ax.scatter(np.full(len(W), x0), W["N"], s=8, color=C["normal"], zorder=2, lw=0)
    ax.scatter(np.full(len(W), x1), W["T"], s=8, color=C["tumor"], zorder=2, lw=0)
    gt = int((W["T"] > W["N"]).sum())
    ax.text((x0 + x1) / 2, 405, f"T > N: {gt}/{len(W)}", ha="center", va="bottom", fontsize=6, color=C["ink"])
    rowsA += [{"cohort": coh, "patient": p, "normal": r["N"], "tumour": r["T"]} for p, r in W.iterrows()]
ax.set_xticks([0, 1, 2, 3]); ax.set_xticklabels(["Normal", "Tumour", "Normal", "Tumour"], fontsize=6)
ax.set_xlim(-0.5, 3.5); ax.set_ylim(100, 440); ax.set_ylabel("Fragment length (nt)")
ax.text(0.5, 112, "GSE87340", ha="center", fontsize=6.5, color=C["ink"]); ax.text(2.5, 112, "GSE140343", ha="center", fontsize=6.5, color=C["ink"])
ax.set_title("Unspliced fragment length"); despine(ax)
pd.DataFrame(rowsA).to_csv(SD / f"{NAME}_A.tsv", sep="\t", index=False)

# B ---------------------------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 3:6]); panel_label(ax, "B", dx=-0.26)
PB = pd.read_csv(R / "n02_B3f_per_patient_testable_decreases.tsv", sep="\t").sort_values("difference")
ax.axhline(0, color=C["grey"], lw=0.6)
ax.scatter(np.arange(len(PB)), PB.difference, s=8, color=C["normal"], lw=0)
ax.set_xlim(-1.5, len(PB) + 0.5); ax.set_xticks([]); ax.set_xlabel(f"Patients (n = {len(PB)}), ordered")
ax.set_ylabel("Δlogit vs matched background"); fs.symmetric(ax, y=True, pad=1.1)
b = L2["B3f_matched_background"][0]
ax.text(0.98, 0.95, f"{b['patients_decrease_below_background']}/{b['patients']} patients below zero", transform=ax.transAxes, ha="right", va="top", fontsize=6, color=C["ink"])
ax.set_title("Matched background"); despine(ax)
PB.to_csv(SD / f"{NAME}_B.tsv", sep="\t", index=False)

# C ---------------------------------------------------------------------------------------------
ax = fig.add_subplot(gs[1, 0:2]); panel_label(ax, "C", dx=-0.3)
th = L2["B3a_coverage_matched"]
rowsC = [("Primary", 395, 481), ("Coverage-matched", int(round(th["replicated"][0])), int(th["testable"][0])),
         ("≥80% pairs measurable", L2["B3b_measurable_80pct"]["replicated"], L2["B3b_measurable_80pct"]["testable"]),
         ("≥30 reads", V["T3_min_reads_30"]["replicated"], V["T3_min_reads_30"]["testable"]),
         ("≥50 reads", L2["B3c_min_reads_50"]["replicated"], L2["B3c_min_reads_50"]["testable"]),
         ("Unflagged sites", V["T4"]["replicated_unflagged_family_restricted"]["replicated"], V["T4"]["replicated_unflagged_family_restricted"]["testable"]),
         ("Smallest Δduplicate (25 pairs)", L2["B3e_ii_smallest_ddup_25"]["replicated"], L2["B3e_ii_smallest_ddup_25"]["testable"]),
         ("Without Q03-fail normals", L2["B3e_iii_without_Q03_fail"]["replicated"], L2["B3e_iii_without_Q03_fail"]["testable"])]
yy = np.arange(len(rowsC))[::-1]; outC = []
for y, (nm, k, n_) in zip(yy, rowsC):
    ci = ss.binomtest(k, n_).proportion_ci(method="exact"); f = k / n_
    ax.plot([ci.low, ci.high], [y, y], color=C["val"], lw=1.0); ax.scatter([f], [y], s=12, color=C["val"], zorder=3, lw=0)
    if nm == "Coverage-matched":
        ax.plot([th["fraction"][1], th["fraction"][2]], [y, y], color=C["ink"], lw=2.2, alpha=0.35, solid_capstyle="butt")
    outC.append({"analysis": nm, "replicated": k, "testable": n_, "fraction": f, "ci_low": ci.low, "ci_high": ci.high})
ax.axvline(0.5, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axvline(0.25, color=C["grey"], lw=0.6, ls=(0, (1, 2)))
ax.set_yticks(yy); ax.set_yticklabels([r[0] for r in rowsC], fontsize=6); ax.set_xlim(0, 1); ax.set_xlabel("Fraction replicated")
ax.set_title("Sensitivity analyses"); despine(ax)
pd.DataFrame(outC).to_csv(SD / f"{NAME}_C.tsv", sep="\t", index=False)

# D, E ------------------------------------------------------------------------------------------
for j, (fn, col, lab, key, refs) in enumerate((("n02_B3i_uniform_shift.tsv", "b", "Uniform shift b (Δlogit)", "b50",
                                                 [(0.064, "background shift")]),
                                                ("n02_B3i_attenuation.tsv", "f", "Attenuation f (fraction of each effect)", "f50", []))):
    ax = fig.add_subplot(gs[1, 2 + 2 * j: 4 + 2 * j]); panel_label(ax, "DE"[j], dx=-0.25)
    Tb = pd.read_csv(R / fn, sep="\t")
    ax.plot(Tb[col], Tb.fraction, color=C["val"], lw=1.0)
    ax.axhline(0.5, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axhline(0.25, color=C["grey"], lw=0.6, ls=(0, (1, 2)))
    x50 = L2["B3i_bias_strength"][key]; ax.axvline(x50, color=C["ink"], lw=0.6)
    ax.text(x50 + 0.02 * Tb[col].max(), 0.9, f"{key} = {x50:.2f}", fontsize=6, color=C["ink"], va="top")
    for xr, lr in refs:
        ax.axvline(xr, color=C["dependent"], lw=0.8); ax.text(xr + 0.02 * Tb[col].max(), 0.08, lr, fontsize=6, color=C["dependent"], va="bottom")
    ax.set_xlim(0, Tb[col].max() if col == "f" else 1.0); ax.set_ylim(0, 1); ax.set_xlabel(lab); ax.set_ylabel("Fraction replicated")
    ax.set_title("Hypothetical site-selective bias" if j == 0 else "Hypothetical proportional bias"); despine(ax)
    Tb.to_csv(SD / f"{NAME}_{'DE'[j]}.tsv", sep="\t", index=False)

fs.save(fig, NAME); print("saved", NAME)
