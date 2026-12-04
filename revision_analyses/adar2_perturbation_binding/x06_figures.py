#!/usr/bin/env python3
"""x06: figure package for the external ADAR2 study (deliverable C). Writes only to
results/adar2_perturbation_binding/figures (+ source_data/). Uses the project figstyle with its output redirected.
Usage: x06_figures.py [cohort ...]   (default: a549 pasmc; a cohort without x04 output is skipped)

XFig1  perturbation response of LUAD decrease candidates  (A knockdown; B Δlogit distributions; C set-level forest; D patient vs A549)
XFig2  ADAR2-binding layers                               (A enrichment forest; B binding vs A549 response)
XFigS1 library QC                                         (A editing level per library; B PCA; C testability funnel / classes)
"""
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
from figstyle import C, figure, panel_label, despine
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
sys.path.insert(0, str(Path(__file__).resolve().parent))
from xlib import OUT
fs._KEEP = re.compile(fs._KEEP.pattern[:-1] + r"|si[A-Z]|vs\b)")   # keep siADAR* lower-case (local; figstyle unchanged)

COHORTS = [c for c in (sys.argv[1:] or ["a549", "pasmc"]) if (OUT / f"x04_{c}_set_level.tsv").exists()]
FIG = OUT / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0)
ARMS = ["control", "siADAR1", "siADAR2", "siADAR1_ADAR2"]; ALAB = {"control": "siCtrl", "siADAR1": "siADAR1", "siADAR2": "siADAR2", "siADAR1_ADAR2": "siADAR1+2"}
CLAB = {"A2": "siADAR2 − ctrl", "A1": "siADAR1 − ctrl", "A12": "siADAR1+2 − ctrl", "A2vA1": "siADAR2 − siADAR1"}
CNAME = {"a549": "A549 (LUAD)", "pasmc": "PASMC"}
CANDC, BGC = C["normal"], C["lgrey"]


def informative(st, contrast="A2", minbase=0.05):
    return st[f"{contrast}_testable"].fillna(False).astype(bool) & (st.level_base >= minbase) & ~st.technical_flag.fillna(False).astype(bool)


P = {c: pd.read_csv(OUT / f"x03_{c}_primary_site_stats.tsv.gz", sep="\t", index_col=0).reindex(U.index) for c in COHORTS}
R = {c: pd.read_csv(OUT / f"x04_{c}_set_level.tsv", sep="\t") for c in COHORTS}
Q = {c: pd.read_csv(OUT / f"x01_{c}_library_qc.tsv", sep="\t") for c in COHORTS}

# ---------------- XFig1
fig = figure(fs.WIDTH, 150)
gs = fig.add_gridspec(1, 3, wspace=0.55, left=0.08, right=0.98, top=0.93, bottom=0.6)
gb = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=0.42, left=0.25, right=0.98, top=0.45, bottom=0.08)
# A knockdown (CPM of ADAR / ADARB1 per library, relative to control mean)
ax = fig.add_subplot(gs[0, 0]); src = []
xo = 0; ticks, tl = [], []
for c in COHORTS:
    q = Q[c]
    for g, mk in (("ADAR", "o"), ("ADARB1", "s")):
        ref = q.loc[q.condition == "control", f"cpm_{g}"].mean()
        for k, a in enumerate(ARMS):
            v = q.loc[q.condition == a, f"cpm_{g}"] / ref
            x = xo + k + (-0.17 if g == "ADAR" else 0.17)
            ax.scatter(np.full(len(v), x), v, s=9, marker=mk, facecolor=C["disc"] if g == "ADAR" else C["val"], edgecolor="white", linewidth=0.4, zorder=3)
            ax.plot([x - 0.12, x + 0.12], [v.mean()] * 2, c=C["ink"], lw=0.8)
            src += [{"cohort": c, "gene": g, "arm": a, "library": s, "cpm": q.loc[i, f"cpm_{g}"], "relative_to_control_mean": r}
                    for i, s, r in zip(v.index, q.loc[v.index, "sample"], v)]
    ticks += [xo + k for k in range(4)]; tl += [ALAB[a] for a in ARMS]
    ax.text(xo + 1.5, 1.3, CNAME.get(c, c), ha="center", fontsize=6)
    xo += 4.6
ax.axhline(1, c=C["grey"], lw=0.5, ls=":"); ax.set_xticks(ticks); ax.set_xticklabels(tl, rotation=90, fontsize=6)
ax.set_ylim(0, 1.4); ax.set_ylabel("Expression vs siCtrl mean"); despine(ax); panel_label(ax, "A")
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=C["disc"], mec="white", label="ADAR (ADAR1)"),
                   Line2D([], [], marker="s", ls="", mfc=C["val"], mec="white", label="ADARB1 (ADAR2)")], fontsize=6, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, handletextpad=0.1, columnspacing=0.8)
pd.DataFrame(src).to_csv(SD / "XFig1A_knockdown.tsv", sep="\t", index=False)

# B Δlogit distribution, candidates vs background, per contrast (first cohort = A549)
ax = fig.add_subplot(gs[0, 1:]); src = []
pos = 0; ticks, tl = [], []
for c in COHORTS:
    st = P[c]
    for ctr in ("A2", "A1", "A12"):
        inf = informative(st, ctr)
        for k, (lab, sel, col) in enumerate((("S_dec", U.S_dec & inf, CANDC), ("B1", U.B1 & inf & ~U.S_dec, BGC))):
            y = st.loc[sel, f"{ctr}_dlogit"].dropna().to_numpy()
            if len(y) == 0: continue
            bp = ax.boxplot(y, positions=[pos + k * 0.42], widths=0.34, showfliers=False, patch_artist=True, medianprops=dict(color=C["ink"], lw=0.9),
                            whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6), boxprops=dict(lw=0.6))
            bp["boxes"][0].set_facecolor(col)
            src += [{"cohort": c, "contrast": ctr, "set": lab, "site_id": s, "dlogit": v} for s, v in st.loc[sel, f"{ctr}_dlogit"].dropna().items()]
        ticks.append(pos + 0.21); tl.append({"A2": "siADAR2", "A1": "siADAR1", "A12": "siADAR1+2"}[ctr])
        pos += 1.2
    ax.text(pos - 2.2, -0.13, CNAME.get(c, c), transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
    pos += 0.4
ax.axhline(0, c=C["grey"], lw=0.5, ls=":"); ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=6)
ax.set_ylabel("Δlogit editing (knockdown − control)"); despine(ax); panel_label(ax, "B", dx=-0.08)
ax.set_xlim(-0.4, pos - 0.6)
ax.legend(handles=[Patch(fc=CANDC, label="LUAD decrease candidates (S_dec)"), Patch(fc=BGC, label="background (B1)")], fontsize=6, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
pd.DataFrame(src).to_csv(SD / "XFig1B_dlogit_distributions.tsv", sep="\t", index=False)

# C set-level forest: H1 + secondary + sensitivity, per cohort
ax = fig.add_subplot(gb[0, 0]); src = []
order = ["H1_primary", "D_A1", "D_A12", "D_A2vA1", "D_A2_S_rep", "cand_mean_A2_vs_0", "D_A2_lead_per_gene", "D_A2_bg_B2", "D_A2_unweighted", "D_A2_flagged_included",
         "D_A2_base002", "D_A2_base010", "D_A2_cov20all3", "D_A2_agnostic", "D_A2_quasibinomial", "regression_cov_adjusted", "D_A2_basepair", "D_A2_basecontrol"]
LBL = {"H1_primary": "H1: D, siADAR2 (primary)", "D_A1": "D, siADAR1", "D_A12": "D, siADAR1+2", "D_A2vA1": "D, siADAR2 − siADAR1", "D_A2_S_rep": "D, siADAR2, replicated set",
       "cand_mean_A2_vs_0": "candidate mean, siADAR2 (vs 0)", "D_A2_lead_per_gene": "one site per gene", "D_A2_bg_B2": "background B2", "D_A2_unweighted": "unweighted",
       "D_A2_flagged_included": "flagged sites included", "D_A2_base002": "baseline ≥ 0.02", "D_A2_base010": "baseline ≥ 0.10", "D_A2_cov20all3": "≥ 20 reads, 3/3 libraries",
       "D_A2_agnostic": "strand-agnostic", "D_A2_quasibinomial": "quasi-binomial", "regression_cov_adjusted": "coverage-ratio adjusted (aid)",
       "D_A2_basepair": "post hoc: ctrl+siADAR2 baseline", "D_A2_basecontrol": "post hoc: control baseline"}
LBL["H1_primary"] += " n = " + " / ".join(str(int(R[c].set_index("label").loc["H1_primary", "n_cand"])) for c in COHORTS)
off = {c: (i - (len(COHORTS) - 1) / 2) * 0.28 for i, c in enumerate(COHORTS)}
mk = {"a549": "o", "pasmc": "D"}; colc = {"a549": C["disc"], "pasmc": C["val"]}
for c in COHORTS:
    r = R[c].set_index("label")
    for i, lab in enumerate(order):
        if lab not in r.index: continue
        row = r.loc[lab]; y = i + off[c]
        filled = row.kind == "primary"
        ax.plot([row.D_lo, row.D_hi], [y, y], c=colc.get(c, C["disc"]), lw=0.9)
        ax.scatter(row.D, y, s=16 if filled else 12, marker=mk.get(c, "o"), facecolor=colc.get(c, C["disc"]) if filled or row.kind == "secondary" else "white", edgecolor=colc.get(c, C["disc"]), linewidth=0.8, zorder=3)
        src.append({"cohort": c, "label": lab, "kind": row.kind, "D": row.D, "lo95": row.D_lo, "hi95": row.D_hi, "p": row.p_D,
                    "p_holm_secondary": row.get("p_holm_secondary", np.nan), "n_cand": row.n_cand, "n_bg": row.get("n_bg", np.nan)})
for y in (0.5, 5.5, 15.5): ax.axhline(y, c=C["lgrey"], lw=0.5)
ax.axvline(0, c=C["grey"], lw=0.5, ls=":")
ax.set_yticks(range(len(order))); ax.set_yticklabels([LBL[o] for o in order], fontsize=6); ax.invert_yaxis()
ax.set_xlabel("Difference in mean Δlogit, candidates − matched background (95% CI)"); despine(ax); panel_label(ax, "C", dx=-0.62, dy=1.1)
ax.legend(handles=[Line2D([], [], marker=mk.get(c, "o"), ls="", mfc=colc.get(c, C["disc"]), mec=colc.get(c, C["disc"]), label=CNAME.get(c, c)) for c in COHORTS] +
          [Line2D([], [], marker="o", ls="", mfc="white", mec=C["ink"], label="sensitivity (open)")], fontsize=6, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
pd.DataFrame(src).to_csv(SD / "XFig1C_set_level_forest.tsv", sep="\t", index=False)

# D patient discovery effect vs A549 siADAR2 Δlogit
ax = fig.add_subplot(gb[0, 1]); c0 = COHORTS[0]; st = P[c0]; inf = informative(st) & U.S_dec
d = pd.DataFrame({"patient_disc_dlogit": U.disc_effect[inf], "perturbation_dlogit": st.A2_dlogit[inf], "fdr_cand": st.A2_fdr_cand[inf]}).dropna()
sig = (d.fdr_cand < 0.10) & (d.perturbation_dlogit < 0)
ax.scatter(d.patient_disc_dlogit[~sig], d.perturbation_dlogit[~sig], s=5, c=C["grey"], edgecolor="none", alpha=0.7, label="not responding")
ax.scatter(d.patient_disc_dlogit[sig], d.perturbation_dlogit[sig], s=7, c=CANDC, edgecolor="none", label="responding (FDR < 0.10)")
ax.axhline(0, c=C["grey"], lw=0.5, ls=":"); ax.axvline(0, c=C["grey"], lw=0.5, ls=":")
cc = pd.read_csv(OUT / f"x04_{c0}_patient_concordance.tsv", sep="\t").set_index("patient_effect").loc["disc_effect"]
ax.text(0.03, 0.03, f"Spearman ρ = {cc.spearman:.2f}\n(95% CI {cc.lo:.2f} to {cc.hi:.2f}; n = {int(cc.n)})", transform=ax.transAxes, fontsize=6, va="bottom")
ax.set_xlabel("Patient tumour − normal Δlogit (discovery)"); ax.set_ylabel(f"{CNAME.get(c0, c0).split(' ')[0]} siADAR2 Δlogit"); despine(ax); panel_label(ax, "D", dx=-0.3, dy=1.1)
ax.legend(fontsize=6, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, markerscale=1.5, handletextpad=0.1, columnspacing=0.6)
d.assign(responding=sig).to_csv(SD / "XFig1D_patient_vs_perturbation.tsv", sep="\t")
fs.save(fig, "XFig1_perturbation_response")

# ---------------- XFig2 binding
bf = OUT / "x04_binding_enrichment.tsv"
Bt = pd.read_csv(bf if bf.exists() else OUT / f"x04_{COHORTS[0]}_binding_enrichment.tsv", sep="\t")
fig = figure(fs.WIDTH, 70)
gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=0.75, left=0.26, right=0.98, top=0.9, bottom=0.2)
ax = fig.add_subplot(gs[0, 0])
layers = list(dict.fromkeys(Bt.layer)); LL = {"site_level_overlap_or_proximal": "ADAR2 cluster ≤ 100 nt (HEK293T)", "overlap_only": "ADAR2 cluster overlap (HEK293T)",
                                                 "gene_level_any_cluster": "ADAR2 cluster in gene (HEK293T)", "HeLa_RIP_window": "ADAR2 RIP window (HeLa)",
                                                 "HeLa_RIP_gene": "ADAR2 RIP gene (HeLa)", "A549_ILF3_eCLIP_overlap (ILF3, not ADAR2)": "ILF3 eCLIP (A549; not ADAR2)"}
for i, l in enumerate(layers):
    for cs, dy, col in (("S_dec", -0.15, CANDC), ("S_rep", 0.15, C["val"])):
        r = Bt[(Bt.layer == l) & (Bt.candset == cs)].iloc[0]
        ax.plot([r.diff_lo * 100, r.diff_hi * 100], [i + dy] * 2, c=col, lw=0.9); ax.scatter(r.diff_weighted * 100, i + dy, s=12, c=col, zorder=3)
ax.axvline(0, c=C["grey"], lw=0.5, ls=":"); ax.set_yticks(range(len(layers))); ax.set_yticklabels([LL.get(l, l) for l in layers], fontsize=6); ax.invert_yaxis()
ax.set_xlabel("Candidate − matched background (percentage points)"); despine(ax); panel_label(ax, "A", dx=-0.62)
ax.legend(handles=[Line2D([], [], marker="o", ls="", c=CANDC, label="S_dec (591)"), Line2D([], [], marker="o", ls="", c=C["val"], label="S_rep (196)")], fontsize=6, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
Bt.to_csv(SD / "XFig2A_binding_enrichment.tsv", sep="\t", index=False)
ax = fig.add_subplot(gs[0, 1]); c0 = COHORTS[0]
bvr = json.load(open(OUT / f"x04_{c0}_binding_vs_response.json"))["binding_vs_A2_response_informative_candidates"]
tab = np.array(bvr["table_[[resp&bind,resp&nobind],[nonresp&bind,nonresp&nobind]]"])
fr = tab[:, 0] / np.maximum(tab.sum(1), 1)
ax.bar([0, 1], fr * 100, color=[CANDC, C["grey"]], width=0.6)
for k in (0, 1): ax.text(k, fr[k] * 100, f"{tab[k, 0]}/{tab[k].sum()}", ha="center", va="bottom", fontsize=6)
ax.set_xticks([0, 1]); ax.set_xticklabels(["responding", "not responding"], fontsize=6); ax.set_ylabel("% with ADAR2 cluster ≤ 100 nt")
ax.set_title(f"Informative candidates, {CNAME.get(c0, c0).split(' ')[0]}", fontsize=7); despine(ax); panel_label(ax, "B", dx=-0.45)
ax.text(0.02, 1.0, f"Fisher P = {bvr['fisher_p']:.2g}" if bvr["fisher_p"] is not None else "", transform=ax.transAxes, ha="left", va="top", fontsize=6)
pd.DataFrame(tab, index=["responding", "not_responding"], columns=["site_binding", "no_site_binding"]).to_csv(SD / "XFig2B_binding_vs_response.tsv", sep="\t")
fs.save(fig, "XFig2_binding")

# ---------------- XFigS1 QC
fig = figure(fs.WIDTH, 62 * len(COHORTS))
gs = fig.add_gridspec(len(COHORTS), 3, width_ratios=[0.8, 0.9, 0.6], wspace=1.45, hspace=0.7, left=0.08, right=0.98, top=0.93, bottom=0.12 / len(COHORTS))
src = []
acol = {"control": C["grey"], "siADAR1": C["disc"], "siADAR2": C["normal"], "siADAR1_ADAR2": C["val"]}
for r_, c in enumerate(COHORTS):
    q = Q[c]
    ax = fig.add_subplot(gs[r_, 0])
    for k, a in enumerate(ARMS):
        v = q[q.condition == a].universe_mean_level_allmeasurable
        ax.scatter(np.full(len(v), k), v, s=10, c=acol[a], edgecolor="white", linewidth=0.4)
    ax.set_xticks(range(4)); ax.set_xticklabels([ALAB[a] for a in ARMS], rotation=90, fontsize=6); ax.set_ylabel("Mean editing level"); ax.set_title(CNAME.get(c, c), fontsize=7); despine(ax)
    panel_label(ax, "ABCDEF"[3 * r_])
    ax = fig.add_subplot(gs[r_, 1]); pj = json.load(open(OUT / f"x01_{c}_pca.json"))
    for a in ARMS:
        g = q[q.condition == a]; ax.scatter(g.PC1, g.PC2, s=12, c=acol[a], edgecolor="white", linewidth=0.4, label=ALAB[a])
    ax.set_xlabel(f"PC1 ({pj['pca_var_explained'][0] * 100:.0f}%)"); ax.set_ylabel(f"PC2 ({pj['pca_var_explained'][1] * 100:.0f}%)"); despine(ax); panel_label(ax, "ABCDEF"[3 * r_ + 1])
    if r_ == 0: ax.legend(fontsize=6, frameon=False, loc="best", handletextpad=0.1)
    ax = fig.add_subplot(gs[r_, 2]); cls = P[c].loc[U.S_dec, "evidence_class"].value_counts()
    cls.index = cls.index.str.replace("_", " ").str.replace("siADAR1 ADAR2", "siADAR1+2")
    cls.iloc[::-1].plot.barh(ax=ax, color=C["disc"], width=0.7); ax.set_ylabel(""); ax.set_xlabel("Candidates (of 591)"); ax.tick_params(axis="y", labelsize=6); despine(ax)
    for i, v in enumerate(cls.iloc[::-1]): ax.text(v, i, f" {v}", va="center", fontsize=6)
    panel_label(ax, "ABCDEF"[3 * r_ + 2], dx=-1.1)
    src += [q.assign(cohort=c)]
pd.concat(src).to_csv(SD / "XFigS1_library_qc.tsv", sep="\t", index=False)
pd.DataFrame({c: P[c].loc[U.S_dec, "evidence_class"].value_counts() for c in COHORTS}).to_csv(SD / "XFigS1_evidence_classes.tsv", sep="\t")
fs.save(fig, "XFigS1_library_qc")
