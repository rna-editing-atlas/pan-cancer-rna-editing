#!/usr/bin/env python3
"""Follow-up revision 2026-11-18: figures affected by the corrected analyses. Writes ONLY to
results/replication_audit/figures. Panel code is reused from revision_analyses/reproducible_editing_revision/f01_figures.py (D-050)
with the corrected inputs; the D-050 and frozen figure files are never written.

  FuFig3  reproducible pan-cancer changes   (A-D,F: D-050 Fig. 3 panels with primary-procedure (P) classes; E: cohort dependence, new)
  FuFig5  LUAD decreases                    (A-G: D-050 Fig. 5 panels, corrected counts; H: per-patient fraction, corrected)
  FuFigS_adar_adjustment                    (supplement; A-C: D-050 Fig. 6A,B and replication by validation model;
                                             D-F: D-050 Fig. 6C,D,E; adjustment is an interpretive sensitivity analysis)
  FuFigS_cohort_dependence                  (new)
  FuFigS_luad_checks                        (D-050 Fig. S luad_checks, corrected panel A, uncertainty added, LOO per procedure)
  FuFigS_representative_per_cohort          (new)
Reused as files, unchanged: frozen Fig. 1; D-050 RevFig2, RevFig4, RevFigS_catalogue/_adjustment/_retention; frozen Figs.
"""
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats
from statsmodels.stats.multitest import multipletests
import sys
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
from figstyle import C, CANCER, figure, panel_label, despine, stars
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
R50 = ROOT / "results/reproducible_editing_revision"; OUT = ROOT / "results/replication_audit"; FIG = OUT / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
D = Path("data"); R49 = ROOT / "results/adjustment_reassessment"; TAB = ROOT / "results/tables"
NL = D / "processed/reassessment_2026-11-18"; WIDTH = fs.WIDTH
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
logit = lambda L: np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02))
FLNA, AZIN1 = "chrX:154351582:-:T>C", "chr8:102829408:-:T>C"
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); C1 = T[T.in_C1_unadj_sig].copy()
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
W = pd.read_csv(TAB / "audit/meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
REP_SET = ["strong", "fdr"]
VCOL = {"strong": C["adj"], "fdr": "#7FB5B2", "nominal": C["dependent"], "direction": "#E3C48F", "opposite": C["ink"], "not_testable": C["lgrey"]}
VLAB = {"strong": "replicated, ≥2 cohorts", "fdr": "replicated (pooled FDR)", "nominal": "nominal only", "direction": "direction only", "opposite": "opposite", "not_testable": "not testable"}
covs = {s: pd.read_csv(D / f"processed/{s}/expression/covariates.tsv", sep="\t").set_index("sample") for s in ("discovery", "validation")}
PAIRS = {s: pd.read_csv(R49 / f"r03_pairs_{s}.tsv", sep="\t") for s in ("discovery", "validation")}
LV = {s: pd.read_parquet(NL / f"{s}_level.parquet") for s in ("discovery", "validation")}; CV = {s: pd.read_parquet(NL / f"{s}_cov.parquet") for s in ("discovery", "validation")}
CANC7 = ["BRCA", "HNSC", "KIRC", "LIHC", "LUAD", "STAD", "THCA"]


def paired_panel(ax, s, title, src, sets=("discovery", "validation"), cancers=None):
    x0 = 0; ticks, tl = [], []
    for SET in sets:
        for c, p in PAIRS[SET].groupby("cancer"):
            if cancers and c not in cancers: continue
            lt, ln = LV[SET].loc[s, p.tumour].to_numpy(), LV[SET].loc[s, p.normal].to_numpy()
            ok = (CV[SET].loc[s, p.tumour].to_numpy() >= 20) & (CV[SET].loc[s, p.normal].to_numpy() >= 20)
            if ok.sum() < 10: continue
            col = C["disc"] if SET == "discovery" else C["val"]
            for a_, b_ in zip(ln[ok], lt[ok]): ax.plot([x0, x0 + 0.6], [a_, b_], c=col, lw=0.3, alpha=0.35)
            mt, mn = np.mean(lt[ok]), np.mean(ln[ok])
            ax.plot([x0, x0 + 0.6], [mn, mt], c=C["pos"] if mt > mn else C["neg"], lw=1.6)
            ticks.append(x0 + 0.3); tl.append(f"{c}{'*' if SET == 'validation' else ''} ({ok.sum()})")
            src += [{"site": s, "panel_title": title, "set": SET, "cancer": c, "normal": a_, "tumour": b_} for a_, b_ in zip(ln[ok], lt[ok])]
            x0 += 1
    ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=6, rotation=90); ax.set_ylabel("Editing level"); ax.set_title(title); ax.set_ylim(bottom=0)
    despine(ax)

import json
REP_SET = ["strong", "fdr"]
VLAB["strong"] = "replicated, ≥2 cohorts nominal"
V = pd.read_csv(OUT / "a01_validation_C1_M0_primary.tsv.gz", sep="\t", index_col=0)
C1 = C1.join(V[["val_class", "val_pooled_effect", "replicated", "shortlist_A_primary"]].add_prefix("F_"))
LOCO = pd.read_csv(OUT / "a01_C1_leave_one_cohort_out.tsv", sep="\t").set_index("analysis")
LEV = pd.read_csv(OUT / "a01_C1_cohort_specific.tsv", sep="\t").set_index("cohort")
PP = pd.read_csv(OUT / "a02_luad_per_patient.tsv", sep="\t"); PPm = PP[PP.site_set.str.startswith("all")]
A2 = json.load(open(OUT / "a02_log.json")); O2N = pd.read_csv(OUT / "a01_old_to_new_replication.tsv", sep="\t").set_index("analysis")

# =========================================================== FuFig3 =============================================
fig = figure(WIDTH, 128); gs = fig.add_gridspec(2, 3, wspace=0.85, hspace=0.72, width_ratios=[1, 1, 1.05])
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
d = W[[M0 + "__effect_re", M0 + "__fdr_re"]].dropna().copy(); d.columns = ["e", "q"]; d["y"] = -np.log10(np.clip(d.q, 1e-13, 1))
d["cls"] = V.val_class.reindex(d.index).fillna("ns")
ax.scatter(d.e[d.cls == "ns"], d.y[d.cls == "ns"], s=1.2, color=C["lgrey"], lw=0, rasterized=True)
for k in ["not_testable", "opposite", "direction", "nominal", "fdr", "strong"]:
    s_ = d[d.cls == k]; ax.scatter(s_.e, s_.y, s=2.6, color=VCOL[k], lw=0, rasterized=True)
ax.axhline(-np.log10(0.05), color=C["grey"], lw=0.5, ls=(0, (3, 2))); ax.axvline(0, color=C["grey"], lw=0.5)
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-0.4, 15.5); ax.set_xlabel("Meta effect, tumour – normal (logit)"); ax.set_ylabel("–log$_{10}$ FDR (discovery)")
ax.set_title("Discovery, coloured by validation"); ax.text(0.03, 0.98, f"{int((d.q < 0.05).sum()):,} of {len(d):,} sites,\nFDR < 0.05", transform=ax.transAxes, va="top", fontsize=6)
despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); t = C1[C1.F_val_class != "not_testable"]
for k in ["opposite", "direction", "nominal", "fdr", "strong"]:
    s_ = t[t.F_val_class == k]; ax.scatter(s_.M0_effect, s_.F_val_pooled_effect, s=2.5, c=VCOL[k], lw=0, rasterized=True, label=VLAB[k])
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")
ax.set_xlim(-1.6, 2); ax.set_ylim(-2, 2.5); ax.set_xlabel("Discovery effect (logit)"); ax.set_ylabel("Validation pooled effect (logit)")
ax.set_title(f"Testable sites (n = {len(t):,})"); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
rp = t.F_val_class.isin(REP_SET)
ax.scatter(t.disc_dfrac_pooled[~rp], t.val_dfrac_pooled[~rp], s=2.5, c=C["lgrey"], lw=0, rasterized=True, label="not replicated")
ax.scatter(t.disc_dfrac_pooled[rp], t.val_dfrac_pooled[rp], s=2.5, c=C["adj"], lw=0, rasterized=True, label=f"replicated (n = {int(rp.sum()):,})")
ax.plot([-0.3, 0.4], [-0.3, 0.4], c=C["grey"], lw=0.5, ls="--"); ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5)
ax.axvline(0.05, c=C["ink"], lw=0.5, ls=":"); ax.axvline(-0.05, c=C["ink"], lw=0.5, ls=":")
ax.set_xlim(-0.2, 0.3); ax.set_ylim(-0.25, 0.42); ax.set_xlabel("Discovery Δ editing level"); ax.set_ylabel("Validation Δ editing level")
ax.set_title("Editing-level scale"); ax.legend(loc="upper left", markerscale=3, fontsize=6); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d")
order = ["strong", "fdr", "nominal", "direction", "opposite", "not_testable"]
grp = [("Higher in tumour", C1[C1.M0_effect > 0].F_val_class), ("Lower in tumour", C1[C1.M0_effect < 0].F_val_class)]; dsrc = []
for yi, (lab, cl) in zip([1, 0], grp):
    vc_ = cl.value_counts(); left = 0
    for k in order:
        v = vc_.get(k, 0); ax.barh(yi, v / len(cl), left=left, color=VCOL[k], height=0.6); left += v / len(cl); dsrc.append({"direction": lab, "class": k, "sites": int(v)})
    tt = cl[cl != "not_testable"]; ax.text(0.5, yi + 0.36, f"{tt.isin(REP_SET).sum():,}/{len(tt):,} testable replicated", ha="center", va="bottom", fontsize=6)
ax.set_yticks([1, 0]); ax.set_yticklabels([g[0] + f"\n(n = {len(g[1]):,})" for g in grp], fontsize=6); ax.set_xlim(0, 1); ax.set_xlabel("Fraction of sites")
ax.set_title("Validation class"); ax.set_ylim(-0.5, 1.75); ax.legend(handles=[Patch(color=VCOL[k], label=VLAB[k]) for k in order], fontsize=6, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.38), columnspacing=0.6)
despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e")
rows_e = ["all four cohorts", "without HNSC", "without LUAD", "without LIHC", "without KIRC"]; xl = ["All four", "No HNSC", "No LUAD", "No LIHC", "No KIRC"]
tv = LOCO.loc[rows_e, "testable"].to_numpy(); fv = LOCO.loc[rows_e, "replicated_FE_primary"].to_numpy(); rv = LOCO.loc[rows_e, "replicated_RE_primary"].to_numpy(); sv = LOCO.loc[rows_e, "same_direction"].to_numpy()
ax.bar(np.arange(5), tv, color=C["lgrey"], width=0.62, label="testable"); ax.bar(np.arange(5), sv, color="#B9C0C6", width=0.62, label="same direction")
ax.bar(np.arange(5), fv, color=C["adj"], width=0.62, label="replicated (fixed effect)")
ax.scatter(np.arange(5), rv, marker="_", s=70, color=C["ink"], lw=1.1, zorder=3, label="replicated (random effects)")
for i, (a_, b_) in enumerate(zip(tv, fv)): ax.text(i, a_ + 60, f"{b_:,}/{a_:,}", ha="center", va="bottom", fontsize=6, rotation=90)
ax.set_xticks(range(5)); ax.set_xticklabels(xl, fontsize=6, rotation=35, ha="right"); ax.set_ylabel("Candidate sites")
ax.set_ylim(0, 5200); ax.set_yticks([0, 1000, 2000]); ax.set_title("Validation cohorts used"); ax.legend(fontsize=6, loc="upper right", bbox_to_anchor=(1.1, 1.04), handlelength=1.2, labelspacing=0.2); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
ann = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "region"], low_memory=False)
sets = {"All union sites": ann.region, "Candidates (2,656)": C1.region, f"Replicated ({int(C1.F_replicated.sum()):,})": C1[C1.F_replicated].region,
        f"Shortlist A ({int(C1.F_shortlist_A_primary.sum())})": C1[C1.F_shortlist_A_primary].region}
regions = ["UTR3", "intron", "exon_nc", "CDS", "UTR5", "intergenic"]; dispn = {"UTR3": "3'UTR", "intron": "Intron", "exon_nc": "Non-coding exon", "CDS": "CDS", "UTR5": "5'UTR", "intergenic": "Intergenic"}
cols = ["#1F2933", "#D5DADE", "#8C959D", "#5B6670", "#B9C0C6", "#EEF0F2"]; left = np.zeros(len(sets)); comp = []
for reg, col in zip(regions, cols):
    v = [100 * (s_ == reg).mean() for s_ in sets.values()]; comp.append(pd.Series(v, index=list(sets), name=reg))
    ax.barh(np.arange(len(sets)), v, left=left, height=0.56, color=col, label=dispn[reg])
    for i, (vi, li) in enumerate(zip(v, left)):
        if vi > 8: ax.text(li + vi / 2, i, f"{vi:.0f}", ha="center", va="center", fontsize=6, color="white" if col in ("#1F2933", "#8C959D", "#5B6670") else C["ink"])
    left += np.array(v)
ax.set_yticks(np.arange(len(sets))); ax.set_yticklabels(list(sets), fontsize=6); ax.set_xlim(0, 100); ax.invert_yaxis(); ax.set_xlabel("Sites (%)")
ax.set_title("Genomic context"); ax.legend(fontsize=6, ncol=2, loc="upper center", bbox_to_anchor=(0.4, -0.3), columnspacing=0.6); despine(ax)
fs.save(fig, "FuFig3_reproducible_changes")
d.assign(validation_class=d.cls).drop(columns="cls").to_csv(SD / "FuFig3A_volcano.tsv.gz", sep="\t", compression="gzip")
t[["gene_name", "M0_effect", "F_val_pooled_effect", "F_val_class", "disc_dfrac_pooled", "val_dfrac_pooled"]].to_csv(SD / "FuFig3BC_disc_vs_val.tsv", sep="\t")
pd.DataFrame(dsrc).to_csv(SD / "FuFig3D_classes.tsv", sep="\t", index=False)
LOCO.loc[rows_e, ["cohorts_used", "testable", "untestable", "same_direction", "replicated_FE_primary", "replicated_RE_primary", "replicated_FE_legacy", "replicated_sensF"]].to_csv(SD / "FuFig3E_cohort_dependence.tsv", sep="\t")
pd.concat(comp, axis=1).to_csv(SD / "FuFig3F_region_composition.tsv", sep="\t")
REGFRAC = pd.concat(comp, axis=1)

# =========================================================== FuFig5 =============================================
LU = T2[T2.cancer == "LUAD"].set_index("site_id"); s = LU[LU.val_class.notna() & (LU.val_class != "not_testable")]
fig = figure(WIDTH, 150); gs = fig.add_gridspec(3, 3, hspace=1.0, wspace=0.55)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.3)
for nm, mm, col in (("Higher in tumour", s.disc_effect > 0, C["pos"]), ("Lower in tumour", s.disc_effect < 0, C["neg"])):
    ax.scatter(s.disc_effect[mm], s.val_effect[mm], s=3, c=col, lw=0, alpha=0.6, rasterized=True, label=f"{nm} (n = {int(mm.sum())})")
for g, off in (("COG3", (0.45, -1.35)), ("COPA", (-1.85, -2.05))):
    r = s[(s.gene_name == g) & s.recoding.astype(bool)]
    if len(r): ax.scatter(r.disc_effect, r.val_effect, s=18, facecolor="none", edgecolor=C["ink"], lw=0.8); ax.annotate(g, (r.disc_effect.iloc[0], r.val_effect.iloc[0]), xytext=off, textcoords="data", fontsize=6, ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.5, color=C["ink"]))
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")
ax.set_xlim(-2, 2); ax.set_ylim(-2.6, 2.6); ax.set_xlabel("LUAD discovery effect (logit)"); ax.set_ylabel("LUAD validation\neffect (logit)"); ax.set_title("LUAD cancer-level sites")
ax.legend(loc="upper left", markerscale=2.5, fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
vb = []
for k, lab in (("M0", "Unadjusted"), ("M1", "PR"), ("PD1", "PD")):
    for dname in ("decrease", "increase"):
        r = O2N.loc[f"C2 LUAD {dname}s, {k}"]; vb.append({"model": lab, "direction": dname, "replicated": int(r.primary_replicated), "testable": int(r.primary_testable), "replicated_legacy": int(r.legacy_replicated)})
VB = pd.DataFrame(vb); xx = np.arange(3)
for j, (dname, col) in enumerate((("decrease", C["neg"]), ("increase", C["pos"]))):
    q = VB[VB.direction == dname]; v = q.replicated / q.testable
    ax.bar(xx + (j - 0.5) * 0.36, v, width=0.34, color=col, label=f"{'Lower' if dname == 'decrease' else 'Higher'} in tumour (n = {q.testable.iloc[0]})")
    for xi, vi, r in zip(xx, v, q.replicated): ax.text(xi + (j - 0.5) * 0.36, vi + 0.02, f"{r}", ha="center", fontsize=6)
ax.set_xticks(xx); ax.set_xticklabels(["Unadjusted", "PR", "PD"]); ax.set_ylim(0, 1.05); ax.set_ylabel("Replicated / testable"); ax.set_title("Validation by model (LUAD)")
ax.legend(fontsize=6, loc="upper right", ncol=1); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
PCe = pd.read_csv(TAB / "audit/per_cancer_effects_discovery.tsv.gz", sep="\t", index_col=0)
dn = LU[LU.disc_effect < 0]; box, labs = [], []
for c in ["LUAD", "BRCA", "HNSC", "KIRC", "LIHC", "STAD", "THCA"]:
    e = PCe.reindex(dn.index)[f"{M0}__{c}__effect"]; n_ = PCe.reindex(dn.index)[f"{M0}__{c}__n"]; v = e[(n_ >= 10)].dropna().to_numpy()
    box.append(v); labs.append(f"{c} ({len(v)})")
vv = dn.val_effect.dropna().to_numpy(); box.insert(1, vv); labs.insert(1, f"LUAD* ({len(vv)})")
bp = ax.boxplot(box, patch_artist=True, showfliers=False, widths=0.55, medianprops=dict(color="white", lw=1))
for i, b in enumerate(bp["boxes"]): b.set_facecolor(C["neg"] if i == 0 else (C["val"] if i == 1 else C["lgrey"])); b.set_edgecolor(C["neg"] if i == 0 else (C["val"] if i == 1 else C["grey"]))
ax.axhline(0, c=C["grey"], lw=0.5); ax.set_xticks(range(1, len(labs) + 1)); ax.set_xticklabels(labs, fontsize=6, rotation=90)
ax.set_ylabel("Unadjusted effect (logit)"); ax.set_title("LUAD-decrease candidates by cancer"); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d")
for st, col, mk in (("discovery", C["disc"], "o"), ("validation", C["val"], "D")):
    cs = PPm[PPm.set == st]; r_ = stats.spearmanr(cs.d_ADARB1, cs.mean_dlogit)[0]
    ax.scatter(cs.d_ADARB1, cs.mean_dlogit, s=8, c=col, marker=mk, lw=0, label=f"{st.capitalize()} ({len(cs)}; ρ = {r_:.2f})")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlabel("ΔADARB1 (log$_2$ CPM)"); ax.set_ylabel("Mean Δlogit\n(decrease candidates)")
ax.set_ylim(top=0.75); ax.set_title("Per patient (LUAD)"); ax.legend(fontsize=6, loc="upper left"); despine(ax)
srcs5 = []
slots = [gs[1, 1], gs[1, 2], gs[2, 0:2]]
for i, (sid, lab) in enumerate(((LU[(LU.gene_name == "COG3") & LU.recoding.astype(bool)].index[0], "COG3 I635V"), (LU[(LU.gene_name == "COPA") & LU.recoding.astype(bool)].index[0], "COPA I164V"), (FLNA, "FLNA Q2341R (reference)"))):
    ax = fig.add_subplot(slots[i]); paired_panel(ax, sid, lab, srcs5); panel_label(ax, "efg"[i], dx=-0.2 if i < 2 else -0.09, dy=1.25)
ax = fig.add_subplot(gs[2, 2]); panel_label(ax, "h")
rng = np.random.default_rng(1); lus = A2["LUSC"]["per_patient_frac_decreasing"]; hsrc = []
for i, (lab, vals, col) in enumerate((("LUAD\ndiscovery", PPm[PPm.set == "discovery"].frac_decreasing.to_numpy(), C["disc"]), ("LUAD*\nvalidation", PPm[PPm.set == "validation"].frac_decreasing.to_numpy(), C["val"]), ("LUSC\n(7 pairs)", np.array(lus), C["grey"]))):
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(vals)), vals, s=6, c=col, lw=0, alpha=0.8); ax.plot([i - 0.28, i + 0.28], [np.median(vals)] * 2, c=C["ink"], lw=1.2)
    ax.text(i, 1.0, f"{int((vals > 0.5).sum())}/{len(vals)}", ha="center", fontsize=6); hsrc += [{"group": lab.replace("\n", " "), "frac_decreasing": v} for v in vals]
ax.axhline(0.5, c=C["ink"], lw=0.6, ls=":"); ax.set_xticks(range(3)); ax.set_xticklabels(["LUAD\ndiscovery", "LUAD*\nvalidation", "LUSC\n(7 pairs)"], fontsize=6); ax.set_ylim(0.2, 1.08); ax.set_xlim(-0.5, 2.5)
ax.set_ylabel("Measurable candidates\nlower in tumour (fraction)"); ax.set_title("Per patient"); despine(ax)
fs.save(fig, "FuFig5_luad_decreases")
s[["gene_name", "disc_effect", "val_effect"]].to_csv(SD / "FuFig5A_luad_disc_vs_val.tsv", sep="\t"); VB.to_csv(SD / "FuFig5B_luad_by_model.tsv", sep="\t", index=False)
pd.DataFrame([{"cancer": l.replace("\n", " "), "n": len(b), "median": np.median(b) if len(b) else np.nan, "q1": np.percentile(b, 25) if len(b) else np.nan, "q3": np.percentile(b, 75) if len(b) else np.nan} for l, b in zip(labs, box)]).to_csv(SD / "FuFig5C_cross_cancer.tsv", sep="\t", index=False)
PPm.to_csv(SD / "FuFig5D_per_patient.tsv", sep="\t", index=False); pd.DataFrame(srcs5).to_csv(SD / "FuFig5EG_paired.tsv.gz", sep="\t", index=False, compression="gzip"); pd.DataFrame(hsrc).to_csv(SD / "FuFig5H_per_patient_fraction.tsv", sep="\t", index=False)

# =========================================================== FuFig6 =============================================
up = C1.M0_effect > 0
fig = figure(WIDTH, 128); gs = fig.add_gridspec(2, 3, wspace=0.55, hspace=0.75)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a"); Ld = T2[(T2.cancer == "LUAD") & (T2.disc_effect < 0)]
for nm, s_, col, sz in (("Pan-cancer higher", C1[up], C["pos"], 2), ("LUAD lower", Ld, C["normal"], 3), ("Pan-cancer lower", C1[~up], C["ink"], 6)):
    ax.scatter(s_.assoc_rho_dADAR1, s_.assoc_rho_dADARB1, s=sz, c=col, alpha=0.5 if sz < 5 else 0.9, lw=0, rasterized=True, label=f"{nm} ({len(s_):,})")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlim(-0.8, 0.9); ax.set_ylim(-0.8, 0.9)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("ρ, Δediting vs ΔADARB1"); ax.set_title("Expression associations"); ax.legend(loc="lower left", markerscale=3, fontsize=6, framealpha=0.85); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); ok = C1.PD1_retention.between(-1, 2)
ax.scatter(C1.assoc_rho_dADAR1[ok & up], C1.PD1_retention[ok & up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True)
ax.scatter(C1.assoc_rho_dADAR1[ok & ~up], C1.PD1_retention[ok & ~up], s=5, c=C["neg"], lw=0)
rho_ = stats.spearmanr(C1.assoc_rho_dADAR1[ok], C1.PD1_retention[ok])[0]
ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5); ax.text(0.97, 0.95, f"ρ = {rho_:.2f}", transform=ax.transAxes, ha="right", fontsize=6)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("Effect retained (PD / unadjusted)"); ax.set_title("Retention vs ADAR1 association"); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c"); csrc = []
grpc = [("Pan-cancer\nincreases", "C1 increases, {}", C["pos"]), ("LUAD\nincreases", "C2 LUAD increases, {}", "#D9A3A5"), ("LUAD\ndecreases", "C2 LUAD decreases, {}", C["neg"])]
for gi, (lab, key, col) in enumerate(grpc):
    for mi, (k, hatch) in enumerate((("M0", None), ("M1", "///"), ("PD1", "..."))):
        r = O2N.loc[key.format(k)]; v = r.primary_replicated / r.primary_testable
        ax.bar(gi + (mi - 1) * 0.27, v, width=0.25, color=col, hatch=hatch, edgecolor="white", lw=0.3); ax.text(gi + (mi - 1) * 0.27, v + 0.015, f"{int(r.primary_replicated):,}", ha="center", fontsize=6, rotation=90, va="bottom")
        csrc.append({"group": lab.replace("\n", " "), "validation_model": {"M0": "unadjusted", "M1": "PR", "PD1": "PD"}[k], "replicated": int(r.primary_replicated), "testable": int(r.primary_testable), "replicated_legacy": int(r.legacy_replicated)})
ax.set_xticks(range(3)); ax.set_xticklabels([g[0] for g in grpc], fontsize=6); ax.set_ylim(0, 0.95); ax.set_ylabel("Replicated / testable")
ax.legend(handles=[Patch(facecolor=C["grey"], label="Unadjusted"), Patch(facecolor=C["grey"], hatch="///", edgecolor="white", label="PR"), Patch(facecolor=C["grey"], hatch="...", edgecolor="white", label="PD")], fontsize=6, loc="upper left", ncol=3, columnspacing=0.6, handlelength=1.2)
ax.set_title("Validation model"); despine(ax)
C1[["gene_name", "M0_effect", "PD1_effect", "PD1_retention", "assoc_rho_dADAR1", "assoc_rho_dADARB1"]].to_csv(SD / "FuFigS_adar_adjustment_AB.tsv.gz", sep="\t", compression="gzip")
Ld[["site_id", "gene_name", "assoc_rho_dADAR1", "assoc_rho_dADARB1"]].to_csv(SD / "FuFigS_adar_adjustment_A_luad.tsv", sep="\t", index=False); pd.DataFrame(csrc).to_csv(SD / "FuFigS_adar_adjustment_C.tsv", sep="\t", index=False)

# =========================================================== FuFigS_adjustment_detail (D-050 Fig. 6C-E) =========
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d"); x_ = C1.M0_effect; y_ = C1.PD1_effect
ax.scatter(x_[up], y_[up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True); ax.scatter(x_[~up], y_[~up], s=5, c=C["neg"], lw=0)
ax.plot([-2.2, 2.2], [-2.2, 2.2], c=C["grey"], lw=0.6, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5); ax.axvline(0, c=C["lgrey"], lw=0.5)
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.set_xlabel("Unadjusted effect (logit)"); ax.set_ylabel("PD-adjusted effect (logit)"); ax.set_title("Effects before/after (PD)"); despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e"); dd = C1[["PD1_retention", "PD1_se_ratio", "PD1_fdr_cu"]]; lost = dd.PD1_fdr_cu >= 0.05
ax.scatter(dd.PD1_retention[lost].clip(-1, 2), dd.PD1_se_ratio[lost].clip(0.3, 4), s=2, c=C["lgrey"], lw=0, rasterized=True, label="FDR ≥ 0.05 after PD")
ax.scatter(dd.PD1_retention[~lost].clip(-1, 2), dd.PD1_se_ratio[~lost].clip(0.3, 4), s=6, c=C["adj"], lw=0, label="FDR < 0.05 after PD")
rr_ = np.linspace(0.25, 1, 50); ax.plot(rr_, 1 / rr_, c=C["ink"], lw=0.6, ls=":"); ax.axvline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(1, c=C["grey"], lw=0.5, ls="--")
ax.set_yscale("log"); ax.set_ylim(0.3, 4); ax.set_yticks([0.5, 1, 2, 4]); ax.set_yticklabels(["0.5", "1", "2", "4"]); ax.minorticks_off()
ax.set_xlabel("Effect retention r"); ax.set_ylabel("SE ratio κ"); ax.set_title("Attenuation vs uncertainty (PD)"); ax.legend(loc="upper right", fontsize=6, markerscale=2); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
S6 = pd.read_csv(R49 / "r04_attenuation_vs_uncertainty_summary.tsv", sep="\t").set_index("model").loc[["M1", "PD1", "M5", "PD5", "M3", "M4"]]; xs = np.arange(len(S6))
ax.bar(xs, S6.lost_attenuation_dominant, color=C["dependent"], width=0.7, label="Attenuation-dominant")
ax.bar(xs, S6.lost_uncertainty_dominant, bottom=S6.lost_attenuation_dominant, color=C["val"], width=0.7, label="Uncertainty-dominant")
ax.bar(xs, S6.kept, bottom=S6.lost, color=C["adj"], width=0.7, label="Still FDR < 0.05")
ax.set_xticks(xs); ax.set_xticklabels(["PR", "PD", "PR + ADARB1", "PD + ADARB1", "ADAR1 only", "Depth only"], rotation=45, ha="right")
ax.set_ylabel("Candidate sites (2,656)"); ax.set_title("Change in significance"); ax.legend(loc="lower left", fontsize=6); despine(ax)
fs.save(fig, "FuFigS_adar_adjustment")
C1[["gene_name", "M0_effect", "PD1_effect", "PD1_retention", "PD1_se_ratio", "PD1_fdr_cu"]].to_csv(SD / "FuFigS_adar_adjustment_DE.tsv.gz", sep="\t", compression="gzip"); S6.to_csv(SD / "FuFigS_adar_adjustment_F.tsv", sep="\t")

# =========================================================== FuFigS_cohort_dependence (new) =====================
FR = pd.read_csv(OUT / "a01_C1_fixed_vs_random_by_k.tsv", sep="\t"); SC = pd.read_csv(OUT / "a01_same_cancer_replication.tsv", sep="\t"); LOC = pd.read_csv(OUT / "a01_locus_gene_summary.tsv", sep="\t")
TECH = pd.read_csv(OUT / "a01_technical_exclusion_sensitivity.tsv", sep="\t")
fig = figure(WIDTH, 124); gs = fig.add_gridspec(2, 3, wspace=0.62, hspace=0.85)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a"); coh = ["HNSC", "LUAD", "LIHC", "KIRC"]; xk = np.arange(4)
ax.bar(xk, LEV.loc[coh, "C1_testable"], color=C["lgrey"], width=0.62, label="testable"); ax.bar(xk, LEV.loc[coh, "same_direction"], color="#B9C0C6", width=0.62, label="same direction")
ax.bar(xk, LEV.loc[coh, "nominal_same_direction"], color="#7FB5B2", width=0.62, label="one-sided P < 0.05"); ax.bar(xk, LEV.loc[coh, "cohort_fdr05_same_direction"], color=C["adj"], width=0.62, label="cohort FDR < 0.05")
for i, c in enumerate(coh): ax.text(i, LEV.at[c, "C1_testable"] + 30, f"{int(LEV.at[c, 'cohort_fdr05_same_direction']):,}/\n{int(LEV.at[c, 'C1_testable']):,}", ha="center", fontsize=6, linespacing=0.9)
ax.set_xticks(xk); ax.set_xticklabels([f"{c}*\n{int(LEV.at[c, 'pairs_in_cohort'])} pairs" for c in coh], fontsize=6); ax.set_ylim(0, 3400); ax.set_yticks([0, 500, 1000, 1500, 2000]); ax.set_ylabel("Pan-cancer candidates"); ax.set_title("Per validation cohort")
ax.legend(fontsize=6, loc="upper right", labelspacing=0.25, handlelength=1.2); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); xk = np.arange(len(FR))
ax.bar(xk, FR.sites, color=C["lgrey"], width=0.7, label="testable"); ax.bar(xk - 0.18, FR.FE_primary, color=C["adj"], width=0.34, label="fixed effect"); ax.bar(xk + 0.18, FR.RE_primary, color=C["val"], width=0.34, label="random effects")
for i, r in FR.iterrows(): ax.text(i - 0.02, r.FE_primary + 12, int(r.FE_primary), ha="right", fontsize=6); ax.text(i + 0.04, r.RE_primary + 12, int(r.RE_primary), ha="left", fontsize=6)
ax.set_xticks(xk); ax.set_xticklabels(FR.cohorts_testable); ax.set_xlabel("Validation cohorts testable"); ax.set_ylabel("Pan-cancer candidates"); ax.set_ylim(0, 1000); ax.set_title("Fixed vs random effects"); ax.legend(fontsize=6, loc="upper right", labelspacing=0.25, handlelength=1.2); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
LS = pd.read_csv(OUT / "a01_C1_leave_one_cohort_out_sites.tsv.gz", sep="\t", index_col=0); both = V.val_HNSC_effect.notna() & LS["without HNSC__effect"].notna()
xa = (V.val_HNSC_effect * V.direction)[both]; ya = (LS["without HNSC__effect"] * V.direction)[both]; rpm = V.replicated[both]
ax.scatter(xa[~rpm], ya[~rpm], s=2, c=C["lgrey"], lw=0, rasterized=True, label="not replicated (pooled)"); ax.scatter(xa[rpm], ya[rpm], s=2, c=C["adj"], lw=0, alpha=0.6, rasterized=True, label="replicated (pooled)")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-1, 2], [-1, 2], c=C["grey"], lw=0.5, ls="--"); ax.set_xlim(-1, 2.2); ax.set_ylim(-1.2, 1.6)
ax.set_xlabel("HNSC* effect, discovery direction (logit)"); ax.set_ylabel("Pooled effect without HNSC*\n(discovery direction, logit)"); ax.set_title(f"HNSC vs other cohorts (n = {int(both.sum()):,})"); ax.legend(fontsize=6, loc="upper left", markerscale=3); despine(ax)
pd.DataFrame({"HNSC_effect_dirsigned": xa, "nonHNSC_pooled_effect_dirsigned": ya, "replicated_pooled_all4": rpm}).to_csv(SD / "FuFigS_cohort_dependence_C.tsv.gz", sep="\t", compression="gzip")
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d"); xk = np.arange(4); cc = ["HNSC", "LUAD", "LIHC", "KIRC"]
for j, (sub, col) in enumerate((("increase", C["pos"]), ("decrease", C["neg"]))):
    q = SC[SC.subset == sub].set_index("cancer").loc[cc]; ax.bar(xk + (j - 0.5) * 0.38, q.rate_primary, width=0.36, color=col, label=f"{'Higher' if sub == 'increase' else 'Lower'} in tumour")
    for i, (c, r) in enumerate(q.iterrows()): ax.text(i + (j - 0.5) * 0.38, r.rate_primary + 0.02, f"{int(r.replicated_primary):,}/{int(r.testable):,}", ha="center", fontsize=6, rotation=90, va="bottom")
ax.set_xticks(xk); ax.set_xticklabels([f"{c}\n({int(LEV.at[c, 'pairs_in_cohort'])}*)" for c in cc], fontsize=6); ax.set_ylim(0, 1.45); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_ylabel("Replicated / testable"); ax.set_title("Same-cancer validation")
ax.legend(fontsize=6, loc="upper right", handlelength=1.2); despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e")
sel = [("C1 pan-cancer candidates (pooled validation)", "All four\ncohorts"), ("C1 pan-cancer candidates, validation without HNSC", "Without\nHNSC*"), ("C2 LUAD decreases (same-cancer validation)", "LUAD\ndecreases")]
for gi, (k, lab) in enumerate(sel):
    q = LOC[LOC.set == k].set_index("unit"); vals = [(q.at["locus (1 kb)", "site_level_replicated"] / q.at["locus (1 kb)", "site_level_testable"], f"{q.at['locus (1 kb)', 'site_level_replicated']}/{q.at['locus (1 kb)', 'site_level_testable']}"),
        (q.at["locus (1 kb)", "strict_lead_replicated"] / q.at["locus (1 kb)", "strict_lead_testable"], f"{q.at['locus (1 kb)', 'strict_lead_replicated']}/{q.at['locus (1 kb)', 'strict_lead_testable']}"),
        (q.at["gene", "strict_lead_replicated"] / q.at["gene", "strict_lead_testable"], f"{q.at['gene', 'strict_lead_replicated']}/{q.at['gene', 'strict_lead_testable']}")]
    for mi, ((v, tx), col) in enumerate(zip(vals, [C["adj"], "#7FB5B2", "#B9C0C6"])):
        ax.bar(gi + (mi - 1) * 0.27, v, width=0.25, color=col, label=["Sites", "Loci (lead site)", "Genes (lead site)"][mi] if gi == 0 else None); ax.text(gi + (mi - 1) * 0.27, v + 0.02, tx, ha="center", fontsize=6, rotation=90, va="bottom")
ax.set_xticks(range(3)); ax.set_xticklabels([x[1] for x in sel], fontsize=6); ax.set_xlim(-0.6, 2.6); ax.set_ylim(0, 1.75); ax.set_yticks([0, 0.25, 0.5, 0.75]); ax.set_ylabel("Replicated / testable"); ax.set_title("Sites, loci and genes"); ax.legend(fontsize=6, loc="upper left", ncol=1, handlelength=1, labelspacing=0.2); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
sel = [("C1 pan-cancer candidates", "All four\ncohorts"), ("C1, validation without HNSC", "Without\nHNSC*"), ("LUAD cancer-level decreases", "LUAD\ndecreases")]; exs = TECH.exclusion.unique()
for gi, (k, lab) in enumerate(sel):
    q = TECH[TECH.set == k].set_index("exclusion")
    for mi, (e, col) in enumerate(zip(exs, [C["adj"], C["val"], C["dependent"], C["ink"]])):
        ax.bar(gi + (mi - 1.5) * 0.2, q.at[e, "rate_recomputed"], width=0.19, color=col, label=["None", "Mapping-ambiguous", "Technical concern", "Union"][mi] if gi == 0 else None)
        ax.text(gi + (mi - 1.5) * 0.2, q.at[e, "rate_recomputed"] + 0.02, f"{int(q.at[e, 'replicated_recomputed_fdr'])}/{int(q.at[e, 'testable'])}", ha="center", fontsize=6, rotation=90, va="bottom")
ax.set_xticks(range(3)); ax.set_xticklabels([x[1] for x in sel], fontsize=6); ax.set_xlim(-0.6, 2.6); ax.set_ylim(0, 2.0); ax.set_yticks([0, 0.25, 0.5, 0.75]); ax.set_ylabel("Replicated / testable\n(FDR recomputed)"); ax.set_title("Excluding flagged sites")
ax.legend(fontsize=6, loc="upper left", ncol=2, columnspacing=0.5, handlelength=1, labelspacing=0.2, title="Excluded", title_fontsize=6); despine(ax)
fs.save(fig, "FuFigS_cohort_dependence")
LEV.to_csv(SD / "FuFigS_cohort_dependence_A.tsv", sep="\t"); FR.to_csv(SD / "FuFigS_cohort_dependence_B.tsv", sep="\t", index=False); SC.to_csv(SD / "FuFigS_cohort_dependence_D.tsv", sep="\t", index=False)
LOC.to_csv(SD / "FuFigS_cohort_dependence_E.tsv", sep="\t", index=False); TECH.to_csv(SD / "FuFigS_cohort_dependence_F.tsv", sep="\t", index=False)

# =========================================================== FuFigS_luad_checks (corrected) =====================
COMP = pd.read_csv(OUT / "a02_luad_composition_correlations.tsv", sep="\t"); IT = pd.read_csv(OUT / "a02_lopo_iterations.tsv", sep="\t"); XC = pd.read_csv(OUT / "a02_luad_cross_cancer.tsv", sep="\t"); MODS = pd.read_csv(OUT / "a02_luad_composition_models.tsv", sep="\t")
fig = figure(WIDTH, 124); gs = fig.add_gridspec(2, 3, wspace=0.75, hspace=0.9)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
for st, col in (("discovery", C["disc"]), ("validation", C["val"])):
    cs = PPm[PPm.set == st]; ax.hist(cs.frac_decreasing, bins=np.linspace(0, 1, 21), color=col, alpha=0.6, label=f"{st.capitalize()} ({int((cs.frac_decreasing > 0.5).sum())}/{len(cs)} > 0.5)")
ax.axvline(0.5, c=C["ink"], lw=0.6, ls=":"); ax.set_xlabel("Fraction of measurable decrease\ncandidates lower in tumour"); ax.set_ylabel("Patients"); ax.set_title("Per-patient consistency"); ax.legend(fontsize=6, loc="upper left"); despine(ax)
ax = fig.add_subplot(gs[0, 1:]); panel_label(ax, "b", dx=-0.1)
keys = ["ADARB1", "ADAR1", "AEI", "endothelial", "alveolar", "stromal", "immune"]; xk = np.arange(len(keys) + 2); bsrc = []
for j, (st, col) in enumerate((("discovery", C["disc"]), ("validation", C["val"]))):
    q = COMP[(COMP.set == st) & COMP.outcome.str.startswith("patient mean")].set_index("variable")
    labs_ = [f"Δ{k}" for k in keys] + ["ΔADARB1 | Δendothelial, Δalveolar", "Δendothelial | ΔADARB1"]; v = q.loc[labs_]
    ax.bar(xk + (j - 0.5) * 0.38, v.estimate, width=0.36, color=col, label=st.capitalize()); ax.errorbar(xk + (j - 0.5) * 0.38, v.estimate, yerr=[v.estimate - v.ci95_low, v.ci95_high - v.estimate], fmt="none", ecolor=C["ink"], lw=0.6)
    bsrc.append(v.assign(set=st))
ax.axhline(0, c=C["grey"], lw=0.5); ax.set_xticks(xk); ax.set_xticklabels(["ΔADARB1", "ΔADAR1", "ΔAEI", "Δendothelial", "Δalveolar", "Δstromal", "Δimmune", "ΔADARB1 | endoth., alv.", "Δendoth. | ΔADARB1"], fontsize=6, rotation=30, ha="right")
ax.axvline(6.5, c=C["lgrey"], lw=0.6); ax.text(7.5, 0.97, "partial", ha="center", fontsize=6)
ax.set_ylabel("Spearman ρ with patient mean\nΔlogit (95% bootstrap CI)"); ax.set_ylim(-0.6, 1.05); ax.set_title("Per-patient associations (expression and composition signatures)"); ax.legend(fontsize=6, loc="upper center", ncol=2); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
for st, col, mk in (("discovery", C["disc"], "o"), ("validation", C["val"], "D")):
    cs = PPm[PPm.set == st]; ax.scatter(cs.d_endothelial, cs.d_ADARB1, s=8, c=col, marker=mk, lw=0, label=f"{st.capitalize()} (ρ = {stats.spearmanr(cs.d_endothelial, cs.d_ADARB1)[0]:.2f})")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlabel("Δendothelial signature"); ax.set_ylabel("ΔADARB1 (log$_2$ CPM)"); ax.set_ylim(-3.2, 1.9); ax.set_title("ADARB1 vs endothelial signature"); ax.legend(fontsize=6, loc="upper left"); despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d"); rng = np.random.default_rng(2)
an_ = list(IT.analysis.unique()); pick = an_[:5]; labd = ["Legacy", "Primary", "Decr. family", "PR", "PD"]
for i, a_ in enumerate(pick):
    g = IT[IT.analysis == a_]; b = g.iloc[0].replicated_decreases; l = g.iloc[1:].replicated_decreases
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(l)), l, s=5, c=C["val"], lw=0, alpha=0.8); ax.plot([i - 0.3, i + 0.3], [b, b], c=C["ink"], lw=1.2); labd[i] += f": {int(b)} ({int(l.min())}–{int(l.max())})"
ax.set_xticks(range(5)); ax.set_xticklabels(labd, fontsize=6, rotation=90); ax.set_ylim(130, 210); ax.set_ylabel("Replicated of 318 testable\nLUAD decrease candidates"); ax.set_title("Leave-one-patient-out"); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "e")
xd = XC[XC.data == "discovery"].set_index("comparison_cancer"); xk = np.arange(len(xd))
ax.bar(xk - 0.19, xd.interaction_LUADdisc_more_negative_fdr05 / xd.sites_testable, width=0.36, color=C["neg"], label="LUAD discovery effect\n(selected on)"); ax.bar(xk + 0.19, xd.interaction_LUADval_more_negative_fdr05 / xd.sites_also_testable_in_LUAD_validation, width=0.36, color=C["val"], label="LUAD* validation effect")
ax.set_xticks(xk); ax.set_xticklabels(xd.index, rotation=90, fontsize=6); ax.set_ylim(0, 1.35); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_ylabel("Sites more negative in LUAD\n(difference FDR < 0.05)"); ax.set_title("LUAD vs other cancers"); ax.legend(fontsize=6, loc="upper left", handlelength=1.2); despine(ax)
fs.save(fig, "FuFigS_luad_checks")
PPm.to_csv(SD / "FuFigS_luad_checks_AC.tsv", sep="\t", index=False); pd.concat(bsrc).to_csv(SD / "FuFigS_luad_checks_B.tsv", sep="\t"); IT[IT.analysis.isin(pick)].to_csv(SD / "FuFigS_luad_checks_D.tsv", sep="\t", index=False); XC.to_csv(SD / "FuFigS_luad_checks_E.tsv", sep="\t", index=False)

# =========================================================== FuFigS_representative_per_cohort (new) =============
RPC = pd.read_csv(OUT / "a03_representative_per_cohort.tsv", sep="\t"); REPt = pd.read_csv(OUT / "a03_representative_reliability.tsv", sep="\t", index_col=0)
fig = figure(WIDTH, 120); gs = fig.add_gridspec(2, 4, wspace=1.7, hspace=0.6, left=0.13, right=0.99)
for i, sid in enumerate(REPt.index):
    ax = fig.add_subplot(gs[i // 4, i % 4]); panel_label(ax, "abcdefgh"[i], dx=-0.3, dy=1.1); q = RPC[RPC.site_id == sid].reset_index(drop=True); y = np.arange(len(q))[::-1]
    for st, col in (("discovery", C["disc"]), ("validation", C["val"])):
        m = (q.set == st).to_numpy(); ax.errorbar(q.mean_dfrac[m], y[m], xerr=[q.mean_dfrac[m] - q.ci95_low[m], q.ci95_high[m] - q.mean_dfrac[m]], fmt="o", color=col, ms=2.5, lw=0.8)
    ax.axvline(0, c=C["grey"], lw=0.5); ax.set_yticks(y); ax.set_yticklabels([f"{r.cohort}{'*' if r.set == 'validation' else ''} ({r.pairs}; {r.median_cov:.0f}×)" for r in q.itertuples()], fontsize=6)
    lab = REPt.at[sid, "label"].split(";")[0].replace(" (reference)", ""); aa = str(REPt.at[sid, "aa"])
    if "reference" not in REPt.at[sid, "label"] and aa not in ("-", "nan"): lab += f" {aa[0]}{int(float(REPt.at[sid, 'protein_pos']))}{aa[-1]}"
    ax.set_title(lab, fontsize=7); ax.set_xlabel("Δ editing level (95% CI)", fontsize=6); despine(ax)
fs.save(fig, "FuFigS_representative_per_cohort"); RPC.to_csv(SD / "FuFigS_representative_per_cohort.tsv", sep="\t", index=False)
json.dump({"replicated_region_pct": REGFRAC.round(2).to_dict()}, open(OUT / "f01_log.json", "w"), indent=1)
print("done")
