#!/usr/bin/env python3
"""Revision 2026-11-18 (D-050): reorganised figure set. Writes ONLY to results/reproducible_editing_revision/figures (the project
figstyle is imported with its output directory redirected; results/figures is never written).

Main figures (new files; panels reused from the frozen Figs. 1-7 and the D-049 Figs. R1-R4 where stated):
  RevFig2  global activity and cancer-level site changes  (A,B: code of frozen Fig. 2A,B; C: new; D: extends R3A)
  RevFig3  reproducible pan-cancer increases               (A: frozen Fig. 3A recoloured by replication; B: R2A; C: new;
                                                            D: R2B rows; E: new; F: frozen Fig. 6A with updated sets)
  RevFig4  representative reproducible sites               (A: new forest; B-H: R4-style paired plots)
  RevFig5  LUAD-associated decreases                       (A: R3C; B: new; C: new; D: new; E-G: R4-style)
  RevFig6  ADAR associations and adjustment                (A: R3B; B: R1E; C: R1B; D: R1C; E: R1D; F: R2C)
Supplementary (new files): RevFigS_catalogue (frozen Fig. 2C,D code), RevFigS_adjustment (frozen Fig. 3B-F code),
  RevFigS_retention (R1A, R1F), RevFigS_luad_checks (new). The frozen Fig. 1, Figs. 4-7 and Figs. S1-S8 are reused as
  files, unchanged. Source data for every new panel: figures/source_data/.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats
from statsmodels.stats.multitest import multipletests
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "figures"))
import figstyle as fs
from figstyle import C, CANCER, figure, panel_label, despine, stars
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
OUT = ROOT / "results/reproducible_editing_revision"; FIG = OUT / "figures"; SD = FIG / "source_data"; SD.mkdir(parents=True, exist_ok=True); fs.OUT = FIG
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


# =========================================================== RevFig2 =============================================
cov = covs["discovery"]; excl = set(pd.read_csv(ROOT / "results/qc/discovery/exclusions.tsv", sep="\t")["sample"]); cv0 = cov[~cov.index.isin(excl)]
CANCERS = ["BRCA", "COAD", "HNSC", "KIRC", "LIHC", "LUAD", "LUSC", "PRAD", "STAD", "THCA"]
pairs = {}
for c in CANCERS:
    cv = cv0[cv0.cancer_type == c]; pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
    pairs[c] = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
fig = figure(WIDTH, 118); gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1.0], hspace=0.75, wspace=0.32)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
rows = []
for c in CANCERS:
    pr = pairs[c]; t = cv0.loc[[a for a, b in pr], "AEI_pct"].to_numpy(float); n = cv0.loc[[b for a, b in pr], "AEI_pct"].to_numpy(float); d = t - n
    rows.append((c, len(pr), float(np.median(d)), stats.wilcoxon(d).pvalue if len(pr) >= 3 else np.nan))
A2 = pd.DataFrame(rows, columns=["cancer", "n", "median_d", "p"]); m = A2.p.notna(); A2["fdr"] = np.nan; A2.loc[m, "fdr"] = multipletests(A2.loc[m, "p"], method="fdr_bh")[1]
rng = np.random.default_rng(0)
for i, c in enumerate(CANCERS):
    pr = pairs[c]; d = cv0.loc[[a for a, b in pr], "AEI_pct"].to_numpy(float) - cv0.loc[[b for a, b in pr], "AEI_pct"].to_numpy(float)
    ax.scatter(rng.normal(i, 0.075, len(d)), d, s=3.4, color=CANCER[c], alpha=0.55, linewidth=0, zorder=2)
    ax.plot([i - 0.28, i + 0.28], [np.median(d)] * 2, color="#1b1b1b", lw=1.1, zorder=4)
    r = A2[A2.cancer == c].iloc[0]; ax.text(i, 3.15, stars(r.fdr) if np.isfinite(r.fdr) else "–", ha="center", fontsize=6)
ax.axhline(0, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.set_xticks(range(len(CANCERS)))
ax.set_xticklabels([f"{c}\n({int(A2[A2.cancer == c].n.iloc[0])})" for c in CANCERS], rotation=90)
ax.set_ylabel("$\\Delta$AEI, tumour – normal (%)"); ax.set_ylim(-3.4, 3.4); ax.set_title("Global editing activity, tumour vs matched normal"); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
rr = []
for c in CANCERS:
    pr = pairs[c]
    if len(pr) < 10: continue
    Tn = [a for a, b in pr]; Nn = [b for a, b in pr]; dA = cv0.loc[Tn, "AEI_pct"].to_numpy(float) - cv0.loc[Nn, "AEI_pct"].to_numpy(float)
    d1 = cv0.loc[Tn, "ADAR_log2cpm"].to_numpy(float) - cv0.loc[Nn, "ADAR_log2cpm"].to_numpy(float); d2 = cv0.loc[Tn, "ADARB1_log2cpm"].to_numpy(float) - cv0.loc[Nn, "ADARB1_log2cpm"].to_numpy(float)
    rr.append((c, len(pr), stats.spearmanr(dA, d1)[0], stats.spearmanr(dA, d2)[0]))
B2 = pd.DataFrame(rr, columns=["cancer", "n", "ADAR1", "ADARB1"]); y = np.arange(len(B2))
ax.barh(y + 0.19, B2.ADAR1, height=0.36, color=C["dependent"], label="$\\Delta$ADAR1"); ax.barh(y - 0.19, B2.ADARB1, height=0.36, color=C["independent"], label="$\\Delta$ADARB1")
ax.axvline(0, color="#1b1b1b", lw=0.6); ax.set_yticks(y); ax.set_yticklabels([f"{c} ({n})" for c, n in zip(B2.cancer, B2.n)])
ax.set_xlabel("Spearman $\\rho$ with $\\Delta$AEI"); ax.set_xlim(-0.85, 0.85); ax.set_title("$\\Delta$AEI vs $\\Delta$ADAR expression")
ax.legend(loc="lower left", bbox_to_anchor=(-0.03, 0.08)); ax.invert_yaxis(); despine(ax)
# C: per-cancer site counts (unadjusted per-cancer test, BH within cancer), split pan-cancer (C1) vs cancer-level only (C2)
PCT = pd.read_csv(R49 / "r01_per_cancer_tests.tsv.gz", sep="\t"); C1set = set(C1.index)
sig = PCT[PCT.fdr_within_cancer < 0.05].copy(); sig["c1"] = sig.site_id.isin(C1set); sig["up"] = sig.effect > 0
cnt = sig.groupby(["cancer", "up", "c1"]).size().unstack([1, 2], fill_value=0)
tested = PCT.groupby("cancer").size()
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
x = np.arange(len(CANC7)); wbar = 0.2
cats = [((True, True), C["pos"], None, "Higher, also pan-cancer"), ((True, False), "white", C["pos"], "Higher, cancer-level only"),
        ((False, True), C["neg"], None, "Lower, also pan-cancer"), ((False, False), "white", C["neg"], "Lower, cancer-level only")]
for j, (key, fc, ec, lab) in enumerate(cats):
    v = np.array([cnt.get(key, pd.Series(dtype=int)).get(c, 0) for c in CANC7])
    ax.bar(x + (j - 1.5) * wbar, np.where(v > 0, v, np.nan), width=wbar * 0.95, color=fc, edgecolor=ec if ec else fc, hatch="////" if ec else None, linewidth=0.6, label=lab)
ax.set_yscale("log"); ax.set_ylim(0.8, 20000); ax.set_xticks(x); ax.set_xticklabels([f"{c}\n({tested[c]:,})" for c in CANC7], fontsize=6)
ax.set_ylabel("Sites, per-cancer FDR < 0.05"); ax.set_title("Cancer-level site changes (sites tested in brackets)")
ax.legend(fontsize=6, ncol=2, loc="upper left", bbox_to_anchor=(0, 1.0), columnspacing=0.6); despine(ax)
cnt_out = sig.groupby(["cancer", "up", "c1"]).size().rename("sites").reset_index().merge(tested.rename("tested"), left_on="cancer", right_index=True)
# D: within-patient enzyme change, discovery and validation
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
enz = []
for SET in ("discovery", "validation"):
    for c, p in PAIRS[SET].groupby("cancer"):
        cc = covs[SET]
        for k, col in (("ADAR1", "ADAR_log2cpm"), ("ADARB1", "ADARB1_log2cpm")):
            for v in cc.loc[p.tumour, col].to_numpy() - cc.loc[p.normal, col].to_numpy(): enz.append({"set": SET, "cancer": c, "enzyme": k, "delta": v})
ENZ = pd.DataFrame(enz); pos = 0; ticks, tl = [], []
for c in CANC7:
    for SET in ("discovery", "validation"):
        e = ENZ[(ENZ.cancer == c) & (ENZ.set == SET)]
        if not len(e): continue
        for k, col, dx in (("ADAR1", C["dependent"], -0.18), ("ADARB1", C["independent"], 0.18)):
            v = e[e.enzyme == k].delta.to_numpy()
            bp = ax.boxplot([v], positions=[pos + dx], widths=0.3, patch_artist=True, showfliers=False, medianprops=dict(color="white", lw=1))
            for b in bp["boxes"]: b.set_facecolor(col); b.set_edgecolor(col)
            for w_ in bp["whiskers"] + bp["caps"]: w_.set_color(col)
        ticks.append(pos); tl.append(c + ("*" if SET == "validation" else "")); pos += 1
    pos += 0.4
ax.axhline(0, color=C["grey"], lw=0.5); ax.set_xticks(ticks); ax.set_xticklabels(tl, rotation=90, fontsize=6); ax.set_ylabel("$\\Delta$log$_2$ CPM, tumour – normal")
ax.set_title("ADAR expression change (* validation)"); ax.legend(handles=[Patch(color=C["dependent"], label="ADAR1"), Patch(color=C["independent"], label="ADARB1")], loc="lower left", fontsize=6); despine(ax)
fs.save(fig, "RevFig2_global_and_cancer_level")
A2.to_csv(SD / "RevFig2A_paired_AEI.tsv", sep="\t", index=False); B2.to_csv(SD / "RevFig2B_dAEI_vs_dADAR.tsv", sep="\t", index=False)
cnt_out.to_csv(SD / "RevFig2C_cancer_level_counts.tsv", sep="\t", index=False); ENZ.to_csv(SD / "RevFig2D_enzyme_change_per_patient.tsv", sep="\t", index=False)

# =========================================================== RevFig3 =============================================
V0 = pd.read_csv(R49 / "r04_validation_C1_M0.tsv.gz", sep="\t", index_col=0)
fig = figure(WIDTH, 128); gs = fig.add_gridspec(2, 3, wspace=0.85, hspace=0.72, width_ratios=[1, 1, 1.05])
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
d = W[[M0 + "__effect_re", M0 + "__fdr_re"]].dropna().copy(); d.columns = ["e", "q"]; d["y"] = -np.log10(np.clip(d.q, 1e-13, 1))
d["cls"] = V0.val_class.reindex(d.index).fillna("ns")
ax.scatter(d.e[d.cls == "ns"], d.y[d.cls == "ns"], s=1.2, color=C["lgrey"], lw=0, rasterized=True)
for k in ["not_testable", "opposite", "direction", "nominal", "fdr", "strong"]:
    s_ = d[d.cls == k]; ax.scatter(s_.e, s_.y, s=2.6, color=VCOL[k], lw=0, rasterized=True)
ax.axhline(-np.log10(0.05), color=C["grey"], lw=0.5, ls=(0, (3, 2))); ax.axvline(0, color=C["grey"], lw=0.5)
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-0.4, 13.5); ax.set_xlabel("Meta effect, tumour – normal (logit)"); ax.set_ylabel("–log$_{10}$ FDR (discovery)")
ax.set_title("Discovery, coloured by validation"); ax.text(0.03, 0.97, f"{int((d.q < 0.05).sum()):,} of {len(d):,} sites,\nFDR < 0.05", transform=ax.transAxes, va="top", fontsize=6)
despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); t = C1[C1.M0v_val_class != "not_testable"]
for k in ["opposite", "direction", "nominal", "fdr", "strong"]:
    s_ = t[t.M0v_val_class == k]; ax.scatter(s_.M0_effect, s_.M0v_val_pooled_effect, s=2.5, c=VCOL[k], lw=0, rasterized=True, label=VLAB[k])
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")
ax.set_xlim(-1.6, 2); ax.set_ylim(-2, 2.5); ax.set_xlabel("Discovery effect (logit)"); ax.set_ylabel("Validation pooled effect (logit)")
ax.set_title(f"Testable sites (n = {len(t):,})"); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
rp = t.M0v_val_class.isin(REP_SET)
ax.scatter(t.disc_dfrac_pooled[~rp], t.val_dfrac_pooled[~rp], s=2.5, c=C["lgrey"], lw=0, rasterized=True, label="not replicated")
ax.scatter(t.disc_dfrac_pooled[rp], t.val_dfrac_pooled[rp], s=2.5, c=C["adj"], lw=0, rasterized=True, label=f"replicated (n = {int(rp.sum()):,})")
ax.plot([-0.3, 0.4], [-0.3, 0.4], c=C["grey"], lw=0.5, ls="--"); ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5)
ax.axvline(0.05, c=C["ink"], lw=0.5, ls=":"); ax.axvline(-0.05, c=C["ink"], lw=0.5, ls=":")
ax.set_xlim(-0.2, 0.3); ax.set_ylim(-0.25, 0.35); ax.set_xlabel("Discovery Δ editing level"); ax.set_ylabel("Validation Δ editing level")
ax.set_title("Editing-level scale"); ax.legend(loc="upper left", markerscale=3, fontsize=6); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d")
order = ["strong", "fdr", "nominal", "direction", "opposite", "not_testable"]
grp = [("Higher in tumour", C1[C1.M0_effect > 0].M0v_val_class), ("Lower in tumour", C1[C1.M0_effect < 0].M0v_val_class)]
for yi, (lab, cl) in zip([1, 0], grp):
    vc_ = cl.value_counts(); left = 0
    for k in order:
        v = vc_.get(k, 0); ax.barh(yi, v / len(cl), left=left, color=VCOL[k], height=0.6); left += v / len(cl)
    tt = cl[cl != "not_testable"]; ax.text(0.5, yi + 0.36, f"replicated {tt.isin(REP_SET).sum():,}/{len(tt):,} testable", ha="center", va="bottom", fontsize=6)
ax.set_yticks([1, 0]); ax.set_yticklabels([g[0] + f"\n(n = {len(g[1]):,})" for g in grp], fontsize=6); ax.set_xlim(0, 1); ax.set_xlabel("Fraction of sites")
ax.set_title("Validation class"); ax.set_ylim(-0.5, 1.75); ax.legend(handles=[Patch(color=VCOL[k], label=VLAB[k]) for k in order], fontsize=6, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.38), columnspacing=0.6)
despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e")
import json
VL = json.load(open(OUT / "v01_verification_log.json"))
coh = ["HNSC", "LUAD", "KIRC", "LIHC"]; npairs = {"HNSC": 49, "LUAD": 27, "KIRC": 10, "LIHC": 21}
tv = [VL[f"A.cohort_{c}_testable"] for c in coh]; fv = [VL[f"A.cohort_{c}_fdr05_same_dir"] for c in coh]
ax.bar(np.arange(4), tv, color=C["lgrey"], width=0.6, label="testable"); ax.bar(np.arange(4), fv, color=C["adj"], width=0.6, label="cohort FDR < 0.05, same direction")
for i, (a_, b_) in enumerate(zip(tv, fv)): ax.text(i, a_ + 30, f"{b_:,}", ha="center", fontsize=6)
ax.set_xticks(range(4)); ax.set_xticklabels([f"{c}*\n{npairs[c]}p" for c in coh], fontsize=6); ax.set_ylabel("Candidate sites")
ax.set_ylim(0, 2900); ax.set_title("Per validation cohort"); ax.legend(fontsize=6, loc="upper right", bbox_to_anchor=(1.05, 1.02)); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
ann = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "region"], low_memory=False)
sets = {"All union sites": ann.region, "Candidates (2,656)": C1.region, f"Replicated ({int(C1.M0v_val_class.isin(REP_SET).sum()):,})": C1[C1.M0v_val_class.isin(REP_SET)].region,
        f"Shortlist A ({int((C1.shortlist == 'A').sum())})": C1[C1.shortlist == "A"].region}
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
fs.save(fig, "RevFig3_reproducible_increases")
d.assign(validation_class=d.cls).drop(columns="cls").to_csv(SD / "RevFig3A_volcano.tsv.gz", sep="\t", compression="gzip")
t[["gene_name", "M0_effect", "M0v_val_pooled_effect", "M0v_val_class", "disc_dfrac_pooled", "val_dfrac_pooled"]].to_csv(SD / "RevFig3BC_disc_vs_val.tsv", sep="\t")
pd.DataFrame({"cohort": coh, "testable": tv, "cohort_fdr05_same_direction": fv}).to_csv(SD / "RevFig3E_per_cohort.tsv", sep="\t", index=False)
pd.concat(comp, axis=1).to_csv(SD / "RevFig3F_region_composition.tsv", sep="\t")

# =========================================================== RevFig4 =============================================
REP = pd.read_csv(OUT / "v01_representative_reliability.tsv", sep="\t", index_col=0)
reps = [s for s in REP.index if s not in (AZIN1, FLNA)]
LABEL = {s: f"{T.at[s, 'gene_name'].split(';')[0]} {T.at[s, 'region'].replace('UTR3', '3′UTR').replace('exon_nc', 'nc exon').replace('intron', 'intron')}" for s in reps}
for s in reps:
    if str(T.at[s, "vep_Amino_acids"]) not in ("-", "nan"):
        LABEL[s] = f"{T.at[s, 'gene_name']} {T.at[s, 'vep_Amino_acids'].replace('/', str(int(float(T.at[s, 'vep_Protein_position']))))}"
LABEL[AZIN1] = "AZIN1 S367G (reference)"
fig = figure(WIDTH, 196); gs = fig.add_gridspec(4, 2, hspace=1.15, wspace=0.28)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a", dx=-0.3)
fl = []
order_sites = reps + [AZIN1]
for i, s in enumerate(order_sites[::-1]):
    for SET, col, dy in (("discovery", C["disc"], 0.15), ("validation", C["val"], -0.15)):
        pre = "disc" if SET == "discovery" else "val"; m_ = REP.at[s, f"{pre}_mean_dfrac"]; lo, hi = [float(x) for x in REP.at[s, f"{pre}_dfrac_ci95"].replace(" to ", " ").split()]
        ax.errorbar(m_, i + dy, xerr=[[m_ - lo], [hi - m_]], fmt="o", color=col, ms=3, lw=0.9, capsize=0)
        fl.append({"site": s, "label": LABEL[s], "set": SET, "mean_dfrac": m_, "ci_lo": lo, "ci_hi": hi, "pairs": REP.at[s, f"{pre}_pairs"], "cohorts": REP.at[s, f"{pre}_cohorts"]})
ax.axvline(0, c=C["grey"], lw=0.5); ax.set_yticks(range(len(order_sites))); ax.set_yticklabels([LABEL[s] for s in order_sites[::-1]], fontsize=6)
ax.set_xlabel("Mean Δ editing level, tumour – normal (95% CI)"); ax.set_title("Discovery vs validation")
ax.legend(handles=[Line2D([], [], color=C["disc"], marker="o", ls="", ms=3, label="Discovery"), Line2D([], [], color=C["val"], marker="o", ls="", ms=3, label="Validation")], fontsize=6, loc="lower right")
despine(ax)
src4 = []
for i, s in enumerate(order_sites):
    ax = fig.add_subplot(gs[(i + 1) // 2, (i + 1) % 2]); paired_panel(ax, s, LABEL[s], src4); panel_label(ax, "bcdefgh"[i], dx=-0.12, dy=1.25)
fig.text(0.5, 0.0, "B–H: normal (left) → tumour (right) per patient; thick line, mean (red, higher; blue, lower in tumour); charcoal, discovery; violet with *, validation; pairs in brackets.", ha="center", fontsize=6)
fs.save(fig, "RevFig4_representative_sites")
pd.DataFrame(fl).to_csv(SD / "RevFig4A_forest.tsv", sep="\t", index=False); pd.DataFrame(src4).to_csv(SD / "RevFig4BH_paired.tsv.gz", sep="\t", index=False, compression="gzip")

# =========================================================== RevFig5 =============================================
LU = T2[T2.cancer == "LUAD"].set_index("site_id"); s = LU[LU.val_class.notna() & (LU.val_class != "not_testable")]
CONS = pd.read_csv(OUT / "v01_luad_per_patient.tsv", sep="\t"); XC = pd.read_csv(OUT / "v01_luad_cross_cancer.tsv", sep="\t")
fig = figure(WIDTH, 150); gs = fig.add_gridspec(3, 3, hspace=1.0, wspace=0.55)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
for nm, mm, col in (("Higher in tumour", s.disc_effect > 0, C["pos"]), ("Lower in tumour", s.disc_effect < 0, C["neg"])):
    ax.scatter(s.disc_effect[mm], s.val_effect[mm], s=3, c=col, lw=0, alpha=0.6, rasterized=True, label=f"{nm} (n = {int(mm.sum())})")
for g in ("COG3", "COPA"):
    r = s[s.gene_name == g]
    if len(r): ax.scatter(r.disc_effect, r.val_effect, s=18, facecolor="none", edgecolor=C["ink"], lw=0.8); ax.annotate(g, (r.disc_effect.iloc[0], r.val_effect.iloc[0]), xytext=(18, -16) if g == "COG3" else (-34, -22), textcoords="offset points", fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.5, color=C["ink"]))
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.plot([-2, 2], [-2, 2], c=C["grey"], lw=0.5, ls="--")
ax.set_xlim(-2, 2); ax.set_ylim(-2.2, 2.2); ax.set_xlabel("LUAD discovery effect (logit)"); ax.set_ylabel("LUAD validation effect (logit)"); ax.set_title("LUAD cancer-level sites")
ax.legend(loc="upper left", markerscale=2.5, fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
vb = []
for k, lab in (("M0", "Unadjusted"), ("M1", "PR"), ("PD1", "PD")):
    for dname in ("decrease", "increase"):
        a_, b_ = VL[f"C.LUAD_{dname}_{k}_replicated/testable"].split("/"); vb.append({"model": lab, "direction": dname, "replicated": int(a_), "testable": int(b_)})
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
    box.append(v); labs.append(f"{c}\n({len(v)})")
bp = ax.boxplot(box, patch_artist=True, showfliers=False, widths=0.55, medianprops=dict(color="white", lw=1))
for i, b in enumerate(bp["boxes"]): b.set_facecolor(C["neg"] if i == 0 else C["lgrey"]); b.set_edgecolor(C["neg"] if i == 0 else C["grey"])
ax.axhline(0, c=C["grey"], lw=0.5); ax.set_xticks(range(1, len(labs) + 1)); ax.set_xticklabels(labs, fontsize=6, rotation=90)
ax.set_ylabel("Unadjusted effect (logit)"); ax.set_title(f"LUAD-decrease sites elsewhere"); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d")
for SET, col, mk in (("discovery", C["disc"], "o"), ("validation", C["val"], "D")):
    cs = CONS[CONS.set == SET]; r_ = stats.spearmanr(cs.d_ADARB1, cs.mean_dlogit)[0]
    ax.scatter(cs.d_ADARB1, cs.mean_dlogit, s=8, c=col, marker=mk, lw=0, label=f"{'Discovery' if SET == 'discovery' else 'Validation'} ({len(cs)}; ρ = {r_:.2f})")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlabel("ΔADARB1 (log$_2$ CPM)"); ax.set_ylabel("Mean Δlogit, decrease sites")
ax.set_title("Per patient (LUAD)"); ax.legend(fontsize=6, loc="upper left"); despine(ax)
srcs5 = []
slots = [gs[1, 1], gs[1, 2], gs[2, 0:2]]
for i, (sid, lab) in enumerate(((LU[(LU.gene_name == "COG3")].index[0], "COG3 I635V"), (LU[(LU.gene_name == "COPA")].index[0], "COPA I164V"), (FLNA, "FLNA Q2341R (reference)"))):
    ax = fig.add_subplot(slots[i]); paired_panel(ax, sid, lab, srcs5); panel_label(ax, "efg"[i], dx=-0.2 if i < 2 else -0.09, dy=1.25)
ax = fig.add_subplot(gs[2, 2]); panel_label(ax, "h")
lus_med = VL.get("C.LUSC_median_site_mean_dlogit"); lus_frac = VL.get("C.LUSC_frac_negative_mean_dlogit"); lus_n = VL.get("C.LUSC_LUADdecrease_sites_measurable_ge5pairs")
ax.bar([0, 1], [lus_frac, 1 - lus_frac], color=[C["neg"], C["pos"]], width=0.6)
for i, v in enumerate([lus_frac, 1 - lus_frac]): ax.text(i, v + 0.02, f"{v:.0%}", ha="center", fontsize=6)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Lower", "Higher"]); ax.set_ylim(0, 1.05); ax.set_ylabel("LUAD-decrease sites")
ax.set_title(f"LUSC, 7 pairs (n = {lus_n} sites)"); despine(ax)
fs.save(fig, "RevFig5_luad_decreases")
s[["gene_name", "disc_effect", "val_effect", "val_class"]].to_csv(SD / "RevFig5A_luad_disc_vs_val.tsv", sep="\t"); VB.to_csv(SD / "RevFig5B_luad_by_model.tsv", sep="\t", index=False)
pd.DataFrame([{"cancer": l.split()[0], "n": len(b), "median": np.median(b) if len(b) else np.nan, "q1": np.percentile(b, 25) if len(b) else np.nan, "q3": np.percentile(b, 75) if len(b) else np.nan} for l, b in zip(labs, box)]).to_csv(SD / "RevFig5C_cross_cancer.tsv", sep="\t", index=False)
CONS.to_csv(SD / "RevFig5D_per_patient.tsv", sep="\t", index=False); pd.DataFrame(srcs5).to_csv(SD / "RevFig5EG_paired.tsv.gz", sep="\t", index=False, compression="gzip")

# =========================================================== RevFig6 =============================================
up = C1.M0_effect > 0
fig = figure(WIDTH, 120); gs = fig.add_gridspec(2, 3, wspace=0.5, hspace=0.75)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a"); Ld = T2[(T2.cancer == "LUAD") & (T2.disc_effect < 0)]
for nm, s_, col, sz in (("Pan-cancer higher", C1[up], C["pos"], 2), ("LUAD lower", Ld, C["normal"], 3), ("Pan-cancer lower", C1[~up], C["ink"], 6)):
    ax.scatter(s_.assoc_rho_dADAR1, s_.assoc_rho_dADARB1, s=sz, c=col, alpha=0.5 if sz < 5 else 0.9, lw=0, rasterized=True, label=f"{nm} ({len(s_):,})")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlim(-0.8, 0.9); ax.set_ylim(-0.8, 0.9)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("ρ, Δediting vs ΔADARB1"); ax.set_title("Enzyme associations"); ax.legend(loc="lower left", markerscale=3, fontsize=6, framealpha=0.85); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); ok = C1.PD1_retention.between(-1, 2)
ax.scatter(C1.assoc_rho_dADAR1[ok & up], C1.PD1_retention[ok & up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True)
ax.scatter(C1.assoc_rho_dADAR1[ok & ~up], C1.PD1_retention[ok & ~up], s=5, c=C["neg"], lw=0)
rho_ = stats.spearmanr(C1.assoc_rho_dADAR1[ok], C1.PD1_retention[ok])[0]
ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5); ax.text(0.97, 0.95, f"ρ = {rho_:.2f}", transform=ax.transAxes, ha="right", fontsize=6)
ax.set_xlabel("ρ, Δediting vs ΔADAR1"); ax.set_ylabel("Effect retained (PD / unadjusted)"); ax.set_title("Retention vs ADAR1 tracking"); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c"); x_ = C1.M0_effect; y_ = C1.PD1_effect
ax.scatter(x_[up], y_[up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True); ax.scatter(x_[~up], y_[~up], s=5, c=C["neg"], lw=0)
ax.plot([-2.2, 2.2], [-2.2, 2.2], c=C["grey"], lw=0.6, ls="--"); ax.axhline(0, c=C["lgrey"], lw=0.5); ax.axvline(0, c=C["lgrey"], lw=0.5)
ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.set_xlabel("Unadjusted effect (logit)"); ax.set_ylabel("PD-adjusted effect (logit)"); ax.set_title("Effects before/after (PD)"); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d"); dd = C1[["PD1_retention", "PD1_se_ratio", "PD1_fdr_cu"]]; lost = dd.PD1_fdr_cu >= 0.05
ax.scatter(dd.PD1_retention[lost].clip(-1, 2), dd.PD1_se_ratio[lost].clip(0.3, 4), s=2, c=C["lgrey"], lw=0, rasterized=True, label="FDR ≥ 0.05 after PD")
ax.scatter(dd.PD1_retention[~lost].clip(-1, 2), dd.PD1_se_ratio[~lost].clip(0.3, 4), s=6, c=C["adj"], lw=0, label="FDR < 0.05 after PD")
rr_ = np.linspace(0.25, 1, 50); ax.plot(rr_, 1 / rr_, c=C["ink"], lw=0.6, ls=":"); ax.axvline(1, c=C["grey"], lw=0.5, ls="--"); ax.axhline(1, c=C["grey"], lw=0.5, ls="--")
ax.set_yscale("log"); ax.set_ylim(0.3, 4); ax.set_yticks([0.5, 1, 2, 4]); ax.set_yticklabels(["0.5", "1", "2", "4"]); ax.minorticks_off()
ax.set_xlabel("Effect retention r"); ax.set_ylabel("SE ratio κ"); ax.set_title("Attenuation vs uncertainty (PD)"); ax.legend(loc="upper right", fontsize=6, markerscale=2); despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e")
S6 = pd.read_csv(R49 / "r04_attenuation_vs_uncertainty_summary.tsv", sep="\t").set_index("model").loc[["M1", "PD1", "M5", "PD5", "M3", "M4"]]; xs = np.arange(len(S6))
ax.bar(xs, S6.lost_attenuation_dominant, color=C["dependent"], width=0.7, label="Attenuation-dominant")
ax.bar(xs, S6.lost_uncertainty_dominant, bottom=S6.lost_attenuation_dominant, color=C["val"], width=0.7, label="Uncertainty-dominant")
ax.bar(xs, S6.kept, bottom=S6.lost, color=C["adj"], width=0.7, label="Still FDR < 0.05")
ax.set_xticks(xs); ax.set_xticklabels(["PR", "PD", "PR + ADARB1", "PD + ADARB1", "ADAR1 only", "Depth only"], rotation=45, ha="right")
ax.set_ylabel("Candidate sites (2,656)"); ax.set_title("Change in significance"); ax.legend(loc="lower left", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
VV = {k: pd.read_csv(R49 / f"r04_validation_C1_{k}.tsv.gz", sep="\t", index_col=0) for k in ("M0", "M1", "PD1")}
tt = VV["M0"][VV["M0"].val_class != "not_testable"].index
vals = [VV[k].loc[tt, "val_class"].isin(REP_SET).mean() for k in ("M0", "M1", "PD1")]; cnts = [int(VV[k].loc[tt, "val_class"].isin(REP_SET).sum()) for k in ("M0", "M1", "PD1")]
ax.bar([0, 1, 2], vals, color=[C["unadj"], C["adj"], C["val"]], width=0.6)
for i, (v, n_) in enumerate(zip(vals, cnts)): ax.text(i, v + 0.02, f"{n_:,}", ha="center", fontsize=6)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Unadjusted", "PR", "PD"]); ax.set_ylim(0, 0.75); ax.set_ylabel(f"Replicated / testable ({len(tt):,})")
ax.set_title("Validation model, same sites"); despine(ax)
fs.save(fig, "RevFig6_adar_associations_and_adjustment")
C1[["gene_name", "M0_effect", "PD1_effect", "M1_effect", "PD1_retention", "PD1_se_ratio", "PD1_fdr_cu", "M1_fdr_cu", "assoc_rho_dADAR1", "assoc_rho_dADARB1"]].to_csv(SD / "RevFig6ABCD_sites.tsv.gz", sep="\t", compression="gzip")
Ld[["site_id", "gene_name", "assoc_rho_dADAR1", "assoc_rho_dADARB1"]].to_csv(SD / "RevFig6A_luad_decreases.tsv", sep="\t", index=False)
S6.to_csv(SD / "RevFig6E_significance_change.tsv", sep="\t"); pd.DataFrame({"model": ["M0", "M1", "PD1"], "replicated": cnts, "testable": len(tt)}).to_csv(SD / "RevFig6F_by_model.tsv", sep="\t", index=False)

# =========================================================== RevFigS_catalogue (frozen Fig. 2C,D code) ==========
fig = figure(WIDTH, 60); gs = fig.add_gridspec(1, 2, wspace=0.35)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
sp = pd.read_csv(D / "intermediate/discovery_cohort/candidates/qc_spectrum.tsv", sep="\t")
types = [t_ for t_ in ["n_AG", "n_CT", "n_AC", "n_AT", "n_CA", "n_CG", "n_GC", "n_GT", "n_TA", "n_TG", "n_GA", "n_TC"] if t_ in sp.columns]
tot = sp[types].sum(0); frac = (tot / tot.sum() * 100).sort_values(ascending=False); labels = [f"{t_[2]}>{t_[3]}" for t_ in frac.index]
ax.bar(range(len(frac)), frac.to_numpy(), color=[C["ink"] if l in ("A>G", "T>C") else C["lgrey"] for l in labels], width=0.72)
ax.set_xticks(range(len(frac))); ax.set_xticklabels(labels, rotation=90); ax.set_ylabel("High-confidence sites (%)"); ax.set_title("Mismatch spectrum of high-confidence sites")
ax.text(0.97, 0.92, f"A>G + T>C = {frac[[l in ('A>G', 'T>C') for l in labels]].sum():.1f}%", transform=ax.transAxes, ha="right", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
annr = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "repeat_class"], low_memory=False)
sites = pd.read_csv(D / "intermediate/discovery_cohort/matrix/sites.tsv", sep="\t", usecols=["site_id"])
sub = sites.sample(n=min(120000, len(sites)), random_state=7); idx = pd.Index(sites.site_id).get_indexer(sub.site_id)
smp = cv0.index[cv0.tumor_normal == "tumor"].tolist()[:80]
lev = pq.read_table(D / "intermediate/discovery_cohort/matrix/level_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
er = pq.read_table(D / "intermediate/discovery_cohort/matrix/er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
dlev = sub.assign(mean_level=np.nanmean(np.where(er >= 20, lev, np.nan), 1)).merge(annr, on="site_id").dropna(subset=["mean_level"])
order_r = ["Alu", "repetitive_nonAlu", "nonrepetitive"]; disp = {"Alu": "Alu", "repetitive_nonAlu": "Other repeat", "nonrepetitive": "Non-repetitive"}
parts = [dlev.loc[dlev.repeat_class == k, "mean_level"].to_numpy() for k in order_r]
bp = ax.boxplot(parts, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color=C["ink"], lw=1.2))
for b in bp["boxes"]: b.set_facecolor(C["lgrey"]); b.set_edgecolor(C["ink"]); b.set_linewidth(0.6)
ax.set_xticks([1, 2, 3]); ax.set_xticklabels([f"{disp[k]}\n(n = {len(p):,})" for k, p in zip(order_r, parts)]); ax.set_ylabel("Mean editing level (tumour)"); ax.set_ylim(0, 0.42)
ax.set_title("Editing level by repeat context"); despine(ax)
fs.save(fig, "RevFigS_catalogue")
frac.rename("percent").to_csv(SD / "RevFigS_catalogue_A_spectrum.tsv", sep="\t"); dlev.groupby("repeat_class").mean_level.describe().to_csv(SD / "RevFigS_catalogue_B_repeat.tsv", sep="\t")

# =========================================================== RevFigS_adjustment (frozen Fig. 3B-F code) ==========
P3 = D / "processed/discovery/pancancer"
U = pd.read_csv(P3 / "pancancer_editing_tn_unadjusted.tsv.gz", sep="\t"); Aj = pd.read_csv(P3 / "pancancer_editing_tn_adjusted.tsv.gz", sep="\t")
SENS = pd.read_csv(TAB / "audit/adjustment_sensitivity_discovery.tsv", sep="\t").set_index("model"); RET = pd.read_csv(TAB / "audit/observed_retention_discovery.tsv", sep="\t"); SPK = pd.read_csv(TAB / "audit/spikein_recovery_discovery.tsv", sep="\t")
fig = figure(WIDTH, 124); gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.9], hspace=0.66, wspace=0.72)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
dv = Aj.dropna(subset=["effect_re", "fdr_re"]).copy(); dv["y"] = -np.log10(np.clip(dv.fdr_re, 1e-13, 1)); sg = dv.fdr_re < 0.05
ax.scatter(dv.effect_re[~sg], dv.y[~sg], s=1.2, color=C["lgrey"], lw=0, rasterized=True); ax.scatter(dv.effect_re[sg], dv.y[sg], s=3, color=C["independent"], lw=0)
for sid, lab in ((FLNA, "FLNA"), (AZIN1, "AZIN1")):
    r = dv[dv.site_id == sid]
    if len(r): ax.scatter(r.effect_re, r.y, s=16, facecolor="none", edgecolor=C["ink"], lw=0.8); ax.annotate(lab, (r.effect_re.iloc[0], r.y.iloc[0]), xytext=(7, 2), textcoords="offset points", fontsize=6, fontstyle="italic")
ax.axhline(-np.log10(0.05), color=C["grey"], lw=0.5, ls=(0, (3, 2))); ax.axvline(0, color=C["grey"], lw=0.5); ax.set_xlim(-2.2, 2.2); ax.set_ylim(-0.4, 13.5)
ax.set_xlabel("Meta effect, tumour – normal (logit)"); ax.set_ylabel("–log$_{10}$ FDR"); ax.set_title("Adjusted (PR, pre-specified)")
ax.text(0.03, 0.97, f"{int(sg.sum())} of {len(dv):,}\nsites, FDR < 0.05", transform=ax.transAxes, va="top", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1:]); panel_label(ax, "b", dx=-0.1)
rows3 = [("no adjustment", "M0_unadjusted", None), ("depth", "M4_depth_only", "PD4_ddepth_only"), ("AEI", "M2_AEI_only", "PD2_dAEI_only"), ("ADAR1", "M3_ADAR1_only", "PD3_dADAR1_only"),
         ("AEI + ADAR1 + depth", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"), ("… + ADARB1", "M5_primary+ADARB1", "PD5_dAEI+dADAR1+dADARB1+ddepth")]
yy = np.arange(len(rows3))[::-1]
for y0, (lab, mm, pdm) in zip(yy, rows3):
    if pdm is None:
        ax.barh(y0, SENS.meta_fdr05[mm], height=0.62, color=C["dependent"]); ax.text(SENS.meta_fdr05[mm] * 1.15, y0, f"{int(SENS.meta_fdr05[mm]):,}", va="center", fontsize=6)
    else:
        ax.barh(y0 + 0.17, SENS.meta_fdr05[mm], height=0.32, color=C["independent"]); ax.barh(y0 - 0.17, SENS.meta_fdr05[pdm], height=0.32, color="white", edgecolor=C["independent"], lw=0.8, hatch="////")
        ax.text(SENS.meta_fdr05[mm] * 1.15, y0 + 0.17, f"{int(SENS.meta_fdr05[mm]):,}", va="center", fontsize=6); ax.text(SENS.meta_fdr05[pdm] * 1.15, y0 - 0.17, f"{int(SENS.meta_fdr05[pdm]):,}", va="center", fontsize=6)
ax.set_xscale("log"); ax.set_xlim(5, 6e4); ax.set_yticks(yy); ax.set_yticklabels([r[0] for r in rows3]); ax.set_xlabel("Sites at meta FDR < 0.05 (model-conditional)"); ax.set_title("Model sensitivity")
ax.legend(handles=[Patch(facecolor=C["independent"], label="pooled-residual (PR)"), Patch(facecolor="white", edgecolor=C["independent"], hatch="////", label="paired-difference (PD)")], loc="lower right", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c"); pdm_ = RET[RET.model == PD1].set_index("cancer").reindex(CANC7); pool = RET[RET.model == M1].set_index("cancer").reindex(CANC7)
exp_pool = SPK[(SPK.model.str.startswith("M1")) & (SPK.delta_logit == 0.3)].iloc[0]; x = np.arange(len(CANC7))
ax.axhline(1.0, color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color=C["grey"], lw=0.5)
ax.scatter(x - 0.13, pdm_.retention_slope, s=20, marker="D", facecolor="white", edgecolor=C["independent"], lw=0.9, zorder=4, label="PD")
ax.scatter(x + 0.13, pool.retention_slope, s=20, marker="o", color=C["independent"], lw=0, zorder=4, label="PR")
ax.scatter(x + 0.13, [exp_pool[f"retained_{c}"] for c in CANC7], s=46, marker="_", color=C["ink"], lw=1.1, zorder=3, label="PR, expected if site-specific")
ax.set_xticks(x); ax.set_xticklabels(CANC7, rotation=90); ax.set_ylabel("Fraction of unadjusted\neffect retained"); ax.set_ylim(-0.08, 1.75); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_title("Effect retention"); ax.legend(loc="upper left", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
for mname, ls, mk, lab in (("M1", "-", "o", "PR"), ("PD1", (0, (4, 2)), "D", "PD")):
    q = SPK[SPK.model.str.startswith(mname)]
    ax.plot(q.delta_logit, q.detected_at_study_threshold, color=C["independent"], ls=ls, marker=mk, ms=3.5, mfc=C["independent"] if mname == "M1" else "white", label=f"{lab}, study threshold")
    ax.plot(q.delta_logit, q.detected_nominal_p05, color=C["grey"], ls=ls, marker=mk, ms=3.5, mfc=C["grey"] if mname == "M1" else "white", label=f"{lab}, P < 0.05")
ax.set_xlabel("Spiked site-specific effect $\\delta$ (logit)"); ax.set_ylabel("Detection probability"); ax.set_xticks([0.2, 0.3, 0.5]); ax.set_ylim(0, 1.25); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xlim(0.15, 0.55)
ax.set_title("Power of adjusted tests"); ax.legend(loc="upper left", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "e")
mg = U[["site_id", "effect_re", "fdr_re"]].rename(columns={"effect_re": "e_u", "fdr_re": "f_u"}).merge(Aj[["site_id", "effect_re", "fdr_re"]].rename(columns={"effect_re": "e_a", "fdr_re": "f_a"}), on="site_id")
su = mg[mg.f_u < 0.05]; bo = su[su.f_a < 0.05]
ax.scatter(su.e_u, su.e_a, s=1.8, color=C["dependent"], alpha=0.35, lw=0, rasterized=True, label="unadjusted only"); ax.scatter(bo.e_u, bo.e_a, s=7, color=C["independent"], lw=0, label="also PR")
ax.plot([-1.8, 1.8], [-1.8, 1.8], color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5)
ax.set_xlim(-1.8, 1.8); ax.set_ylim(-1.8, 1.8); ax.set_aspect("equal"); ax.set_xlabel("Unadjusted effect (logit)"); ax.set_ylabel("PR-adjusted effect (logit)"); ax.set_title("Effect attenuation (PR)")
ax.legend(loc="upper left", fontsize=6, markerscale=2, title="FDR < 0.05", title_fontsize=6); despine(ax)
fs.save(fig, "RevFigS_adjustment")
SENS.reset_index()[["model", "sites_tested", "meta_fdr05"]].to_csv(SD / "RevFigS_adjustment_B.tsv", sep="\t", index=False); RET.to_csv(SD / "RevFigS_adjustment_C.tsv", sep="\t", index=False); SPK.to_csv(SD / "RevFigS_adjustment_D.tsv", sep="\t", index=False)
mg.to_csv(SD / "RevFigS_adjustment_E.tsv.gz", sep="\t", index=False, compression="gzip")

# =========================================================== RevFigS_retention (R1A, R1F) ======================
fig = figure(WIDTH, 62); gs = fig.add_gridspec(1, 2, wspace=0.4)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a"); x_ = C1.M0_effect; y_ = C1.M1_effect
ax.scatter(x_[up], y_[up], s=2, c=C["pos"], alpha=0.35, lw=0, rasterized=True, label="Higher in tumour"); ax.scatter(x_[~up], y_[~up], s=5, c=C["neg"], lw=0, label="Lower in tumour")
ax.plot([-2.2, 2.2], [-2.2, 2.2], c=C["grey"], lw=0.6, ls="--"); ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.set_xlabel("Unadjusted effect (logit)"); ax.set_ylabel("PR-adjusted effect (logit)")
ax.set_title("Pooled-residual estimator (2,656 candidates)"); ax.legend(loc="upper left", markerscale=3, fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b"); pc_ = pd.read_csv(R49 / "r04_per_cancer_retention_se.tsv", sep="\t")
for tag, col, mk in (("M1", C["dependent"], "o"), ("PD1", C["val"], "s")):
    p = pc_[pc_.model == tag]; ax.scatter(p.retention_slope, p.median_se_ratio, c=col, marker=mk, s=14, label={"M1": "PR", "PD1": "PD"}[tag], zorder=3)
    if tag == "PD1":
        for r in p.itertuples(): ax.annotate(f"{r.cancer} ({int(r.median_pairs)})", (r.retention_slope, r.median_se_ratio), fontsize=6, xytext=(3, -8) if r.cancer == "LUAD" else (3, 2), textcoords="offset points")
ax.axhline(1, c=C["grey"], lw=0.5, ls="--"); ax.set_xlim(0, 1.05); ax.set_xlabel("Effect retention (slope)"); ax.set_ylabel("Median SE ratio"); ax.set_title("Per cancer (median pairs)"); ax.legend(loc="upper left", fontsize=6); despine(ax)
fs.save(fig, "RevFigS_retention")
pc_.to_csv(SD / "RevFigS_retention_B.tsv", sep="\t", index=False)

# =========================================================== RevFigS_luad_checks (new) ==========================
fig = figure(WIDTH, 112); gs = fig.add_gridspec(2, 3, wspace=0.75, hspace=0.8)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
for SET, col in (("discovery", C["disc"]), ("validation", C["val"])):
    cs = CONS[CONS.set == SET]; ax.hist(cs.frac_sites_decreased, bins=np.linspace(0, 1, 21), color=col, alpha=0.6, label=f"{'Discovery' if SET == 'discovery' else 'Validation'} ({len(cs)})")
ax.axvline(0.5, c=C["ink"], lw=0.6, ls=":"); ax.set_xlabel("Fraction of decrease sites lower in tumour"); ax.set_ylabel("Patients"); ax.set_title("Per-patient consistency"); ax.legend(fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1:]); panel_label(ax, "b", dx=-0.1)
keys = ["ADARB1", "ADAR1", "AEI", "endothelial", "alveolar", "stromal", "immune"]; xk = np.arange(len(keys)); rows_b = []
for j, (SET, col) in enumerate((("discovery", C["disc"]), ("validation", C["val"]))):
    cs = CONS[CONS.set == SET]; v = [stats.spearmanr(cs.mean_dlogit, cs[f"d_{k}"])[0] for k in keys]
    ax.bar(xk + (j - 0.5) * 0.38, v, width=0.36, color=col, label="Discovery" if SET == "discovery" else "Validation"); rows_b += [{"set": SET, "covariate": k, "rho": r} for k, r in zip(keys, v)]
ax.axhline(0, c=C["grey"], lw=0.5); ax.set_xticks(xk); ax.set_xticklabels(["ΔADARB1", "ΔADAR1", "ΔAEI", "Δendothelial", "Δalveolar", "Δstromal", "Δimmune"], fontsize=6)
ax.set_ylabel("Spearman ρ with patient\nmean Δlogit (decrease sites)"); ax.set_ylim(-0.4, 1); ax.set_title("Per-patient associations (composition proxies)"); ax.legend(fontsize=6, loc="upper right"); despine(ax)
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
for SET, col, mk in (("discovery", C["disc"], "o"), ("validation", C["val"], "D")):
    cs = CONS[CONS.set == SET]; ax.scatter(cs.d_endothelial, cs.d_ADARB1, s=8, c=col, marker=mk, lw=0, label=f"{'Discovery' if SET == 'discovery' else 'Validation'} (ρ = {stats.spearmanr(cs.d_endothelial, cs.d_ADARB1)[0]:.2f})")
ax.axhline(0, c=C["grey"], lw=0.5); ax.axvline(0, c=C["grey"], lw=0.5); ax.set_xlabel("Δendothelial signature"); ax.set_ylabel("ΔADARB1 (log$_2$ CPM)"); ax.set_title("ADARB1 vs endothelial content"); ax.legend(fontsize=6, loc="lower right"); despine(ax)
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
lo_ = VL["C.LUAD_val_LOO_patient_replicated_range"]; base = VL["C.LUAD_val_recomputed_decrease_replicated(BH within decreases only)"]
ax.bar([0], [base[0]], color=C["neg"], width=0.5); ax.errorbar([0], [base[0]], yerr=[[base[0] - lo_[0]], [lo_[1] - base[0]]], color=C["ink"], capsize=3, lw=0.8)
lr = VL["C.LUAD_decrease_replicated_loci(lead site)"].split("/"); ax.bar([1], [int(lr[0])], color=C["neg"], width=0.5, alpha=0.6)
ax.text(0, base[0] + 12, f"{base[0]}/{base[1]} sites\n(LOO {lo_[0]}–{lo_[1]})", ha="center", fontsize=6); ax.text(1, int(lr[0]) + 12, f"{lr[0]}/{lr[1]} loci", ha="center", fontsize=6)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Sites", "Loci (1 kb)\nlead site"], fontsize=6); ax.set_ylim(0, 260); ax.set_ylabel("Replicated (LUAD validation)"); ax.set_title("Patient and locus dependence"); despine(ax)
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "e")
xc_ = XC.set_index("cancer"); ax.bar(range(len(xc_)), xc_.interaction_LUAD_more_negative_fdr05 / xc_.tested, color=C["neg"], width=0.6)
for i, (c, r) in enumerate(xc_.iterrows()): ax.text(i, r.interaction_LUAD_more_negative_fdr05 / r.tested + 0.02, f"{int(r.interaction_LUAD_more_negative_fdr05)}/{int(r.tested)}", ha="center", fontsize=6, rotation=90)
ax.set_xticks(range(len(xc_))); ax.set_xticklabels(xc_.index, rotation=90, fontsize=6); ax.set_ylim(0, 1.25); ax.set_ylabel("Sites more negative in LUAD\n(interaction FDR < 0.05)"); ax.set_title("LUAD vs other cancers"); despine(ax)
fs.save(fig, "RevFigS_luad_checks")
pd.DataFrame(rows_b).to_csv(SD / "RevFigS_luad_checks_B.tsv", sep="\t", index=False); XC.to_csv(SD / "RevFigS_luad_checks_E.tsv", sep="\t", index=False)
print("done")
