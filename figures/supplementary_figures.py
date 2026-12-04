#!/usr/bin/env python3
"""Supplementary figures S1-S6, all from committed project tables.
S1 library and QC metric distributions (discovery vs validation)
S2 quantifier agreement in detail (|delta| by coverage stratum, measurability)
S3 heterogeneity and leave-one-cancer-out behaviour of the activity-independent set
S4 editing-hub audit: classification, technical flags, threshold sensitivity
S5 validation power and testability (minimum detectable effects, candidate testability per set)
S6 exploratory expression-signature associations (ISG/ADAR axis)
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

m3 = pd.read_csv(QC / "discovery/sample_metrics.tsv", sep="\t")
m3b = pd.read_csv(QC / "validation/sample_metrics.tsv", sep="\t")
qv = pd.read_csv(QC / "quantifier_benchmark/summary.tsv", sep="\t")
A = pd.read_csv(TAB / "discovery/pancancer_editing_tn_adjusted_shared.tsv", sep="\t")
HA = pd.read_csv(TAB / "discovery/hub_audit.tsv", sep="\t")
HE = pd.read_csv(TAB / "validation/hub_evidence_updated.tsv", sep="\t")
SV = pd.read_csv(TAB / "validation/set_verdicts.tsv", sep="\t")
S4a = pd.read_csv(TAB / "signatures/sa4_signature_vs_activity.tsv", sep="\t")
S4b = pd.read_csv(TAB / "signatures/sa4_paired_delta_signature_vs_delta_activity.tsv", sep="\t")

# ---------------- S1 ----------------
fig = figure(WIDTH, 62); gs = fig.add_gridspec(1, 4, wspace=0.45)
metrics = [("usable_read_pairs_after_filters", "usable read pairs (M)", 1e-6),
           ("star_unique_mapped_pct", "uniquely mapped (%)", 1),
           ("duplicate_fraction", "duplicate fraction", 1),
           ("AG_fraction_all_hc_sites", "A>G fraction of HC sites", 1)]
for i, (col, lab, sc) in enumerate(metrics):
    ax = fig.add_subplot(gs[0, i]); panel_label(ax, "abcd"[i])
    parts = [m3[col].dropna() * sc, m3b[col].dropna() * sc]
    bp = ax.boxplot(parts, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color="white", lw=1.0))
    for b, c in zip(bp["boxes"], [C["disc"], C["val"]]):
        b.set_facecolor(c); b.set_edgecolor("none")
    rng = np.random.default_rng(3)
    for j, p in enumerate(parts):
        ax.scatter(rng.normal(j + 1, 0.06, len(p)), p, s=1.5, color="#2b2b2b", alpha=0.3, linewidth=0, zorder=3)
    ax.set_xticks([1, 2]); ax.set_xticklabels([f"discovery\n(n = {len(parts[0])})", f"validation\n(n = {len(parts[1])})"])
    ax.set_ylabel(lab); despine(ax)
save(fig, "FigureS1_library_metrics")

# ---------------- S2 ----------------
fig = figure(WIDTH, 62); gs = fig.add_gridspec(1, 3, wspace=0.42)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
ax.bar(np.arange(len(qv)), qv.median_abs_delta, color=C["lgrey"], width=0.6, label="median |$\\Delta$|")
ax.bar(np.arange(len(qv)), qv.p99_abs_delta, color="none", edgecolor=C["ink"], width=0.6, lw=0.8, label="p99 |$\\Delta$|")
ax.set_xticks(np.arange(len(qv))); ax.set_xticklabels(qv["sample"], rotation=90, fontsize=6)
ax.set_ylabel("|editing level difference|\nmpileup vs REDItools3"); ax.set_ylim(0, 0.14); ax.legend(loc="upper left", ncol=2); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
ax.bar(np.arange(len(qv)) - 0.2, qv.sites_measurable_both, width=0.4, color=C["ink"], label="measurable by both")
ax.bar(np.arange(len(qv)) + 0.2, qv.sites_measurable_mpileup_only, width=0.4, color=C["grey"], label="mpileup only")
ax.set_yscale("log"); ax.set_xticks(np.arange(len(qv))); ax.set_xticklabels(qv["sample"], rotation=90, fontsize=6)
ax.set_ylabel("sites"); ax.set_ylim(top=3e6); ax.legend(loc="upper left", ncol=2, columnspacing=0.8); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
ax.scatter(qv.sites_measurable_both / 1e3, qv.pearson, s=16, color=C["ink"], linewidth=0)
ax.set_xlabel("sites measurable by both (thousands)"); ax.set_ylabel("Pearson r")
ax.set_ylim(0.99, 1.0); despine(ax)
save(fig, "FigureS2_quantifier_validation")

# ---------------- S3 ----------------
fig = figure(WIDTH, 86); gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.40)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
d = A.sort_values("fdr_re").head(25).iloc[::-1]
y = np.arange(len(d))
ax.errorbar(d.effect_re, y, xerr=1.96 * d.se_re, fmt="o", color=C["adj"], markersize=3, lw=0.8, capsize=0)
ax.axvline(0, color="#1b1b1b", lw=0.6)
ax.set_yticks(y); ax.set_yticklabels([f"{g.split(';')[0]} ({int(k)})" for g, k in zip(d.gene_name.astype(str), d.k_cancers)], fontsize=6)
ax.set_xlabel("adjusted meta effect (logit), tumour – normal")
ax.set_title("25 strongest adjusted-significant sites (gene; cancers)"); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
ax.scatter(A.I2, -np.log10(np.clip(A.loco_max_p, 1e-12, 1)), s=14, color=C["adj"], linewidth=0)
ax.axhline(-np.log10(0.05), color=C["ink"], lw=0.7, ls=(0, (3, 2)))
ax.set_xlabel("heterogeneity I$^2$ (%)"); ax.set_ylabel("–log$_{10}$ leave-one-cancer-out max P")
ax.set_title(f"Leave-one-cancer-out: {int((A.loco_max_p < 0.05).sum())} of {len(A)} robust")
ax.text(0.98, 0.04, "dashed line: P = 0.05", transform=ax.transAxes, ha="right", fontsize=6, color=C["ink"])
despine(ax)
save(fig, "FigureS3_activity_independent_robustness")

# ---------------- S4 ----------------
fig = figure(WIDTH, 70); gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.8], wspace=0.95)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
cl = HA.groupby(["cancer", "classification"]).size().unstack(fill_value=0)
order = [c for c in ["robust", "provisional", "technically_questionable"] if c in cl.columns]
left = np.zeros(len(cl))
for c, col in zip(order, [C["ink"], C["grey"], C["lgrey"]]):
    ax.barh(np.arange(len(cl)), cl[c], left=left, height=0.6, color=col, edgecolor="none", label=c.replace("_", " "))
    left += cl[c].to_numpy()
ax.set_yticks(np.arange(len(cl))); ax.set_yticklabels(cl.index)
ax.set_xlabel("hub candidates"); ax.set_title("Audit classification"); ax.set_xlim(0, 60); ax.legend(loc="upper right", bbox_to_anchor=(1.08, 0.58), fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
reasons = HA.reasons.dropna().str.split(";").explode().str.replace(r"=.*", "", regex=True).value_counts().head(8)[::-1]
ax.barh(np.arange(len(reasons)), reasons.to_numpy(), height=0.6, color=C["grey"], edgecolor="none")
RLAB = {"z_centered": "centred z < 3", "max|rho|confounder": "|$\\rho$| $\\geq$ 0.5 with a covariate", "boot_top10": "bootstrap < 0.8", "hub lost under strict eligibility": "lost under strict\neligibility", "mean_level_T": "mean level < 0.02", "prevalence_T": "prevalence < 0.5", "median_cov_T": "coverage < 30"}
ax.set_yticks(np.arange(len(reasons))); ax.set_yticklabels([RLAB.get(r, r) for r in reasons.index], fontsize=6)
ax.set_xlabel("candidates affected"); ax.set_title("Reasons for reclassification"); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
vals = [HA.boot_top5.mean(), HA.boot_top10.mean(), HA.boot_top20.mean()]
ax.bar([0, 1, 2], vals, width=0.5, color=C["ink"], edgecolor="none")
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Top\n5 %", "Top\n10 %", "Top\n20 %"])
ax.set_ylabel("mean bootstrap support"); ax.set_ylim(0, 1)
ax.set_title("Degree-threshold sensitivity"); despine(ax)
save(fig, "FigureS4_hub_audit")

# ---------------- S5 ----------------
fig = figure(WIDTH, 66); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.0], wspace=0.85)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
npairs = {"HNSC": 49, "LUAD": 27, "LIHC": 21, "KIRC": 10}
sd = 0.5
mde = {c: (stats.t.ppf(0.95, n - 1) + stats.t.ppf(0.8, n - 1)) * sd / np.sqrt(n) for c, n in npairs.items()}
rmin = {c: np.tanh((stats.norm.ppf(0.95) + stats.norm.ppf(0.8)) / np.sqrt(n - 3)) for c, n in npairs.items()}
x = np.arange(len(npairs))
ax.bar(x - 0.2, list(mde.values()), width=0.4, color=C["ink"], label="paired effect (logit)")
ax.bar(x + 0.2, list(rmin.values()), width=0.4, color=C["grey"], label="correlation |r|")
ax.set_xticks(x); ax.set_xticklabels([f"{c}\n(n = {n})" for c, n in npairs.items()])
ax.set_ylabel("minimum detectable effect\n(80 % power, one-sided $\\alpha$ = 0.05)")
ax.legend(loc="upper left", fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
SLAB = {"S_TN": "adjusted-significant", "S_TN_u": "unadjusted-shared", "C_cis": "cis shortlist", "C_cis_all": "cis meta-significant", "R_c": "rewiring score", "H_provisional": "hub candidates"}
TLAB = {"V2_adjusted": "adjusted", "V2_unadjusted": "unadjusted", "V3_tumor": "tumour", "V3_normal": "normal", "V5_rewiring": "", "V4_hub": ""}
sv = SV.copy(); sv["label"] = [f"{SLAB.get(a_, a_)}{', ' + TLAB[b_] if TLAB.get(b_) else ''}" for a_, b_ in zip(sv.set, sv.test)]
sv = sv.sort_values("frac_testable")
y = np.arange(len(sv))
ax.barh(y, sv.frac_testable, height=0.6, color=C["grey"], edgecolor="none")
for yy, r in zip(y, sv.itertuples()):
    ax.text(r.frac_testable + 0.01, yy, f"{int(r.testable):,}/{int(r.candidates):,}", va="center", fontsize=6)
ax.set_yticks(y); ax.set_yticklabels(sv.label, fontsize=6)
ax.set_xlim(0, 1.18); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_xlabel("fraction of candidates testable in validation"); despine(ax)
save(fig, "FigureS5_power_testability")

# ---------------- S6 ----------------
fig = figure(WIDTH, 66); gs = fig.add_gridspec(1, 2, wspace=0.34)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
d = S4a[(S4a.group == "tumor") & (S4a.signature == "ISG")]
x = np.arange(d.cancer.nunique()); cvs = sorted(d.cancer.unique())
for i, cvn in enumerate(["AEI_pct", "ADAR_log2cpm", "ADARB1_log2cpm"]):
    v = d[d.covariate == cvn].set_index("cancer").reindex(cvs)
    ax.bar(x + (i - 1) * 0.27, v.rho, width=0.25, color=[C["lgrey"], C["ink"], C["grey"]][i],
           edgecolor="none", label=["AEI", "ADAR1", "ADARB1"][i])
    for xi, (rho, fdr) in enumerate(zip(v.rho, v.fdr)):
        if pd.notna(fdr) and fdr < 0.05:
            ax.text(xi + (i - 1) * 0.27, rho + (0.03 if rho > 0 else -0.09), "*", ha="center", fontsize=6)
ax.axhline(0, color="#1b1b1b", lw=0.6)
ax.set_xticks(x); ax.set_xticklabels(cvs, rotation=90)
ax.set_ylabel("Spearman $\\rho$ with ISG signature (tumours)")
ax.legend(loc="lower left", fontsize=6, ncol=3); ax.set_ylim(-1.0, 1.0); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
d = S4b[S4b.signature == "ISG"]
cvs = sorted(d.cancer.unique()); x = np.arange(len(cvs))
for i, cvn in enumerate(["AEI_pct", "ADAR_log2cpm", "ADARB1_log2cpm"]):
    v = d[d.covariate == cvn].set_index("cancer").reindex(cvs)
    ax.bar(x + (i - 1) * 0.27, v.rho_paired_delta, width=0.25, color=[C["lgrey"], C["ink"], C["grey"]][i],
           edgecolor="none", label=["$\\Delta$AEI", "$\\Delta$ADAR1", "$\\Delta$ADARB1"][i])
ax.axhline(0, color="#1b1b1b", lw=0.6)
ax.set_xticks(x); ax.set_xticklabels(cvs, rotation=90)
ax.set_ylabel("Spearman $\\rho$ with $\\Delta$ISG (within patient)")
ax.legend(loc="lower left", fontsize=6, ncol=3); ax.set_ylim(-1.0, 1.0); despine(ax)
save(fig, "FigureS6_isg_adar_axis")

# ---------------- S7: statistical audit of the adjustment ----------------
COLd = pd.read_csv(TAB / "audit/collinearity_discovery.tsv", sep="\t"); COLv = pd.read_csv(TAB / "audit/collinearity_validation.tsv", sep="\t")
NUL = pd.read_csv(TAB / "audit/null_calibration_discovery.tsv", sep="\t"); SD = pd.read_csv(TAB / "audit/adjustment_sensitivity_discovery.tsv", sep="\t").set_index("model")
SVv = pd.read_csv(TAB / "audit/adjustment_sensitivity_validation.tsv", sep="\t").set_index("model")
fig = figure(WIDTH, 70); gs = fig.add_gridspec(1, 3, wspace=0.55)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
lab = [f"{c}" for c in COLd.cancer] + [f"{c}*" for c in COLv.cancer]; CC = pd.concat([COLd, COLv]); x = np.arange(len(CC)); w = 0.27
for i, (col, nm, colr) in enumerate((("R2_tumour_status_on_AEI", "AEI", C["lgrey"]), ("R2_tumour_status_on_ADAR1", "ADAR1", C["grey"]),
                                     ("R2_tumour_status_on_primary_covariates", "AEI + ADAR1 + depth", C["ink"]))):
    ax.bar(x + (i - 1) * w, CC[col], width=w * 0.92, color=colr, edgecolor="none", label=nm)
ax.set_xticks(x); ax.set_xticklabels(lab, rotation=90); ax.set_ylim(0, 1.0)
ax.set_ylabel("R$^2$, tumour status on covariates"); ax.set_title("Covariate–group collinearity")
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6, labelspacing=0.25); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
rows = [("unadjusted", "M0_unadjusted"), ("depth", "PD4_ddepth_only"), ("AEI", "PD2_dAEI_only"), ("ADAR1", "PD3_dADAR1_only"),
        ("AEI + ADAR1 + depth", "PD1_dAEI+dADAR1+ddepth"), ("LOCO-chr index\n+ ADAR1 + depth", "PD6_dLOCOchr+dADAR1+ddepth"), ("ADAR1 + ADARB1\n+ depth", "PD8_dADAR1+dADARB1+ddepth")]
y = np.arange(len(rows))[::-1]
ax.barh(y + 0.18, [SD.meta_fdr05[m] for _, m in rows], height=0.34, color=C["disc"], edgecolor="none", label="discovery")
ax.barh(y - 0.18, [SVv.meta_fdr05[m] for _, m in rows], height=0.34, color=C["val"], edgecolor="none", label="validation")
for yy, (_, m) in zip(y, rows):
    ax.text(SD.meta_fdr05[m] * 1.15, yy + 0.18, f"{int(SD.meta_fdr05[m]):,}", va="center", fontsize=6); ax.text(SVv.meta_fdr05[m] * 1.15, yy - 0.18, f"{int(SVv.meta_fdr05[m]):,}", va="center", fontsize=6)
ax.set_xscale("log"); ax.set_xlim(5, 4e4); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=6)
ax.set_xlabel("sites at meta FDR < 0.05"); ax.set_title("Paired-difference models")
ax.legend(loc="lower right", bbox_to_anchor=(1.05, -0.02), fontsize=6); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
xx = np.arange(len(NUL))
ax.bar(xx - 0.2, NUL.observed_fdr05, width=0.4, color=[C["dependent"], C["independent"]], edgecolor="none")
ax.bar(xx + 0.2, np.maximum(NUL.null_max, 0.5), width=0.4, color=C["lgrey"], edgecolor="none")
for i, r_ in enumerate(NUL.itertuples()):
    ax.text(i - 0.2, r_.observed_fdr05 * 1.2, f"{int(r_.observed_fdr05):,}", ha="center", fontsize=6)
    ax.text(i + 0.2, max(r_.null_max, 0.5) * 1.2, f"max {int(r_.null_max)}\nmean {r_.null_mean_fdr05:.1f}", ha="center", fontsize=6)
ax.set_yscale("log"); ax.set_ylim(0.4, 3e4); ax.set_xticks(xx); ax.set_xticklabels(["unadjusted", "adjusted"])
ax.set_ylabel("sites at meta FDR < 0.05"); ax.set_title("Sign-flip null (100 replicates)")
ax.text(0.98, 0.97, "coloured: observed\ngrey: null", transform=ax.transAxes, ha="right", va="top", fontsize=6, color=C["ink"]); despine(ax)
save(fig, "FigureS7_adjustment_audit")

# ---------------- S8: public perturbation and eCLIP annotation ----------------
KO = pd.read_csv(TAB / "audit/adar1ko_candidate_results.tsv", sep="\t"); EC = pd.read_csv(TAB / "audit/eclip_enrichment.tsv", sep="\t")
fig = figure(WIDTH, 70); gs = fig.add_gridspec(1, 3, wspace=0.55)
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
t = KO[KO.testable]
bg = t[t.set.str.contains("unadjusted_shared_random1000")]; cd = t[t.set.str.contains("S_TN_39|cis_")]
ax.scatter(bg.wt_mean, bg.ko_mean, s=4, color=C["dependent"], alpha=0.5, linewidth=0, label=f"unadjusted-shared sample ({len(bg)})")
ax.scatter(cd.wt_mean, cd.ko_mean, s=12, color=C["independent"], linewidth=0, label=f"candidates ({len(cd)})", zorder=4)
ax.plot([0, 1], [0, 1], color=C["grey"], lw=0.6, ls=(0, (3, 2))); ax.set_xlim(0, 1.03); ax.set_ylim(-0.03, 1.38); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_xlabel("editing level, HEK293T wild type"); ax.set_ylabel("editing level, ADAR1 knockout"); ax.set_title("ADAR1 dependence of sites")
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6, handletextpad=0.2, labelspacing=0.25); despine(ax)
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
sets_ = [("unadjusted_shared_random1000", "unadjusted\nshared"), ("S_TN_39", "adjusted\nsignif."), ("cis_replicated", "replicated\ncis")]
cls = ["ADAR1_dependent", "partial", "retained_in_ADAR1_KO", "not_testable"]; colr = [C["ink"], C["grey"], C["independent"], C["lgrey"]]
bot = np.zeros(len(sets_))
for k, cc in zip(cls, colr):
    v = np.array([(KO[KO.set.str.contains(sn)]["class"] == k).mean() * 100 for sn, _ in sets_])
    ax.bar(np.arange(len(sets_)), v, bottom=bot, width=0.6, color=cc, edgecolor="none", label=k.replace("_", " ").replace("in ADAR1 KO", "in KO")); bot += v
ax.set_xticks(np.arange(len(sets_))); ax.set_xticklabels([l for _, l in sets_], fontsize=6); ax.set_ylabel("sites (%)"); ax.set_ylim(0, 138); ax.set_yticks([0, 25, 50, 75, 100])
ax.set_title("Classification in knockout"); ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6, ncol=2, columnspacing=0.8, labelspacing=0.25); despine(ax)
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
e = EC[(EC.rbp == "ANY") & (EC.region == "UTR3") & (EC.window == 0)].set_index("set").reindex(["S_TN_39", "cis_shortlist", "cis_replicated"])
xx = np.arange(len(e))
ax.bar(xx - 0.2, e.cand_frac * 100, width=0.4, color=C["independent"], edgecolor="none", label="candidate sites")
ax.bar(xx + 0.2, e.bg_frac * 100, width=0.4, color=C["lgrey"], edgecolor="none", label="tested 3'UTR sites")
for i, r_ in enumerate(e.itertuples()):
    ax.text(i - 0.2, r_.cand_frac * 100 + 1.5, f"{int(r_.cand_hit)}/{int(r_.cand_n)}", ha="center", fontsize=6)
ax.set_xticks(xx); ax.set_xticklabels(["adjusted-\nsignificant", "cis\nshortlist", "replicated\ncis"], fontsize=6)
ax.set_ylabel("3'UTR sites inside an eCLIP peak (%)"); ax.set_ylim(0, 70); ax.set_title("ENCODE eCLIP overlap")
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), fontsize=6); despine(ax)
save(fig, "FigureS8_public_data_annotation")
print("supplementary figures written")
