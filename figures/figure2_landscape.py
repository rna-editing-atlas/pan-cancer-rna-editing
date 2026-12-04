#!/usr/bin/env python3
"""Figure 2 — Pan-cancer A-to-I editing landscape in the discovery set.
a paired tumour vs matched-normal Alu Editing Index per cancer (within-patient differences; Wilcoxon signed-rank, BH)
b within-patient ΔAEI vs ΔADAR1 and ΔADAR2 expression (Spearman per cancer)
c mismatch-type spectrum of high-confidence sites (A>G dominance; QC spectrum table)
d site-level editing level distribution by repeat class and region (SA2 annotation of the union)
Source: processed/discovery/expression/covariates.tsv, intermediate/discovery_cohort/candidates/qc_spectrum.tsv,
        results/qc/discovery/sample_metrics.tsv, processed/annotation/discovery_sites.annot.tsv.gz, matrix level_wide.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

cov = pd.read_csv(DATA / "processed/discovery/expression/covariates.tsv", sep="\t").set_index("sample")
excl = set(pd.read_csv(QC / "discovery/exclusions.tsv", sep="\t")["sample"])
cov = cov[~cov.index.isin(excl)]
CANCERS = ["BRCA", "COAD", "HNSC", "KIRC", "LIHC", "LUAD", "LUSC", "PRAD", "STAD", "THCA"]

pairs = {}
for c in CANCERS:
    cv = cov[cov.cancer_type == c]
    pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
    pairs[c] = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]

fig = figure(WIDTH, 108)
gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1.0], height_ratios=[1, 1], hspace=0.62, wspace=0.30)

# ---------------- a: paired AEI ----------------
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
rows = []
for c in CANCERS:
    pr = pairs[c]
    if len(pr) < 3:
        rows.append((c, len(pr), np.nan, np.nan, np.nan)); continue
    t = cov.loc[[a for a, b in pr], "AEI_pct"].to_numpy(float); n = cov.loc[[b for a, b in pr], "AEI_pct"].to_numpy(float)
    d = t - n; p = stats.wilcoxon(d).pvalue
    rows.append((c, len(pr), float(np.median(d)), p, float((d > 0).mean())))
A = pd.DataFrame(rows, columns=["cancer", "n", "median_d", "p", "frac_up"])
A["fdr"] = np.nan
m = A.p.notna(); A.loc[m, "fdr"] = multipletests(A.loc[m, "p"], method="fdr_bh")[1]
rng = np.random.default_rng(0)
for i, c in enumerate(CANCERS):
    pr = pairs[c]
    if not pr:
        continue
    t = cov.loc[[a for a, b in pr], "AEI_pct"].to_numpy(float); n = cov.loc[[b for a, b in pr], "AEI_pct"].to_numpy(float)
    d = t - n
    ax.scatter(rng.normal(i, 0.075, len(d)), d, s=3.4, color=CANCER[c], alpha=0.55, linewidth=0, zorder=2)
    ax.plot([i - 0.28, i + 0.28], [np.median(d)] * 2, color="#1b1b1b", lw=1.1, zorder=4, solid_capstyle="butt")
ax.axhline(0, color=C["grey"], lw=0.6, ls=(0, (3, 2)), zorder=1)
ymax = 3.4
for i, c in enumerate(CANCERS):
    r = A[A.cancer == c].iloc[0]
    lab = stars(r.fdr) if np.isfinite(r.fdr) else "–"
    ax.text(i, ymax * 0.93, lab, ha="center", va="center", fontsize=6, color=C["hi"])
ax.set_xticks(range(len(CANCERS)))
ax.set_xticklabels([f"{c}\n({int(A[A.cancer == c].n.iloc[0])})" for c in CANCERS], rotation=90)
ax.set_ylabel("$\\Delta$AEI, tumour – normal (%)"); ax.set_ylim(-ymax, ymax)
ax.set_title("Global editing activity, tumour vs matched normal")
despine(ax)

# ---------------- b: ΔAEI vs ΔADAR ----------------
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
rr = []
for c in CANCERS:
    pr = pairs[c]
    if len(pr) < 10:
        continue
    T = [a for a, b in pr]; N = [b for a, b in pr]
    dA = cov.loc[T, "AEI_pct"].to_numpy(float) - cov.loc[N, "AEI_pct"].to_numpy(float)
    d1 = cov.loc[T, "ADAR_log2cpm"].to_numpy(float) - cov.loc[N, "ADAR_log2cpm"].to_numpy(float)
    d2 = cov.loc[T, "ADARB1_log2cpm"].to_numpy(float) - cov.loc[N, "ADARB1_log2cpm"].to_numpy(float)
    rr.append((c, len(pr), stats.spearmanr(dA, d1)[0], stats.spearmanr(dA, d2)[0]))
R = pd.DataFrame(rr, columns=["cancer", "n", "ADAR1", "ADAR2"])
y = np.arange(len(R))
ax.barh(y + 0.19, R.ADAR1, height=0.36, color=C["ink"], edgecolor="none", label="$\\Delta$ADAR1")
ax.barh(y - 0.19, R.ADAR2, height=0.36, color=C["grey"], edgecolor="none", label="$\\Delta$ADARB1")
ax.axvline(0, color="#1b1b1b", lw=0.6)
ax.set_yticks(y); ax.set_yticklabels([f"{c} ({n})" for c, n in zip(R.cancer, R.n)])
ax.set_xlabel("Spearman $\\rho$ with $\\Delta$AEI"); ax.set_xlim(-0.85, 0.85)
ax.set_title("$\\Delta$AEI vs $\\Delta$ADAR expression")
ax.legend(loc="lower left", bbox_to_anchor=(-0.03, 0.10), labelspacing=0.25); ax.invert_yaxis(); despine(ax)

# ---------------- c: mismatch spectrum ----------------
ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "c")
sp = pd.read_csv(DATA / "intermediate/discovery_cohort/candidates/qc_spectrum.tsv", sep="\t")
types = ["n_AG", "n_CT", "n_AC", "n_AT", "n_CA", "n_CG", "n_GC", "n_GT", "n_TA", "n_TG", "n_GA", "n_TC"]
avail = [t for t in types if t in sp.columns]
tot = sp[avail].sum(0)
# strand-resolved A>G and its reverse-complement partner T>C are the same event class; keep as reported
frac = (tot / tot.sum() * 100).sort_values(ascending=False)
names = [t[2:].replace("A", "A>").replace("C", "C>", 1) for t in frac.index]
labels = [f"{t[2]}>{t[3]}" for t in frac.index]
cols = [C["ink"] if l in ("A>G", "T>C") else C["lgrey"] for l in labels]
ax.bar(range(len(frac)), frac.to_numpy(), color=cols, edgecolor="none", width=0.72)
ax.set_xticks(range(len(frac))); ax.set_xticklabels(labels, rotation=90)
ax.set_ylabel("high-confidence sites (%)")
ax.set_title("Mismatch spectrum of high-confidence sites")
ax.text(0.97, 0.92, f"A>G + T>C = {frac[[l in ('A>G','T>C') for l in labels]].sum():.1f}%",
        transform=ax.transAxes, ha="right", fontsize=6, color=C["hi"])
despine(ax)

# ---------------- d: editing level by annotation ----------------
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "d")
ann = pd.read_csv(DATA / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t",
                  usecols=["site_id", "region", "repeat_class"], low_memory=False)
sites = pd.read_csv(DATA / "intermediate/discovery_cohort/matrix/sites.tsv", sep="\t", usecols=["site_id"])
rng2 = np.random.default_rng(7)
sub = sites.sample(n=min(120000, len(sites)), random_state=7)
idx = pd.Index(sites.site_id).get_indexer(sub.site_id)
smp = cov.index[cov.tumor_normal == "tumor"].tolist()[:80]
lev = pq.read_table(DATA / "intermediate/discovery_cohort/matrix/level_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
er = pq.read_table(DATA / "intermediate/discovery_cohort/matrix/er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
L = np.where(er >= 20, lev, np.nan)
mean_level = np.nanmean(L, 1)
d = sub.assign(mean_level=mean_level).merge(ann, on="site_id").dropna(subset=["mean_level"])
order = ["Alu", "repetitive_nonAlu", "nonrepetitive"]
disp = {"Alu": "Alu", "repetitive_nonAlu": "other repeat", "nonrepetitive": "non-repetitive"}
parts = [d.loc[d.repeat_class == k, "mean_level"].dropna().to_numpy() for k in order]
bp = ax.boxplot(parts, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color=C["ink"], lw=1.2))
for p, col in zip(bp["boxes"], [C["lgrey"], C["lgrey"], C["lgrey"]]):
    p.set_facecolor(col); p.set_edgecolor(C["ink"]); p.set_linewidth(0.6)
ax.set_xticks([1, 2, 3]); ax.set_xticklabels([f"{disp[k]}\n(n = {len(p):,})" for k, p in zip(order, parts)])
ax.set_ylabel("mean editing level (tumour)")
ax.set_ylim(0, 0.42)
ax.set_title("Editing level by repeat context")
despine(ax)

save(fig, "Figure2_pan_cancer_landscape")
A.to_csv(REPO / "results/figures/source_data/Fig2a_paired_AEI.tsv", sep="\t", index=False)
R.to_csv(REPO / "results/figures/source_data/Fig2b_delta_AEI_vs_ADAR.tsv", sep="\t", index=False)
frac.rename("percent").to_csv(REPO / "results/figures/source_data/Fig2c_mismatch_spectrum.tsv", sep="\t")
d.groupby("repeat_class").mean_level.describe().to_csv(REPO / "results/figures/source_data/Fig2d_level_by_repeat.tsv", sep="\t")
print(A.to_string(index=False)); print(R.round(3).to_string(index=False))
