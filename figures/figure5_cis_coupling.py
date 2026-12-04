#!/usr/bin/env python3
"""Figure 5 — Editing–expression coupling at the host transcript, and its dependence on measurement depth.
a adjusted host-gene correlation vs the site's own level–coverage correlation (abundance-dependence diagnostic)
b coverage-stratified retention of the effect (|r| at >=20 reads vs >=50 reads and partial on coverage)
c FAM118A 3'UTR example: per-sample residual editing vs residual host expression (discovery cancer with the
  strongest coverage-robust association) and the matching validation cohort
d APOL1 3'UTR example, same layout
e replication of the cis candidates in the independent cohorts (frozen V3 criterion)
Source: results/tables/discovery/{cis_host_coupling_all.tsv.gz,cis_coverage_stratified.tsv},
        results/tables/validation/{set_verdicts,validation_candidates_scored}.tsv, matrices and expression residuals.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent))
from figstyle import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

A = pd.read_csv(TAB / "discovery/cis_host_coupling_all.tsv.gz", sep="\t")
CS = pd.read_csv(TAB / "discovery/cis_coverage_stratified.tsv", sep="\t")
SV = pd.read_csv(TAB / "validation/set_verdicts.tsv", sep="\t")
V = pd.read_csv(TAB / "validation/validation_candidates_scored.tsv", sep="\t")

fig = figure(WIDTH, 112)
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.62, wspace=0.62)

# ---------------- a: abundance diagnostic ----------------
ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "a")
sig = A[A.fdr < 0.05]
ax.scatter(A.rho_cov.sample(min(len(A), 40000), random_state=1), A.r_adj.sample(min(len(A), 40000), random_state=1),
           s=0.8, color=C["lgrey"], linewidth=0, rasterized=True, label="All")
flag = sig[sig.abundance_dependent]
ax.scatter(sig.rho_cov[~sig.abundance_dependent], sig.r_adj[~sig.abundance_dependent], s=9, color=C["adj"],
           linewidth=0, label="FDR < 0.05", zorder=4)
ax.scatter(flag.rho_cov, flag.r_adj, s=9, color=C["flag"], linewidth=0, label=f"Flagged ({int(sig.abundance_dependent.sum())}/{len(sig)})", zorder=4)
ax.axhline(0, color=C["grey"], lw=0.5); ax.axvline(0, color=C["grey"], lw=0.5)
ax.set_xlabel("$\\rho$ (editing level, site coverage)"); ax.set_ylabel("adjusted r, editing vs host expression")
ax.set_xlim(-1, 1); ax.set_ylim(-1.5, 1.5); ax.set_yticks([-1, -0.5, 0, 0.5, 1])
ax.set_title("Abundance dependence")
ax.legend(loc="lower center", bbox_to_anchor=(0.58, -0.03), ncol=3, markerscale=1.2, handletextpad=0.1, columnspacing=0.6, borderpad=0.1); despine(ax)

# ---------------- b: coverage-stratified retention ----------------
ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "b")
d = CS.dropna(subset=["r_20", "r_partial_cov"])
ax.scatter(d.r_20.abs(), d.r_partial_cov.abs(), s=5, color=C["lgrey"], linewidth=0, label="candidate pairs")
rob = d[d.coverage_robust]
ax.scatter(rob.r_20.abs(), rob.r_partial_cov.abs(), s=6, color=C["ok"], linewidth=0, label="coverage-robust", zorder=4)
lim = 1.0
ax.plot([0, lim], [0, lim], color=C["grey"], lw=0.6, ls=(0, (3, 2)))
ax.plot([0, lim], [0, 0.8 * lim], color=C["ok"], lw=0.6, ls=(0, (1, 2)))
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_xlabel("|r| at $\\geq$20 reads"); ax.set_ylabel("|r| partialling out coverage")
ax.set_title("Coverage sensitivity")
sh = CS[CS.cset == "shortlist"]
ax.legend(loc="upper left", bbox_to_anchor=(-0.03, 1.02), markerscale=1.4, handletextpad=0.2, labelspacing=0.25); despine(ax)

# ---------------- c: replication summary (top-right) ----------------
ax = fig.add_subplot(gs[0, 2]); panel_label(ax, "c")
rows = [("C_cis", "V3_tumour", "shortlist\ntumour"), ("C_cis", "V3_normal", "shortlist\nnormal"),
        ("C_cis_all", "V3_tumour", "all meta-significant\ntumour"), ("C_cis_all", "V3_normal", "all meta-significant\nnormal")]
y = np.arange(len(rows))[::-1]
for (st, te, lab), yy in zip(rows, y):
    r = SV[(SV.set == st) & (SV.test == te.replace("tumour", "tumor"))]
    if not len(r):
        continue
    r = r.iloc[0]
    ax.barh(yy, r.sign_agreement, height=0.46, color=C["val"], edgecolor="none")
    ax.text(r.sign_agreement + 0.015, yy, f"{r.sign_agreement:.2f}  {fmt_p(r.binomial_p)}\n"
                                          f"{int(r.replicated)} replicated / {int(r.testable)} testable",
            va="center", fontsize=6, color="#232323")
ax.axvline(0.5, color=C["grey"], lw=0.7, ls=(0, (3, 2)))
ax.set_yticks(y); ax.set_yticklabels([r[2] for r in rows])
ax.set_xlim(0, 2.1); ax.set_xticks([0, 0.5, 1.0])
ax.set_xlabel("directional agreement in validation")
ax.set_title("Replication of cis coupling")
despine(ax)

# ---------------- c/d: example scatters ----------------
def residualize(y, X):
    m = ~np.isnan(y)
    if m.sum() < X.shape[1] + 3:
        return np.full_like(y, np.nan)
    b, *_ = np.linalg.lstsq(X[m], y[m], rcond=None)
    r = np.full_like(y, np.nan); r[m] = y[m] - X[m] @ b
    return r


def panel_example(ax, site, gene, disc_cancer, disc_group, val_cancer, val_group, label):
    out = []
    for tag, cancer, group, root, col in (("discovery", disc_cancer, disc_group, "discovery", C["disc"]),
                                          ("validation", val_cancer, val_group, "validation", C["val"])):
        if cancer is None:
            continue
        cov = pd.read_csv(DATA / f"processed/{root}/expression/covariates.tsv", sep="\t").set_index("sample")
        exdir = QC / ("discovery/exclusions.tsv" if root == "discovery" else "validation/exclusions.tsv")
        excl = set(pd.read_csv(exdir, sep="\t")["sample"]) if exdir.exists() else set()
        mdir = DATA / ("intermediate/discovery_cohort/matrix" if root == "discovery" else "intermediate/validation_cohort/matrix")
        cpm = pd.read_parquet(DATA / f"processed/{root}/expression/log2cpm.parquet")
        smp = [s for s in cov.index[(cov.cancer_type == cancer) & (cov.tumor_normal == group)] if s not in excl and s in cpm.columns]
        sites = pd.read_csv(mdir / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy()
        i = int(np.where(sites == site)[0][0])
        lev = pq.read_table(mdir / "level_wide.parquet", columns=smp).to_pandas().to_numpy()[i]
        er = pq.read_table(mdir / "er_wide.parquet", columns=smp).to_pandas().to_numpy()[i].astype(float)
        L = np.where(er >= 20, lev, np.nan)
        yv = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02))
        cis = pd.read_csv(DATA / f"processed/{root}/networks/{cancer}/{group}/l1_cis.tsv.gz", sep="\t")
        gid = cis[(cis.site_id == site) & cis.host_gene].gene_id
        gid = gid.iloc[0] if len(gid) else None
        if gid is None or gid not in cpm.index:
            continue
        xv = cpm.loc[gid, smp].to_numpy(float)
        cvs = cov.loc[smp]
        X = np.column_stack([np.ones(len(smp)), cvs.AEI_pct, cvs.ADAR_log2cpm, cvs.log10_pairs]).astype(float)
        if cvs.cohort.nunique() > 1:
            X = np.column_stack([X, pd.get_dummies(cvs.cohort, drop_first=True).to_numpy(float)])
        ry, rx = residualize(yv, X), residualize(xv, X)
        m = ~np.isnan(ry) & ~np.isnan(rx)
        r, p = stats.pearsonr(ry[m], rx[m])
        ax.scatter(ry[m], rx[m], s=7, color=col, alpha=0.75, linewidth=0, label=f"{tag} {cancer}, n = {m.sum()}")
        z = np.polyfit(ry[m], rx[m], 1); xs = np.linspace(np.nanmin(ry[m]), np.nanmax(ry[m]), 20)
        ax.plot(xs, np.polyval(z, xs), color=col, lw=0.9)
        out.append((tag, cancer, group, int(m.sum()), r, p))
    ax.set_xlabel("residual editing level (logit)"); ax.set_ylabel("residual host expression\n(log$_2$ CPM)")
    ax.set_title(f"{gene} {label}")
    ax.margins(y=0.30)
    neg = out and out[0][4] < 0
    hd, lb = ax.get_legend_handles_labels()
    lb = [f"{l}, r = {o[4]:.2f}".replace("-", "\u2212") for l, o in zip(lb, out)]
    ax.legend(hd, lb, loc="lower left" if neg else "upper left", bbox_to_anchor=(-0.03, -0.02) if neg else (-0.03, 1.02), markerscale=1.3,
              handletextpad=0.2, labelspacing=0.25)
    despine(ax)
    return pd.DataFrame(out, columns=["set", "cancer", "group", "n", "r", "p"])


ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "d")
f1 = panel_example(ax, "chr22:45340886:+:A>G", "FAM118A", "STAD", "normal", "HNSC", "normal", "3'UTR site")
ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "e")
f2 = panel_example(ax, "chr22:36266900:+:A>G", "APOL1", "STAD", "tumor", "LUAD", "tumor", "3'UTR site")

# ---------------- f: top replicated cis sites ----------------
ax = fig.add_subplot(gs[1, 2]); panel_label(ax, "f")
rep = pd.read_csv(TAB / "validation/cis_replicated_sites.tsv", sep="\t")
rep["gene"] = rep.gene_name.astype(str).str.split(";").str[0]
G = rep.groupby("gene").agg(n_sites=("site_id", "nunique"), max_cohorts=("k", "max"), mean_r=("val_mean", "mean")).reset_index()
G = G.sort_values(["max_cohorts", "n_sites", "mean_r"], ascending=[False, False, False]).head(12)
y = np.arange(len(G))[::-1]
ax.barh(y, G.mean_r, height=0.6, color=[C["pos"] if v > 0 else C["neg"] for v in G.mean_r], edgecolor="none")
ax.set_yticks(y)
ax.set_yticklabels([f"{(g if not g.startswith('ENSG') else 'ENSG…' + g[-6:])} ({int(ns)})" for g, ns in zip(G.gene, G.n_sites)], fontsize=6)
ax.axvline(0, color="#1b1b1b", lw=0.6)
ax.set_xlabel("mean validation r")
ax.set_title("Replicated genes (sites)")
ax.set_xlim(-0.85, 0.85); despine(ax)

save(fig, "Figure5_cis_coupling")
out = REPO / "results/figures/source_data"
sig[["cancer", "group", "site_id", "gene_id", "r_adj", "fdr", "rho_cov", "abundance_dependent"]].to_csv(out / "Fig5a_significant_edges.tsv", sep="\t", index=False)
CS.to_csv(out / "Fig5b_coverage_stratified.tsv", sep="\t", index=False)
pd.concat([f1.assign(panel="c"), f2.assign(panel="d")]).to_csv(out / "Fig5cd_examples.tsv", sep="\t", index=False)
rep.to_csv(out / "Fig5f_replicated_cis_sites.tsv", sep="\t", index=False)
G.to_csv(out / "Fig5f_replicated_cis_genes.tsv", sep="\t", index=False)
print(f1.to_string(index=False)); print(f2.to_string(index=False))
