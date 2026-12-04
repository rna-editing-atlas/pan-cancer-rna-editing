#!/usr/bin/env python3
"""REDItools QUANT vs mpileup QUANT validation at the same union HC A>G sites (D-026 evidence).

Per sample: parse both outputs (REDItools-format columns; edited = G on + / C on − transcribed strand,
ref = A / T), restrict to sites measurable (edited+ref >= min_cov) by BOTH methods, and compute:
Pearson/Spearman, OLS slope/intercept (mpileup ~ reditools), |Δ| distribution (median, p90, p99, max,
fraction > 0.05 / 0.10), bias (mean Δ = mpileup − reditools) stratified by coverage and by editing level,
concordance in low (<0.05) / moderate (0.05–0.3) / high (>0.3) editing strata, measurability by method,
and disagreement by site class (repeat_class, REDIportal, strand). Outputs TSVs + PNG panels.
Usage: compare_quant.py --sites hc_ag_sites.bed --union sites_union.tsv.gz --sheet sheet.tsv
       --pairs sample:reditools.txt.gz:mpileup.txt.gz [...] --out DIR [--min_cov 10]
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--sites", required=True); ap.add_argument("--union", required=True); ap.add_argument("--sheet", required=True)
ap.add_argument("--pairs", nargs="+", required=True); ap.add_argument("--out", required=True); ap.add_argument("--min_cov", type=int, default=10)
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
sites = pd.read_csv(a.sites, sep="\t", header=None, names=["chrom", "start", "pos", "site_id", "score", "strand"], dtype={"chrom": str})
un = pd.read_csv(a.union, sep="\t", usecols=["site_id", "repeat_class", "rediportal_known", "strand_status"], low_memory=False)
sites = sites.merge(un, on="site_id", how="left")
sheet = pd.read_csv(a.sheet, sep="\t").set_index("sample_id")


def load(path):
    q = pd.read_csv(path, sep="\t", usecols=[0, 1, 6], names=["chrom", "pos", "bc"], header=0, dtype={"chrom": str}, compression="gzip")
    bc = np.array(q["bc"].str.strip("[]").str.split(",").tolist(), dtype=np.int64)
    return q.drop(columns="bc").assign(A=bc[:, 0], C=bc[:, 1], G=bc[:, 2], T=bc[:, 3])


def levels(q):
    m = sites[["site_id", "chrom", "pos", "strand"]].merge(q, on=["chrom", "pos"], how="left")
    plus = m.strand == "+"
    ed = np.where(plus, m.G, m.C); rf = np.where(plus, m.A, m["T"])
    er = pd.Series(ed, index=m.site_id).fillna(0) + pd.Series(rf, index=m.site_id).fillna(0)
    lvl = pd.Series(ed, index=m.site_id) / er.replace(0, np.nan)
    return pd.DataFrame({"er": er, "level": lvl, "covered": ~m.A.isna().to_numpy()})


summary, strata, classes, cov_bias, lvl_bias, allpts = [], [], [], [], [], []
for spec in a.pairs:
    s, rp, mp = spec.split(":")
    R, M = levels(load(rp)), levels(load(mp))
    tn = sheet.loc[s, "tumor_normal"] if s in sheet.index else "?"
    both = (R.er >= a.min_cov) & (M.er >= a.min_cov)
    x, y = R.level[both], M.level[both]
    d = y - x
    pr = stats.pearsonr(x, y).statistic; sp = stats.spearmanr(x, y).statistic
    slope, intercept = np.polyfit(x, y, 1)
    rec = {"sample": s, "tumor_normal": tn, "sites_measurable_reditools": int((R.er >= a.min_cov).sum()),
           "sites_measurable_mpileup": int((M.er >= a.min_cov).sum()), "sites_measurable_both": int(both.sum()),
           "sites_measurable_mpileup_only": int(((M.er >= a.min_cov) & ~(R.er >= a.min_cov)).sum()),
           "sites_measurable_reditools_only": int(((R.er >= a.min_cov) & ~(M.er >= a.min_cov)).sum()),
           "pearson": pr, "spearman": sp, "slope": slope, "intercept": intercept, "mean_delta": d.mean(),
           "median_abs_delta": d.abs().median(), "p90_abs_delta": d.abs().quantile(0.9), "p99_abs_delta": d.abs().quantile(0.99),
           "max_abs_delta": d.abs().max(), "frac_abs_delta_gt_0.05": float((d.abs() > 0.05).mean()), "frac_abs_delta_gt_0.10": float((d.abs() > 0.10).mean()),
           "median_coverage_ratio_mp_over_rt": float((M.er[both] / R.er[both]).median())}
    summary.append(rec)
    for name, m_ in [("low<0.05", x < 0.05), ("moderate0.05-0.3", (x >= 0.05) & (x < 0.3)), ("high>=0.3", x >= 0.3)]:
        xx, yy = x[m_], y[m_]
        strata.append({"sample": s, "tumor_normal": tn, "stratum": name, "n": int(m_.sum()),
                       "pearson": stats.pearsonr(xx, yy).statistic if m_.sum() > 10 else np.nan,
                       "mean_delta": float((yy - xx).mean()), "median_abs_delta": float((yy - xx).abs().median())})
    cb = pd.DataFrame({"cov": R.er[both], "d": d}); cb["cov_bin"] = pd.cut(cb["cov"], [9, 19, 29, 49, 99, 199, 1e9], labels=["10-19", "20-29", "30-49", "50-99", "100-199", "200+"])
    for b, g in cb.groupby("cov_bin", observed=True):
        cov_bias.append({"sample": s, "cov_bin": b, "n": len(g), "mean_delta": g.d.mean(), "median_abs_delta": g.d.abs().median(), "p99_abs_delta": g.d.abs().quantile(0.99)})
    lb = pd.DataFrame({"lvl": x, "d": d}); lb["lvl_bin"] = pd.cut(lb["lvl"], [-0.001, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0], labels=["0-0.02", "0.02-0.05", "0.05-0.1", "0.1-0.2", "0.2-0.3", "0.3-0.5", "0.5-1"])
    for b, g in lb.groupby("lvl_bin", observed=True):
        lvl_bias.append({"sample": s, "level_bin": b, "n": len(g), "mean_delta": g.d.mean(), "median_abs_delta": g.d.abs().median(), "p99_abs_delta": g.d.abs().quantile(0.99)})
    cl = sites.set_index("site_id").loc[x.index, ["repeat_class", "rediportal_known", "strand_status"]].assign(d=d.to_numpy())
    for (rc, rk), g in cl.groupby(["repeat_class", "rediportal_known"]):
        classes.append({"sample": s, "repeat_class": rc, "rediportal_known": rk, "n": len(g), "mean_delta": g.d.mean(), "median_abs_delta": g.d.abs().median(), "frac_abs_delta_gt_0.05": float((g.d.abs() > 0.05).mean())})
    allpts.append(pd.DataFrame({"sample": s, "x": x.to_numpy(), "y": y.to_numpy(), "cov": R.er[both].to_numpy()}))
    # worst-disagreement sites for inspection
    worst = pd.DataFrame({"site_id": x.index, "reditools": x.to_numpy(), "mpileup": y.to_numpy(), "cov_rt": R.er[both].to_numpy(), "cov_mp": M.er[both].to_numpy()})
    worst["abs_delta"] = (worst.mpileup - worst.reditools).abs()
    worst.sort_values("abs_delta", ascending=False).head(200).merge(sites[["site_id", "repeat_class", "rediportal_known"]], on="site_id").to_csv(out / f"worst_sites_{s}.tsv", sep="\t", index=False)

S = pd.DataFrame(summary); S.to_csv(out / "summary.tsv", sep="\t", index=False)
pd.DataFrame(strata).to_csv(out / "by_editing_stratum.tsv", sep="\t", index=False)
pd.DataFrame(cov_bias).to_csv(out / "bias_by_coverage.tsv", sep="\t", index=False)
pd.DataFrame(lvl_bias).to_csv(out / "bias_by_level.tsv", sep="\t", index=False)
pd.DataFrame(classes).to_csv(out / "by_site_class.tsv", sep="\t", index=False)
A = pd.concat(allpts)
nsamp = A["sample"].nunique(); ncol = min(3, nsamp); nrow = int(np.ceil(nsamp / ncol))
fig, ax = plt.subplots(nrow, ncol, figsize=(5 * ncol, 4.5 * nrow), squeeze=False)
for i, (s, g) in enumerate(A.groupby("sample")):
    axx = ax.flat[i]; axx.hexbin(g.x, g.y, gridsize=60, bins="log", cmap="viridis"); axx.plot([0, 1], [0, 1], "r--", lw=1)
    r = S.set_index("sample").loc[s]; axx.set_title(f"{s}\nr={r.pearson:.4f} slope={r.slope:.3f} int={r.intercept:.4f}", fontsize=9)
    axx.set_xlabel("REDItools level"); axx.set_ylabel("mpileup level")
plt.tight_layout(); plt.savefig(out / "scatter_panels.png", dpi=110); plt.close()
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
cb = pd.DataFrame(cov_bias); lb = pd.DataFrame(lvl_bias)
for s, g in cb.groupby("sample"): ax[0].plot(g.cov_bin.astype(str), g.mean_delta, marker="o", label=s)
ax[0].axhline(0, color="k", lw=0.8); ax[0].set_title("mean(mpileup − REDItools) by coverage"); ax[0].set_xlabel("coverage (edited+ref)"); ax[0].legend(fontsize=7)
for s, g in lb.groupby("sample"): ax[1].plot(g.level_bin.astype(str), g.mean_delta, marker="o", label=s)
ax[1].axhline(0, color="k", lw=0.8); ax[1].set_title("mean(mpileup − REDItools) by REDItools level"); ax[1].set_xlabel("editing level bin")
plt.tight_layout(); plt.savefig(out / "bias_panels.png", dpi=110); plt.close()
print(S.round(4).to_string(index=False)); print(pd.DataFrame(strata).round(4).to_string(index=False))
print(pd.DataFrame(cov_bias).round(4).to_string(index=False)); print(pd.DataFrame(classes).round(4).to_string(index=False))
