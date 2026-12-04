#!/usr/bin/env python3
"""SA3 steps 1–2 (prespecified protocol v0.1 §1–§2): covariate-adjusted editing and the L1/L2 edge layers,
per cancer type and group (tumour / normal). No imputation: every statistic uses pairwise-complete samples.

Inputs: matrix dir (sites.tsv, samples.txt, level_wide/er_wide parquet), expression dir (log2cpm.parquet,
genes.tsv, covariates.tsv), exclusions, SA2 annotation (site→gene for cis).
Per (cancer, group):
  1. sites measurable (er >= min_reads [20, D-021]) in >= n_min samples AND edited (level >= 0.01) in >= n_min of
     them (v0.4); y = logit((e+0.01)/1.02); t-tests use df = n - q - 1 (q design columns; v0.4);
     per-site OLS on [AEI, ADAR1 log2CPM, log10 pairs] (+ cohort if >1) → residuals r (unadjusted y kept).
  2. genes expressed (CPM >= 1 in >= 20 % of samples); expression residualised on the same covariates.
     L1: masked Pearson r between site residuals and gene residuals over the site's measurable samples;
         t-test p; BH within (c,k) for cis (host gene or TSS within ±500 kb) and trans separately;
         edge: cis FDR < 0.05; trans FDR < 0.01 and |r| >= 0.2.
     L2: Spearman (rank-transformed residuals, masked Pearson) between sites measurable in >= min_frac_l2
         (0.8) of samples; edge: BH FDR < 0.05 and |rho| >= 0.3.
Outputs (--out/<cancer>/<group>/): residuals.parquet, expr_residuals.parquet, sites_used.tsv (incl. §4
  prevalence / variability), l1_cis.tsv.gz, l1_trans.tsv.gz (p < 1e-4 candidates; FDR over all tests),
  l2_coediting.tsv.gz (|rho| >= 0.3 & p < 1e-4 candidates; FDR over all tests), summary.json. Seeds: 20260929.
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--matrix", required=True); ap.add_argument("--expr", required=True); ap.add_argument("--annot", required=True)
ap.add_argument("--exclusions"); ap.add_argument("--out", required=True)
ap.add_argument("--min_reads", type=int, default=20); ap.add_argument("--n_min", type=int, default=10)
ap.add_argument("--min_frac_l2", type=float, default=0.8); ap.add_argument("--cis_window", type=int, default=500_000)
ap.add_argument("--cancers", nargs="*")
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
M = Path(a.matrix); E = Path(a.expr)
sites = pd.read_csv(M / "sites.tsv", sep="\t", dtype={"chrom": str})
samples = [l.strip() for l in open(M / "samples.txt") if l.strip()]
level = pd.read_parquet(M / "level_wide.parquet"); er = pd.read_parquet(M / "er_wide.parquet")
cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t", dtype={"chrom": str})
cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
excl = set(pd.read_csv(a.exclusions, sep="\t")["sample"]) if a.exclusions else set()
ann = pd.read_csv(a.annot, sep="\t", usecols=["site_id", "gene_id", "region", "repeat_class"], low_memory=False).set_index("site_id")
genes["tss"] = np.where(genes.strand == "+", genes.start, genes.end)


def residualize(Y, X):
    """Y: (n_obs, k) with NaN; X: (n_obs, p) design with intercept. Per-column OLS on pairwise-complete rows."""
    R = np.full_like(Y, np.nan, dtype=np.float32)
    for j in range(Y.shape[1]):
        m = ~np.isnan(Y[:, j])
        if m.sum() < X.shape[1] + 3:
            continue
        beta, *_ = np.linalg.lstsq(X[m], Y[m, j], rcond=None)
        R[m, j] = Y[m, j] - X[m] @ beta
    return R


def masked_corr(A, B):
    """A: (n, p) with NaN (sites), B: (n, q) complete (genes or sites). Returns r (p×q), n (p×q) using the
    rows where A is observed (B complete)."""
    mask = ~np.isnan(A); A0 = np.where(mask, A, 0.0)
    n = mask.sum(0).astype(np.float64)                      # p
    sA = A0.sum(0); sAA = (A0 ** 2).sum(0)
    Bm = np.nan_to_num(B)
    sB = mask.T.astype(np.float64) @ Bm                      # p×q sums of B over observed rows
    sBB = mask.T.astype(np.float64) @ (Bm ** 2)
    sAB = A0.T @ Bm
    nn = n[:, None]
    num = sAB - sA[:, None] * sB / nn
    den = np.sqrt((sAA - sA ** 2 / n)[:, None] * (sBB - sB ** 2 / nn))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = num / den
    return r, np.repeat(n[:, None], B.shape[1], 1)


def r_to_p(r, n, q):
    """t-test for a correlation between two residual vectors from OLS fits with q design columns (incl. intercept):
    df = n - q - 1 (protocol v0.4), not n - 2."""
    df = n - q - 1
    with np.errstate(invalid="ignore", divide="ignore"):
        t = r * np.sqrt(df / (1 - r ** 2))
    p = 2 * stats.t.sf(np.abs(t), np.maximum(df, 1))
    return np.where(df >= 1, p, np.nan)


def run(cancer, group, idx):
    smp = [s for s in idx if s not in excl]
    if len(smp) < a.n_min:
        return None
    od = out / cancer / group; od.mkdir(parents=True, exist_ok=True)
    L = level[smp].to_numpy(np.float32); ER = er[smp].to_numpy()
    meas = ER >= a.min_reads
    # v0.4 eligibility: measurable in >= n_min samples AND edited (level >= 0.01) in >= n_min measurable samples
    keep = (meas.sum(1) >= a.n_min) & ((meas & (L >= 0.01)).sum(1) >= a.n_min)
    L = np.where(meas, L, np.nan)[keep]; sid = sites.site_id.to_numpy()[keep]
    y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02)).astype(np.float32)   # logit
    cv = cov.loc[smp]
    X = np.column_stack([np.ones(len(smp)), cv.AEI_pct, cv.ADAR_log2cpm, cv.log10_pairs]).astype(np.float64)
    if cv.cohort.nunique() > 1:
        X = np.column_stack([X, pd.get_dummies(cv.cohort, drop_first=True).to_numpy(float)])
    q = X.shape[1]
    R = residualize(y.T, X).T                                  # sites × samples
    pd.DataFrame(R.T, index=smp, columns=sid).to_parquet(od / "residuals.parquet")
    pd.DataFrame({"site_id": sid, "n_measurable": meas[keep].sum(1), "mean_level": np.nanmean(L, 1),
                  "prevalence": np.nanmean(L >= 0.01, 1),                                   # §4: fraction of measurable samples with level >= 0.01
                  "variability": np.nanmedian(np.abs(R - np.nanmedian(R, 1, keepdims=True)), 1)}  # §4: MAD of residuals
                 ).to_csv(od / "sites_used.tsv", sep="\t", index=False)
    # genes
    G = cpm[smp]; expr = (G >= 1).mean(1) >= 0.2
    Gm = G[expr].to_numpy(np.float32).T                        # samples × genes
    Gr = residualize(Gm, X)                                    # complete → no NaN
    gid = G.index[expr].to_numpy()
    pd.DataFrame(Gr, index=smp, columns=gid).to_parquet(od / "expr_residuals.parquet")   # used by rewiring / stability (same residuals as L1)
    # L1 trans (all expressed genes) — chunked over sites
    rows = []
    for i in range(0, R.shape[0], 2000):
        r, n = masked_corr(R[i:i + 2000].T, Gr)
        p = r_to_p(r, n, q)
        ii, jj = np.where((np.abs(r) >= 0.2) & (n >= a.n_min) & (p < 1e-4))
        rows.append(pd.DataFrame({"site_id": sid[i + ii], "gene_id": gid[jj], "r": r[ii, jj], "n": n[ii, jj].astype(int), "p": p[ii, jj]}))
        # keep all p for FDR denominator
        rows[-1].attrs["ntests"] = int((n >= a.n_min).sum())
    trans = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["site_id", "gene_id", "r", "n", "p"])
    ntests = sum(df.attrs.get("ntests", 0) for df in rows)
    # BH with the full number of tests (candidates with |r|<0.2 cannot pass FDR<0.01 at these n anyway, but count them)
    if len(trans):
        trans["fdr"] = np.minimum(1, trans.p * ntests / stats.rankdata(trans.p, method="max"))
        trans["fdr"] = trans.sort_values("p").fdr[::-1].cummin()[::-1].reindex(trans.index)
    # L1 cis: host gene + genes with TSS within window (per-chromosome searchsorted; gene index by dict)
    gmeta = genes.set_index("gene_id").reindex(gid); gidx = {g: i for i, g in enumerate(gid)}
    s_chrom = sites.set_index("site_id").loc[sid]
    by_chr = {c: (np.sort(d.tss.to_numpy()), d.index.to_numpy()[np.argsort(d.tss.to_numpy())]) for c, d in gmeta.groupby("chrom")}
    cis_rows = []
    s_c = s_chrom.chrom.to_numpy(); s_p = s_chrom.pos.to_numpy()
    for k, s in enumerate(sid):
        host = set(str(ann.gene_id.get(s, "")).split(";")) if s in ann.index else set()
        cand = []
        if s_c[k] in by_chr:
            tss, gnames = by_chr[s_c[k]]
            lo, hi = np.searchsorted(tss, s_p[k] - a.cis_window), np.searchsorted(tss, s_p[k] + a.cis_window, side="right")
            cand = list(gnames[lo:hi])
        cand += [g for g in host if g in gidx]
        if not cand:
            continue
        cand = list(dict.fromkeys(cand)); jj = [gidx[g] for g in cand]
        r, n = masked_corr(R[k:k + 1].T, Gr[:, jj])
        p = r_to_p(r, n, q)
        cis_rows.append(pd.DataFrame({"site_id": s, "gene_id": cand, "r": r[0], "n": n[0].astype(int), "p": p[0], "host_gene": [g in host for g in cand]}))
    cis = pd.concat(cis_rows, ignore_index=True) if cis_rows else pd.DataFrame(columns=["site_id", "gene_id", "r", "n", "p", "host_gene"])
    cis = cis[(cis.n >= a.n_min) & cis.p.notna()]              # NaN p (zero variance) would void BH for every edge
    if len(cis):
        cis["fdr"] = multipletests(cis.p, method="fdr_bh")[1]
    # L2 co-editing among well-measured sites
    full = (meas[keep].mean(1) >= a.min_frac_l2)
    Rk = R[full]; sk = sid[full]
    l2 = pd.DataFrame(columns=["site_a", "site_b", "rho", "n", "p"])
    ntests2 = 0; parts = []
    if Rk.shape[0] >= 2:
        ranks = np.apply_along_axis(lambda v: pd.Series(v).rank().to_numpy(), 1, Rk).astype(np.float32)
        RT_ = ranks.T; RB = np.nan_to_num(RT_)
        step = 2000
        for i in range(0, Rk.shape[0], step):
            rr, nn = masked_corr(RT_[:, i:i + step], RB)
            pp = r_to_p(rr, nn, q)
            rows_i = np.arange(i, min(i + step, Rk.shape[0]))
            # keep upper triangle only (j > i)
            mask_ut = np.arange(Rk.shape[0])[None, :] > rows_i[:, None]
            valid = mask_ut & (nn >= a.n_min)
            ntests2 += int(valid.sum())
            sel = valid & (np.abs(rr) >= 0.3) & (pp < 1e-4)
            ia, jb = np.where(sel)
            parts.append(pd.DataFrame({"site_a": sk[rows_i[ia]], "site_b": sk[jb], "rho": rr[ia, jb], "n": nn[ia, jb].astype(int), "p": pp[ia, jb]}))
        l2 = pd.concat(parts, ignore_index=True) if parts else l2
        if len(l2):
            order = np.argsort(l2.p.to_numpy()); ranksp = np.empty(len(l2)); ranksp[order] = np.arange(1, len(l2) + 1)
            l2["fdr"] = np.minimum(1, l2.p * ntests2 / ranksp)
    cis.to_csv(od / "l1_cis.tsv.gz", sep="\t", index=False, compression="gzip")
    trans.to_csv(od / "l1_trans.tsv.gz", sep="\t", index=False, compression="gzip")
    l2.to_csv(od / "l2_coediting.tsv.gz", sep="\t", index=False, compression="gzip")
    summ = {"cancer": cancer, "group": group, "n_samples": len(smp), "sites_used": int(keep.sum()), "design_cols": int(q), "genes_expressed": int(expr.sum()),
            "cis_tests": int(len(cis)), "cis_edges_fdr05": int((cis.fdr < 0.05).sum()) if len(cis) else 0,
            "trans_tests": ntests, "trans_edges": int(((trans.fdr < 0.01) & (trans.r.abs() >= 0.2)).sum()) if len(trans) else 0,
            "l2_sites": int(full.sum()), "l2_edges": int(((l2.fdr < 0.05) & (l2.rho.abs() >= 0.3)).sum()) if len(l2) else 0}
    json.dump(summ, open(od / "summary.json", "w"), indent=1); print(summ, flush=True)
    return summ


res = []
for (cancer, group), d in cov.reset_index().groupby(["cancer_type", "tumor_normal"]):
    if group not in ("tumor", "normal") or (a.cancers and cancer not in a.cancers):
        continue
    r = run(cancer, group, [s for s in d["sample"] if s in level.columns])
    if r:
        res.append(r)
pd.DataFrame(res).to_csv(out / "summary.tsv", sep="\t", index=False)
