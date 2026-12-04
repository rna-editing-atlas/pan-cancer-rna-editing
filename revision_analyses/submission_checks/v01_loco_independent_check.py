#!/usr/bin/env python3
"""RNA Biology package (2026-11-22): independent re-computation of the D-040 LOCO models M6, M7 and PD6.

Written from the model specification, not by patching src/audit/estimator_sensitivity.py or the D-057 fix (q09):
  - the leave-one-chromosome-out (LOCO) Alu editing index is built with an explicit coverage mask (er > 0 and edited >= 0),
    so the matrices' "not covered" code (-1) can never enter a sum;
  - per-site OLS on the observed rows (same estimator as the specification; implementation written here);
  - the DerSimonian-Laird meta-analysis and the Benjamini-Hochberg step are re-implemented here.
For each set (discovery = discovery, validation = validation) it reports the number of sites at meta FDR < 0.05 under
  (a) the corrected index and (b) the defective index (-1 codes summed), to confirm both the corrected values and the cause.
Usage: [EDITING_DATA_ROOT=<staged copy>] v01_loco_independent_check.py <out_dir>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats

OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
import os
REPO = Path(__file__).resolve().parents[2]
D = Path(os.environ.get("EDITING_DATA_ROOT", "data"))   # a staged copy of the same inputs may be used
N_MIN, MIN_READS = 10, 20


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out


def masked_ols(Y, X, need_se=False):
    """Y: sites x n (NaN = missing); X: n x p (shared). Per site, least squares on the observed rows of X (as the model
    specification; normal equations are avoided because the defective index makes X'X extremely ill-conditioned).
    Returns coefficients (sites x p), residual variance (n - p degrees of freedom), n, and (X'X)^-1[0,0] if need_se."""
    M = ~np.isnan(Y); p = X.shape[1]; n = M.sum(1)
    B = np.full((Y.shape[0], p), np.nan); s2 = np.full(Y.shape[0], np.nan); v00 = np.full(Y.shape[0], np.nan)
    for j in np.where(n >= p + 3)[0]:
        Xm = X[M[j]]; yj = Y[j, M[j]]
        b = np.linalg.lstsq(Xm, yj, rcond=None)[0]; B[j] = b; r = yj - Xm @ b; s2[j] = r @ r / (n[j] - p)
        if need_se:
            try:
                v00[j] = np.linalg.inv(Xm.T @ Xm)[0, 0]
            except np.linalg.LinAlgError:
                pass
    return B, s2, n, v00


def dl_meta(eff, se, n):
    """eff/se/n: DataFrames sites x cancers. DerSimonian-Laird random effects; returns p and BH FDR for sites with k >= 2."""
    ok = (n >= N_MIN) & se.notna() & (se > 0) & eff.notna()
    E = eff.where(ok).to_numpy(); S = se.where(ok).to_numpy(); W = np.where(ok, 1 / S ** 2, 0.0); k = ok.sum(1).to_numpy()
    Ez = np.nan_to_num(E); sw = W.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        fe = (W * Ez).sum(1) / sw
        Q = (W * np.where(ok, (Ez - fe[:, None]) ** 2, 0)).sum(1); C = sw - (W ** 2).sum(1) / sw
        tau2 = np.nan_to_num(np.maximum(0, (Q - (k - 1)) / C))
        Wr = np.where(ok, 1 / (np.nan_to_num(S) ** 2 + tau2[:, None]), 0.0)
        re = (Wr * Ez).sum(1) / Wr.sum(1); sre = np.sqrt(1 / Wr.sum(1))
    p = 2 * stats.norm.sf(np.abs(re / sre)); keep = k >= 2
    res = pd.DataFrame({"k": k, "effect": re, "p": p}, index=eff.index)[keep]
    res["fdr"] = bh(res.p.fillna(1).to_numpy()); return res


rows = []
for SET in ("discovery", "validation"):
    M = D / f"intermediate/{SET}_cohort/matrix"; E = D / f"processed/{SET}/expression"; NET = D / f"processed/{SET}/networks"
    cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
    excl = set(pd.read_csv(REPO / f"results/qc/{SET}/exclusions.tsv", sep="\t")["sample"])
    sites = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id", "chrom"])
    rep = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "repeat_class"]).set_index("site_id").repeat_class
    alu = (rep.reindex(sites.site_id).to_numpy() == "Alu"); chrom = sites.chrom.to_numpy(); uch = sorted(pd.unique(chrom))
    samples = [s for s in pq.ParquetFile(M / "level_wide.parquet").schema.names if s in cov.index]
    # --- LOCO index, two ways
    se_ok = {c: np.zeros(len(samples)) for c in uch}; sc_ok = {c: np.zeros(len(samples)) for c in uch}
    se_bug = {c: np.zeros(len(samples)) for c in uch}; sc_bug = {c: np.zeros(len(samples)) for c in uch}
    for i in range(0, len(samples), 30):
        cols = samples[i:i + 30]
        ed = pq.read_table(M / "edited_wide.parquet", columns=cols).to_pandas().to_numpy(np.float64)
        er = pq.read_table(M / "er_wide.parquet", columns=cols).to_pandas().to_numpy(np.float64)
        good = (er > 0) & (ed >= 0)
        for c in uch:
            m = alu & (chrom == c)
            se_ok[c][i:i + 30] = np.where(good[m], ed[m], 0).sum(0); sc_ok[c][i:i + 30] = np.where(good[m], er[m], 0).sum(0)
            se_bug[c][i:i + 30] = np.nan_to_num(ed[m]).sum(0); sc_bug[c][i:i + 30] = np.nan_to_num(er[m]).sum(0)
        del ed, er
    LOCO = {}
    for tag, se_, sc_ in (("corrected", se_ok, sc_ok), ("defect_reproduced", se_bug, sc_bug)):
        te = sum(se_.values()); tc = sum(sc_.values())
        LOCO[tag] = pd.DataFrame({c: 100 * (te - se_[c]) / np.maximum(tc - sc_[c], 1) for c in uch}, index=samples)
    print(SET, "LOCO built", flush=True)
    # --- per-cancer data (same pairing and site rules as the specification)
    sidx = pd.Index(sites.site_id); CAN = {}
    for cdir in sorted(NET.iterdir()):
        c = cdir.name
        if not (cdir / "tumor/sites_used.tsv").exists() or not (cdir / "normal/sites_used.tsv").exists():
            continue
        cs = np.array(sorted(set(pd.read_csv(cdir / "tumor/sites_used.tsv", sep="\t").site_id) & set(pd.read_csv(cdir / "normal/sites_used.tsv", sep="\t").site_id)))
        cv = cov[(cov.cancer_type == c) & cov.tumor_normal.isin(["tumor", "normal"]) & ~cov.index.isin(excl) & cov.index.isin(samples)]
        pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
        pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
        if len(pairs) < N_MIN or not len(cs):
            continue
        smp = [t for t, _ in pairs] + [n for _, n in pairs]; idx = sidx.get_indexer(cs)
        L = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas().to_numpy(np.float64)[idx]
        R = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas().to_numpy(np.float64)[idx]
        L = np.where(R >= MIN_READS, L, np.nan); x = (L + 0.01) / 1.02; y = np.log(x / (1 - x))
        CAN[c] = dict(sites=cs, chrom=chrom[idx], y=y, smp=smp, P=len(pairs), cv=cv.loc[smp])
    print(SET, "cancers", len(CAN), flush=True)

    def fit(c, model, loco):
        d = CAN[c]; P = d["P"]; cv = d["cv"]; eff = np.full(len(d["sites"]), np.nan); se = eff.copy(); nn = np.zeros(len(eff))
        dummies = pd.get_dummies(cv.cohort, drop_first=True).to_numpy(float) if cv.cohort.nunique() > 1 else np.empty((len(cv), 0))
        for ch in pd.unique(d["chrom"]):
            rows_ = d["chrom"] == ch; Lc = loco.loc[d["smp"], ch].to_numpy(float); Y = d["y"][rows_]
            if model == "PD6":
                v = np.column_stack([Lc, cv.ADAR_log2cpm.to_numpy(float), cv.log10_pairs.to_numpy(float)])
                X = np.column_stack([np.ones(P), v[:P] - v[P:]]); Dy = Y[:, :P] - Y[:, P:]
                B, s2, n, v00 = masked_ols(Dy, X, need_se=True); eff[rows_] = B[:, 0]; se[rows_] = np.sqrt(s2 * v00); nn[rows_] = n
            else:
                cols = [Lc] if model == "M7" else [Lc, cv.ADAR_log2cpm.to_numpy(float), cv.log10_pairs.to_numpy(float)]
                X = np.column_stack([np.ones(2 * P)] + cols + ([dummies] if dummies.shape[1] else []))
                B, s2, n, _ = masked_ols(Y, X)
                Yr = Y - B @ X.T; Dp = Yr[:, :P] - Yr[:, P:]
                k = (~np.isnan(Dp)).sum(1)
                with np.errstate(invalid="ignore", divide="ignore"):
                    eff[rows_] = np.nanmean(Dp, 1); se[rows_] = np.nanstd(Dp, 1, ddof=1) / np.sqrt(np.maximum(k, 1))
                nn[rows_] = k
        return pd.DataFrame({"effect": eff, "se": se, "n": nn}, index=d["sites"])

    for tag, loco in LOCO.items():
        for model in ("M6", "M7", "PD6"):
            per = {c: fit(c, model, loco) for c in CAN}
            alls = sorted(set().union(*[set(p.index) for p in per.values()]))
            eff = pd.DataFrame({c: per[c].effect.reindex(alls) for c in per}); se = pd.DataFrame({c: per[c].se.reindex(alls) for c in per})
            n = pd.DataFrame({c: per[c].n.reindex(alls).fillna(0) for c in per})
            res = dl_meta(eff, se, n); k = int((res.fdr < 0.05).sum())
            rows.append({"set": SET, "index": tag, "model": model, "sites_tested": len(res), "meta_fdr05": k})
            print(rows[-1], flush=True)
            res.to_csv(OUT / f"v01_{SET}_{tag}_{model}.tsv.gz", sep="\t", compression="gzip")
T = pd.DataFrame(rows); T.to_csv(OUT / "v01_loco_independent_counts.tsv", sep="\t", index=False); print(T.to_string(index=False))
