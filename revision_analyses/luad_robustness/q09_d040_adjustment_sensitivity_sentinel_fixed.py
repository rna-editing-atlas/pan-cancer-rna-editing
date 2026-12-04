#!/usr/bin/env python3
"""D-057 COPY of src/audit/estimator_sensitivity.py with ONE change: the -1 "not covered" sentinel of edited_wide/er_wide is clipped
to 0 before the LOCO-chromosome and matrix indices are summed (the original summed -1 values; models M6, M7, PD6 affected).
Outputs go to a new directory; the original results are not modified.

Statistical audit of the global-activity adjustment (D-040).

Re-implements the pan-cancer paired tumour-normal analysis of pancancer_meta_analysis.py (pooled within-cancer covariate fit,
paired difference of residuals, DerSimonian-Laird meta, BH) with a configurable covariate set, and adds:
  1. alternative covariate models (AEI only, ADAR1 only, depth only, + ADARB1, expression only)
  2. a NON-OVERLAPPING global editing estimator: for a site on chromosome c, the pooled editing index
     sum(edited reads) / sum(coverage) over union Alu sites on all OTHER chromosomes (leave-one-chromosome-out, LOCO-chr),
     computed from the editing matrix — it shares no read with the tested site or its neighbourhood
  3. collinearity diagnostics per cancer (pairwise Spearman, VIF, R^2 of tumour status on the covariates)
  4. null calibration: within-patient sign flips of the paired differences (100 replicates)
  5. spike-in recovery: a site-specific tumour effect delta added to null-like sites; how much survives adjustment
     (attenuation factor) and how often it is detected
Run for the discovery set (discovery) and the validation set (validation).
Usage: estimator_sensitivity.py --set discovery|validation --out results/tables/audit
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser(); ap.add_argument("--set", required=True, choices=["discovery", "validation"]); ap.add_argument("--out", required=True)
ap.add_argument("--n_min", type=int, default=10); ap.add_argument("--min_reads", type=int, default=20); ap.add_argument("--seed", type=int, default=20260929)
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(a.seed)
REPO = Path("./"); D = Path("data")
M = D / f"intermediate/{a.set}_cohort/matrix"; E = D / f"processed/{a.set}/expression"; NET = D / f"processed/{a.set}/networks"
cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
excl = set(pd.read_csv(REPO / f"results/qc/{a.set}/exclusions.tsv", sep="\t")["sample"])
sites = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id", "chrom"])
ann = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "repeat_class"]).set_index("site_id")
is_alu = (ann.repeat_class.reindex(sites.site_id).to_numpy() == "Alu")
import pyarrow.parquet as pq
samples = [s for s in pq.ParquetFile(M / "level_wide.parquet").schema.names if s in cov.index]
print("set", a.set, "sites", len(sites), "samples", len(samples), flush=True)

# ---- non-overlapping global estimator: LOCO-chromosome pooled index over union Alu sites (streamed in column batches) ----
chroms = sites.chrom.to_numpy(); uch = pd.unique(chroms)
codes = pd.Categorical(chroms, categories=uch).codes; alu_codes = np.where(is_alu, codes, -1)
sum_e = np.zeros((len(uch), len(samples))); sum_c = np.zeros((len(uch), len(samples)))
for i in range(0, len(samples), 40):
    cols_ = samples[i:i + 40]
    e_ = np.clip(np.nan_to_num(pq.read_table(M / "edited_wide.parquet", columns=cols_).to_pandas().to_numpy(np.float32)), 0, None)   # D-057 fix: -1 = not covered
    c_ = np.clip(np.nan_to_num(pq.read_table(M / "er_wide.parquet", columns=cols_).to_pandas().to_numpy(np.float32)), 0, None)   # D-057 fix: -1 = not covered
    for k in range(len(uch)):
        m = alu_codes == k
        sum_e[k, i:i + 40] = e_[m].sum(0); sum_c[k, i:i + 40] = c_[m].sum(0)
    del e_, c_
tot_e = sum_e.sum(0); tot_c = sum_c.sum(0)
LOCO = pd.DataFrame({c: 100 * (tot_e - sum_e[k]) / np.maximum(tot_c - sum_c[k], 1) for k, c in enumerate(uch)}, index=samples)   # sample x chromosome, %
MIX = pd.Series(100 * tot_e / np.maximum(tot_c, 1), index=samples)   # all-chromosome matrix index
print("LOCO index built", flush=True)
sidx = pd.Index(sites.site_id)

MODELS = {
    "M0_unadjusted": None,
    "M1_primary_AEI+ADAR1+depth": ["AEI_pct", "ADAR_log2cpm", "log10_pairs"],
    "M2_AEI_only": ["AEI_pct"],
    "M3_ADAR1_only": ["ADAR_log2cpm"],
    "M4_depth_only": ["log10_pairs"],
    "M5_primary+ADARB1": ["AEI_pct", "ADAR_log2cpm", "ADARB1_log2cpm", "log10_pairs"],
    "M6_LOCOchr_index+ADAR1+depth": ["__LOCO__", "ADAR_log2cpm", "log10_pairs"],
    "M7_LOCOchr_index_only": ["__LOCO__"],
    "M8_expression_only_ADAR1+ADARB1+depth": ["ADAR_log2cpm", "ADARB1_log2cpm", "log10_pairs"],
    # PD = paired-difference regression: delta_y_j = d + beta * delta_X_j + e ; the intercept d is the tumour-normal effect at
    # zero within-patient covariate difference. Unlike the pooled-residual estimator (M1-M8), a site-specific effect is not shrunk.
    "PD1_dAEI+dADAR1+ddepth": ["PD", "AEI_pct", "ADAR_log2cpm", "log10_pairs"],
    "PD2_dAEI_only": ["PD", "AEI_pct"],
    "PD3_dADAR1_only": ["PD", "ADAR_log2cpm"],
    "PD4_ddepth_only": ["PD", "log10_pairs"],
    "PD5_dAEI+dADAR1+dADARB1+ddepth": ["PD", "AEI_pct", "ADAR_log2cpm", "ADARB1_log2cpm", "log10_pairs"],
    "PD6_dLOCOchr+dADAR1+ddepth": ["PD", "__LOCO__", "ADAR_log2cpm", "log10_pairs"],
    "PD8_dADAR1+dADARB1+ddepth": ["PD", "ADAR_log2cpm", "ADARB1_log2cpm", "log10_pairs"],
}

# ---- per-cancer data ----
CAN = {}
for cdir in sorted(NET.iterdir()):
    c = cdir.name
    if not (cdir / "tumor/sites_used.tsv").exists() or not (cdir / "normal/sites_used.tsv").exists():
        continue
    cs = np.array(sorted(set(pd.read_csv(cdir / "tumor/sites_used.tsv", sep="\t").site_id) & set(pd.read_csv(cdir / "normal/sites_used.tsv", sep="\t").site_id)))
    cv = cov[(cov.cancer_type == c) & cov.tumor_normal.isin(["tumor", "normal"]) & ~cov.index.isin(excl) & cov.index.isin(samples)]
    pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
    pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
    if len(pairs) < a.n_min or not len(cs):
        continue
    smp = [t for t, n in pairs] + [n for t, n in pairs]; idx = sidx.get_indexer(cs)
    L = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)[idx]
    R = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
    L = np.where(R >= a.min_reads, L, np.nan)
    y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02)).astype(np.float64)            # sites x samples
    CAN[c] = dict(sites=cs, chrom=chroms[idx], y=y, smp=smp, P=len(pairs), cv=cv.loc[smp])
    print(c, "pairs", len(pairs), "sites", len(cs), flush=True)


def design(c, cols, chrom=None):
    d = CAN[c]; cv_ = d["cv"]; X = [np.ones(len(d["smp"]))]
    for k in cols:
        X.append(LOCO.loc[d["smp"], chrom].to_numpy(float) if k == "__LOCO__" else cv_[k].to_numpy(float))
    X = np.column_stack(X)
    if cv_.cohort.nunique() > 1:
        X = np.column_stack([X, pd.get_dummies(cv_.cohort, drop_first=True).to_numpy(float)])
    return X


def resid_rows(Y, X):
    """Row-wise OLS residuals with missing values (pairwise-complete per site)."""
    R = np.full_like(Y, np.nan)
    for j in range(Y.shape[0]):
        m = ~np.isnan(Y[j])
        if m.sum() < X.shape[1] + 3:
            continue
        b, *_ = np.linalg.lstsq(X[m], Y[j, m], rcond=None); R[j, m] = Y[j, m] - X[m] @ b
    return R


def paired(c, cols, y=None):
    """effect, se, n per site for cancer c under a covariate set (None = unadjusted)."""
    d = CAN[c]; Y = d["y"] if y is None else y; P = d["P"]
    if cols is not None and cols[0] == "PD":
        return paired_pd(c, cols[1:], Y)
    if cols is None:
        Rr = Y
    elif "__LOCO__" in cols:
        Rr = np.full_like(Y, np.nan)
        for ch in pd.unique(d["chrom"]):
            m = d["chrom"] == ch
            Rr[m] = resid_rows(Y[m], design(c, cols, ch))
    else:
        Rr = resid_rows(Y, design(c, cols))
    Dp = Rr[:, :P] - Rr[:, P:]
    n = (~np.isnan(Dp)).sum(1)
    with np.errstate(invalid="ignore"):
        mean = np.nanmean(Dp, 1); sd = np.nanstd(Dp, 1, ddof=1)
    return pd.DataFrame({"effect": mean, "se": sd / np.sqrt(np.maximum(n, 1)), "n": n}, index=d["sites"]), Dp


def paired_pd(c, cols, Y):
    """Paired-difference regression per site: intercept (effect at delta_X = 0), its OLS standard error, n pairs."""
    d = CAN[c]; P = d["P"]; cv_ = d["cv"]; Dy = Y[:, :P] - Y[:, P:]
    eff = np.full(Y.shape[0], np.nan); se = np.full(Y.shape[0], np.nan); n = (~np.isnan(Dy)).sum(1)
    def dX(chrom):
        X = [np.ones(P)]
        for k in cols:
            v = LOCO.loc[d["smp"], chrom].to_numpy(float) if k == "__LOCO__" else cv_[k].to_numpy(float)
            X.append(v[:P] - v[P:])
        return np.column_stack(X)
    groups = pd.unique(d["chrom"]) if "__LOCO__" in cols else [None]
    for ch in groups:
        rows = np.where(d["chrom"] == ch)[0] if ch is not None else np.arange(Y.shape[0])
        X = dX(ch if ch is not None else d["chrom"][0])
        for j in rows:
            m = ~np.isnan(Dy[j])
            if m.sum() < X.shape[1] + 3:
                continue
            Xm = X[m]; b, *_ = np.linalg.lstsq(Xm, Dy[j, m], rcond=None); r = Dy[j, m] - Xm @ b
            s2 = (r @ r) / (m.sum() - X.shape[1])
            try:
                eff[j] = b[0]; se[j] = np.sqrt(s2 * np.linalg.inv(Xm.T @ Xm)[0, 0])
            except np.linalg.LinAlgError:
                pass
    Dres = np.full_like(Dy, np.nan)     # not used for PD models (no sign-flip null: the intercept is not a mean of exchangeable terms)
    return pd.DataFrame({"effect": eff, "se": se, "n": n}, index=d["sites"]), Dres


def meta(per):
    cancers = list(per); alls = sorted(set().union(*[set(p.index) for p in per.values()]))
    Ef = pd.DataFrame({c: per[c].effect.reindex(alls) for c in cancers}); S = pd.DataFrame({c: per[c].se.reindex(alls) for c in cancers})
    Np = pd.DataFrame({c: per[c].n.reindex(alls).fillna(0) for c in cancers})
    ok = (Np >= a.n_min) & S.notna() & (S > 0) & Ef.notna()
    Ef = Ef.where(ok); S = S.where(ok); W = (1 / S ** 2).fillna(0); k = ok.sum(1)
    fe = (W * Ef.fillna(0)).sum(1) / W.sum(1).replace(0, np.nan)
    Q = (W * (Ef.sub(fe, axis=0).fillna(0)) ** 2).sum(1); C = W.sum(1) - (W ** 2).sum(1) / W.sum(1).replace(0, np.nan)
    tau2 = np.maximum(0, (Q - (k - 1)) / C.replace(0, np.nan)).fillna(0)
    Wr = (1 / (S ** 2).add(tau2, axis=0)).fillna(0)
    re = (Wr * Ef.fillna(0)).sum(1) / Wr.sum(1).replace(0, np.nan); se = np.sqrt(1 / Wr.sum(1).replace(0, np.nan))
    res = pd.DataFrame({"k": k, "effect_re": re, "se_re": se, "p_re": 2 * stats.norm.sf(np.abs(re / se))}, index=alls)
    res = res[res.k >= 2].copy()
    res["fdr_re"] = multipletests(res.p_re.fillna(1), method="fdr_bh")[1]
    return res


FLNA, AZIN1 = "chrX:154351582:-:T>C", "chr8:102829408:-:T>C"
RES = {}; PER = {}; DP = {}
for name, cols in MODELS.items():
    per = {}; dp = {}
    for c in CAN:
        per[c], dp[c] = paired(c, cols)
    PER[name] = per; RES[name] = meta(per)
    if name in ("M0_unadjusted", "M1_primary_AEI+ADAR1+depth"):
        DP[name] = dp
    print(name, "tested", len(RES[name]), "FDR<0.05", int((RES[name].fdr_re < 0.05).sum()), flush=True)

prim = RES["M1_primary_AEI+ADAR1+depth"]; sig_prim = set(prim.index[prim.fdr_re < 0.05])
un = RES["M0_unadjusted"]; sig_un = set(un.index[un.fdr_re < 0.05])
rows = []
for name, r in RES.items():
    sig = set(r.index[r.fdr_re < 0.05])
    common = r.index.intersection(prim.index)
    row = {"set": a.set, "model": name, "sites_tested": len(r), "meta_fdr05": len(sig), "overlap_with_primary_sig": len(sig & sig_prim),
           "primary_sig_retained_frac": round(len(sig & sig_prim) / max(len(sig_prim), 1), 3),
           "primary_sig_same_sign_frac": round(float((np.sign(r.effect_re.reindex(list(sig_prim))) == np.sign(prim.effect_re.reindex(list(sig_prim)))).mean()), 3) if sig_prim else np.nan,
           "primary_sig_nominal_p05_frac": round(float((r.p_re.reindex(list(sig_prim)) < 0.05).mean()), 3) if sig_prim else np.nan,
           "effect_corr_with_primary_spearman": round(float(stats.spearmanr(r.effect_re.reindex(common), prim.effect_re.reindex(common), nan_policy="omit")[0]), 3),
           "median_abs_effect_unadj_sig_sites": round(float(r.effect_re.reindex(list(sig_un)).abs().median()), 3)}
    for g, s in (("FLNA", FLNA), ("AZIN1", AZIN1)):
        if s in r.index:
            row[f"{g}_effect"] = round(float(r.effect_re[s]), 3); row[f"{g}_fdr"] = float(r.fdr_re[s]); row[f"{g}_p"] = float(r.p_re[s])
    rows.append(row)
SENS = pd.DataFrame(rows); SENS.to_csv(out / f"adjustment_sensitivity_{a.set}.tsv", sep="\t", index=False)
pd.DataFrame({m: RES[m].effect_re for m in RES}).join(pd.DataFrame({m + "__fdr": RES[m].fdr_re for m in RES})).loc[sorted(sig_prim | {FLNA, AZIN1} & set(prim.index))].to_csv(
    out / f"adjustment_sensitivity_primary_sites_{a.set}.tsv", sep="\t")
RES["M0_unadjusted"][["k", "effect_re", "se_re", "p_re", "fdr_re"]].join(RES["M1_primary_AEI+ADAR1+depth"][["effect_re", "se_re", "p_re", "fdr_re"]], rsuffix="_M1").join(
    RES["M6_LOCOchr_index+ADAR1+depth"][["effect_re", "se_re", "p_re", "fdr_re"]], rsuffix="_M6").to_csv(out / f"meta_M0_M1_M6_{a.set}.tsv.gz", sep="\t", compression="gzip")

# all models: meta effect / se / p / FDR per site, and per-cancer effects for the unadjusted, primary and PD1 models
wide = pd.concat({m: RES[m][["k", "effect_re", "se_re", "p_re", "fdr_re"]] for m in RES}, axis=1)
wide.columns = [f"{m}__{c}" for m, c in wide.columns]; wide.to_csv(out / f"meta_all_models_{a.set}.tsv.gz", sep="\t", compression="gzip")
pc = pd.concat({f"{m}__{c}": PER[m][c][["effect", "se", "n"]] for m in ("M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth") for c in CAN}, axis=1)
pc.columns = [f"{k}__{c}" for k, c in pc.columns]; pc.to_csv(out / f"per_cancer_effects_{a.set}.tsv.gz", sep="\t", compression="gzip")

# ---- collinearity ----
crow = []
for c, d in CAN.items():
    cv_ = d["cv"]; P = d["P"]
    V = pd.DataFrame({"AEI": cv_.AEI_pct, "ADAR1": cv_.ADAR_log2cpm, "ADARB1": cv_.ADARB1_log2cpm, "depth": cv_.log10_pairs, "matrix_index": MIX.loc[d["smp"]]}).astype(float)
    tum = np.r_[np.ones(P), np.zeros(P)]
    rho = V.corr(method="spearman")
    def r2(yv, Xd):
        X = np.column_stack([np.ones(len(yv)), Xd]); b, *_ = np.linalg.lstsq(X, yv, rcond=None); res = yv - X @ b
        return 1 - res.var() / yv.var()
    prim_cols = ["AEI", "ADAR1", "depth"]
    vif = {k: 1 / max(1 - r2(V[k].to_numpy(), V[[x for x in prim_cols if x != k]].to_numpy()), 1e-9) for k in prim_cols}
    crow.append({"set": a.set, "cancer": c, "pairs": P, "rho_AEI_ADAR1": rho.loc["AEI", "ADAR1"], "rho_AEI_ADARB1": rho.loc["AEI", "ADARB1"], "rho_AEI_depth": rho.loc["AEI", "depth"],
                 "rho_ADAR1_ADARB1": rho.loc["ADAR1", "ADARB1"], "rho_AEI_matrix_index": rho.loc["AEI", "matrix_index"],
                 "VIF_AEI": vif["AEI"], "VIF_ADAR1": vif["ADAR1"], "VIF_depth": vif["depth"],
                 "R2_tumour_status_on_primary_covariates": r2(tum, V[prim_cols].to_numpy()), "R2_tumour_status_on_AEI": r2(tum, V[["AEI"]].to_numpy()),
                 "R2_tumour_status_on_ADAR1": r2(tum, V[["ADAR1"]].to_numpy()), "R2_tumour_status_on_depth": r2(tum, V[["depth"]].to_numpy())})
COL = pd.DataFrame(crow).round(3); COL.to_csv(out / f"collinearity_{a.set}.tsv", sep="\t", index=False)

if a.set == "discovery":
    # ---- null calibration: within-patient sign flips of the paired differences ----
    nrow = []
    for name in DP:
        counts = []
        for b in range(100):
            per = {}
            for c, Dp in DP[name].items():
                sgn = rng.choice([-1.0, 1.0], size=Dp.shape[1]); Df = Dp * sgn[None, :]
                n = (~np.isnan(Df)).sum(1)
                with np.errstate(invalid="ignore"):
                    per[c] = pd.DataFrame({"effect": np.nanmean(Df, 1), "se": np.nanstd(Df, 1, ddof=1) / np.sqrt(np.maximum(n, 1)), "n": n}, index=CAN[c]["sites"])
            counts.append(int((meta(per).fdr_re < 0.05).sum()))
        nrow.append({"model": name, "replicates": 100, "observed_fdr05": int((RES[name].fdr_re < 0.05).sum()), "null_mean_fdr05": float(np.mean(counts)),
                     "null_median": float(np.median(counts)), "null_p95": float(np.percentile(counts, 95)), "null_max": int(np.max(counts)), "frac_reps_with_any": float(np.mean(np.array(counts) > 0))})
        print("null", nrow[-1], flush=True)
    pd.DataFrame(nrow).to_csv(out / "null_calibration_discovery.tsv", sep="\t", index=False)

    # ---- observed retention per cancer: slope of adjusted on unadjusted per-cancer effects (through the origin) over the
    #      sites significant in the unadjusted meta, next to the retention expected for a purely site-specific effect (spike-in) ----
    rrow = []
    sig_list = sorted(sig_un)
    for c in CAN:
        u = PER["M0_unadjusted"][c].effect.reindex(sig_list)
        for mname in ("M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth", "M3_ADAR1_only", "M2_AEI_only"):
            v = PER[mname][c].effect.reindex(sig_list); k = u.notna() & v.notna() & (PER["M0_unadjusted"][c].n.reindex(sig_list) >= a.n_min)
            rrow.append({"cancer": c, "model": mname, "sites": int(k.sum()), "retention_slope": float((u[k] * v[k]).sum() / (u[k] ** 2).sum()),
                         "median_unadj": float(u[k].median()), "median_adj": float(v[k].median())})
    pd.DataFrame(rrow).round(4).to_csv(out / "observed_retention_discovery.tsv", sep="\t", index=False)

    # ---- spike-in recovery under the primary (pooled-residual) model and the paired-difference model ----
    nullish = un.index[(un.p_re > 0.5)]
    pick = np.random.default_rng(a.seed + 1).choice(nullish, size=min(2000, len(nullish)), replace=False)
    srow = []
    for spike_model in ("M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"):
        cols = MODELS[spike_model]; ref = RES[spike_model]
        p_thr = float(ref.p_re[ref.fdr_re < 0.05].max()) if (ref.fdr_re < 0.05).any() else np.nan
        for delta in (0.2, 0.3, 0.5):
            per = {}; att = {}
            for c, d in CAN.items():
                y2 = d["y"].copy(); m = np.isin(d["sites"], pick); y2[np.ix_(m, np.arange(d["P"]))] += delta
                pr, _ = paired(c, cols, y2); per[c] = pr
                base = PER[spike_model][c]
                att[c] = float(np.nanmedian((pr.effect[m] - base.effect[m]) / delta))
            r = meta(per).reindex(pick).dropna(subset=["p_re"]); b0 = ref.reindex(r.index)
            srow.append({"model": spike_model, "delta_logit": delta, "sites_spiked": len(r),
                         "median_added_effect_over_delta": round(float(((r.effect_re - b0.effect_re) / delta).median()), 3),
                         "median_recovered_effect": round(float(r.effect_re.median()), 3),
                         "detected_nominal_p05": round(float((r.p_re < 0.05).mean()), 3),
                         "detected_at_study_threshold": round(float((r.p_re <= p_thr).mean()), 3), "study_p_threshold": p_thr,
                         **{f"retained_{c}": round(v, 3) for c, v in att.items()}})
            print("spike", srow[-1], flush=True)
    pd.DataFrame(srow).to_csv(out / "spikein_recovery_discovery.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
print(SENS.to_string(index=False)); print(COL.to_string(index=False))
