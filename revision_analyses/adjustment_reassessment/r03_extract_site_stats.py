#!/usr/bin/env python3
"""Step 3: per-sample extraction at the 7,319 candidate sites (discovery + validation matrices) and per-site, per-cancer
descriptive statistics on the same tumour/normal pairs as the audit models (estimator_sensitivity.py):
measurability, coverage, tumour/normal editing fraction, within-patient differences, level distribution, within-patient
tumour–normal correlation, coverage coupling, and associations of Δediting with ΔAEI/ΔADAR1/ΔADARB1/Δimmune/Δstromal.
Cancers are restricted per site to those where the frozen audit tested the site (per_cancer_effects n present)."""
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats
ROOT = Path(__file__).resolve().parents[2]; D = Path("data")
OUT = ROOT / "results/adjustment_reassessment"; NL = D / "processed/reassessment_2026-11-18"; NL.mkdir(parents=True, exist_ok=True)
SITES = pd.read_csv(OUT / "r02_all_candidate_sites.tsv", sep="\t").site_id.tolist()
SIG = {"IMM": "PTPRC CD2 CD3D CD3E CD3G CD8A CD19 MS4A1 CD79A LCK ITGAL IL2RG CCL5 GZMB NKG7".split(),
       "STRO": "COL1A1 COL1A2 COL3A1 DCN LUM FAP PDGFRB ACTA2 SPARC THY1 FN1 POSTN COL5A1 COL6A3 MMP2".split()}
M0 = "M0_unadjusted"
logit = lambda L: np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02))

def fisher_pool(rs, ns):
    rs, ns = np.asarray(rs, float), np.asarray(ns, float); k = ~np.isnan(rs) & (ns > 3)
    if not k.any(): return np.nan, np.nan
    w = ns[k] - 3; z = (np.arctanh(np.clip(rs[k], -0.999, 0.999)) * w).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    return float(np.tanh(z)), float(2 * stats.norm.sf(abs(z / se)))

for SET in ("discovery", "validation"):
    M = D / f"intermediate/{SET}_cohort/matrix"; E = D / f"processed/{SET}/expression"
    cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
    excl = set(pd.read_csv(ROOT / f"results/qc/{SET}/exclusions.tsv", sep="\t")["sample"])
    PC = pd.read_csv(ROOT / f"results/tables/audit/per_cancer_effects_{SET}.tsv.gz", sep="\t", index_col=0)
    idx = pd.Index(pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id); rows = idx.get_indexer(SITES); assert (rows >= 0).all()
    pf = {k: pq.ParquetFile(M / f"{k}_wide.parquet") for k in ("level", "er", "edited")}
    samples = [s for s in pf["level"].schema.names if s in cov.index]
    L, R = [], []
    for i in range(0, len(samples), 60):
        b = samples[i:i + 60]
        L.append(pf["level"].read(columns=b).to_pandas().iloc[rows].set_axis(SITES).astype("float32"))
        R.append(pf["er"].read(columns=b).to_pandas().iloc[rows].set_axis(SITES).astype("float32"))
    L = pd.concat(L, axis=1); R = pd.concat(R, axis=1)
    L.to_parquet(NL / f"{SET}_level.parquet"); R.to_parquet(NL / f"{SET}_cov.parquet")
    cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t"); sym = genes.drop_duplicates("gene_name").set_index("gene_name").gene_id
    cancers = sorted({k.split("__")[1] for k in PC.columns if k.startswith(M0)})
    recs, pairs_out = [], []
    for c in cancers:
        cv = cov[(cov.cancer_type == c) & cov.tumor_normal.isin(["tumor", "normal"]) & ~cov.index.isin(excl) & cov.index.isin(samples)]
        pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
        pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
        if len(pairs) < 10: continue
        T = [t for t, n in pairs]; N = [n for t, n in pairs]; P = len(pairs)
        pairs_out += [{"set": SET, "cancer": c, "patient": cov.loc[t, "patient_id"], "tumour": t, "normal": n} for t, n in pairs]
        ids = {k: [sym[x] for x in g if x in sym.index] for k, g in SIG.items()}
        sc = {}
        for k, g in ids.items():
            X = cpm.loc[g, T + N]; Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0); sc[k] = Z.mean(0)
        dX = {"AEI": cv.loc[T, "AEI_pct"].to_numpy() - cv.loc[N, "AEI_pct"].to_numpy(),
              "ADAR1": cv.loc[T, "ADAR_log2cpm"].to_numpy() - cv.loc[N, "ADAR_log2cpm"].to_numpy(),
              "ADARB1": cv.loc[T, "ADARB1_log2cpm"].to_numpy() - cv.loc[N, "ADARB1_log2cpm"].to_numpy(),
              "IMM": sc["IMM"][T].to_numpy() - sc["IMM"][N].to_numpy(), "STRO": sc["STRO"][T].to_numpy() - sc["STRO"][N].to_numpy(),
              "depth": cv.loc[T, "log10_pairs"].to_numpy() - cv.loc[N, "log10_pairs"].to_numpy()}
        tested = PC[f"{M0}__{c}__n"].reindex(SITES).notna().to_numpy()
        lt, ln_ = L[T].to_numpy(), L[N].to_numpy(); rt, rn = R[T].to_numpy(), R[N].to_numpy()
        mt, mn = rt >= 20, rn >= 20; both = mt & mn
        et = np.where(both, lt, np.nan); en = np.where(both, ln_, np.nan); de = et - en
        dy = logit(et) - logit(en)
        for j, s in enumerate(SITES):
            if not tested[j]: continue
            k = both[j]; n = int(k.sum())
            r = {"set": SET, "site_id": s, "cancer": c, "pairs_available": P, "pairs_measurable": n,
                 "frac_tumour_libs_measurable": mt[j].mean(), "frac_normal_libs_measurable": mn[j].mean(),
                 "median_cov_tumour": float(np.median(rt[j][mt[j]])) if mt[j].any() else np.nan,
                 "median_cov_normal": float(np.median(rn[j][mn[j]])) if mn[j].any() else np.nan}
            if n >= 3:
                r.update({"mean_level_tumour": np.nanmean(et[j]), "mean_level_normal": np.nanmean(en[j]), "mean_dfrac": np.nanmean(de[j]),
                          "median_dfrac": np.nanmedian(de[j]), "frac_pairs_tumour_higher": float((de[j][k] > 0).mean())})
            if n >= 10:
                r["tn_pearson_r_cancer"] = np.corrcoef(et[j][k], en[j][k])[0, 1] if np.nanstd(et[j][k]) > 0 and np.nanstd(en[j][k]) > 0 else np.nan
                for nm, v in dX.items():
                    m2 = k & ~np.isnan(v)
                    r[f"rho_dy_d{nm}"] = stats.spearmanr(dy[j][m2], v[m2])[0] if m2.sum() >= 10 and np.nanstd(dy[j][m2]) > 0 else np.nan
                for g, lv, rv, mm in (("tumour", lt[j], rt[j], mt[j]), ("normal", ln_[j], rn[j], mn[j])):
                    r[f"rho_level_logcov_{g}"] = stats.spearmanr(lv[mm], np.log10(rv[mm]))[0] if mm.sum() >= 10 and np.nanstd(lv[mm]) > 0 else np.nan
            recs.append(r)
    S = pd.DataFrame(recs); S.to_csv(OUT / f"r03_site_cancer_stats_{SET}.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(pairs_out).to_csv(OUT / f"r03_pairs_{SET}.tsv", sep="\t", index=False)
    # site-level (pooled over cancers) descriptive summaries
    Lm = L.where(R >= 20); keep = [s for s in samples if s not in excl and cov.loc[s, "tumor_normal"] in ("tumor", "normal")]
    Lm = Lm[keep]
    g = cov.loc[keep, "tumor_normal"]; pat = cov.loc[keep, "patient_id"]
    Tm = Lm.loc[:, g[g == "tumor"].index].T.groupby(pat[g == "tumor"].values).mean().T
    Nm = Lm.loc[:, g[g == "normal"].index].T.groupby(pat[g == "normal"].values).mean().T
    cm = Tm.columns.intersection(Nm.columns); Tm, Nm = Tm[cm], Nm[cm]
    out = []
    for s in SITES:
        x = Lm.loc[s].dropna(); a_, b_ = Tm.loc[s], Nm.loc[s]; m = a_.notna() & b_.notna()
        rr = np.corrcoef(a_[m], b_[m])[0, 1] if m.sum() >= 10 and a_[m].std() > 0 and b_[m].std() > 0 else np.nan
        sc_ = S[S.site_id == s] if False else None
        out.append({"site_id": s, "n_measurable_libs": len(x), "median_level_all": x.median() if len(x) else np.nan,
                    "frac_libs_ge_0.90": (x >= 0.9).mean() if len(x) else np.nan, "frac_libs_0.35_0.65": x.between(0.35, 0.65).mean() if len(x) else np.nan,
                    "tn_pearson_r_pooled": rr, "tn_pairs_pooled": int(m.sum())})
    pd.DataFrame(out).to_csv(OUT / f"r03_site_level_dist_{SET}.tsv.gz", sep="\t", index=False, compression="gzip")
    print(SET, "done", len(S), flush=True)
