#!/usr/bin/env python3
"""Gate 3b — frozen validation tests V1–V6 (protocol amendment v0.7; written before validation data were analysed).
Inputs: discovery tables (results/tables/discovery), validation matrix (quantified at the discovery union), validation
covariates/expression, validation networks (sa3_networks v0.4) and rewiring/hub outputs per validation cancer.
Candidate sets are read from the frozen files; the validation data never add candidates.
Outputs (--out): validation_candidates.tsv (one row per candidate × validation cancer with statistic, p, success),
validation_summary.tsv (set-level), validation_hubs.tsv.
Usage: validate.py --tables DIR --vmatrix DIR --vexpr DIR --vnet DIR --vrew DIR --vexcl TSV --out DIR
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--tables", required=True); ap.add_argument("--vmatrix", required=True); ap.add_argument("--vexpr", required=True)
ap.add_argument("--vnet", required=True); ap.add_argument("--vrew", required=True); ap.add_argument("--vexcl", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--n_min", type=int, default=10); ap.add_argument("--min_reads", type=int, default=20)
a = ap.parse_args(); T = Path(a.tables); M = Path(a.vmatrix); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
cov = pd.read_csv(Path(a.vexpr) / "covariates.tsv", sep="\t").set_index("sample"); excl = set(pd.read_csv(a.vexcl, sep="\t")["sample"])
cpm = pd.read_parquet(Path(a.vexpr) / "log2cpm.parquet")
sites_all = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id.to_numpy(); sidx = pd.Index(sites_all)
lev_cols = pq.ParquetFile(M / "level_wide.parquet").schema.names

# frozen candidate sets
hub = pd.read_csv(T / "hub_audit.tsv", sep="\t")
S_TN = pd.read_csv(T / "pancancer_editing_tn_adjusted_shared.tsv", sep="\t").assign(set="S_TN")
S_TNu = pd.read_csv(T / "pancancer_editing_tn_unadjusted_shared.tsv", sep="\t").assign(set="S_TN_u")
R_c = pd.read_csv(T / "pancancer_rewiring_centered_shared.tsv", sep="\t").assign(set="R_c")
C_cis = pd.read_csv(T / "cis_host_coupling_shortlist.tsv", sep="\t").assign(set="C_cis")
C_all = pd.read_csv(T / "cis_host_coupling_meta_fdr05.tsv", sep="\t").assign(set="C_cis_all")
controls = pd.DataFrame({"site_id": ["chrX:154351582:-:T>C", "chr8:102829408:-:T>C"], "gene_name": ["FLNA", "AZIN1"], "effect_re": [-0.533, 0.459], "set": ["control_adj", "control_unadj"]})


def residualize(Y, X):
    R = np.full_like(Y, np.nan, dtype=np.float32)
    for j in range(Y.shape[1]):
        m = ~np.isnan(Y[:, j])
        if m.sum() < X.shape[1] + 3:
            continue
        beta, *_ = np.linalg.lstsq(X[m], Y[m, j], rcond=None); R[m, j] = Y[m, j] - X[m] @ beta
    return R


rows = []
for c in sorted(cov.cancer_type.unique()):
    cv = cov[(cov.cancer_type == c) & cov.tumor_normal.isin(["tumor", "normal"]) & ~cov.index.isin(excl) & cov.index.isin(lev_cols)]
    pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
    pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
    P = len(pairs)
    if P < a.n_min:
        print(c, "pairs", P, "< n_min — V2/V5 not testable", flush=True)
    T_s = [t for t, n in pairs]; N_s = [n for t, n in pairs]; smp = T_s + N_s
    # ---- V1/V2/V2u on S_TN, S_TN_u, controls ----
    cand = pd.concat([S_TN[["site_id", "gene_name", "effect_re", "set"]], S_TNu[["site_id", "gene_name", "effect_re", "set"]], controls]).drop_duplicates("site_id", keep="first")
    idx = sidx.get_indexer(cand.site_id); okc = idx >= 0; cand = cand[okc]; idx = idx[okc]
    lev = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]; er = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas().to_numpy()[idx]
    L = np.where(er >= a.min_reads, lev, np.nan); y = np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02)).astype(np.float32)
    cvs = cv.loc[smp]; X = np.column_stack([np.ones(len(smp)), cvs.AEI_pct, cvs.ADAR_log2cpm, cvs.log10_pairs]).astype(float)
    R = residualize(y.T, X).T if P >= a.n_min else np.full_like(y, np.nan)
    for k, r in enumerate(cand.itertuples()):
        for name, Y in (("adjusted", R), ("unadjusted", y)):
            d = Y[k, :P] - Y[k, P:]; n = int((~np.isnan(d)).sum())
            if n < a.n_min:
                rows.append({"cancer": c, "set": r.set, "test": f"V2_{name}", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.effect_re, "n": n, "status": "not_testable"}); continue
            m = np.nanmean(d); sd = np.nanstd(d, ddof=1); t = m / (sd / np.sqrt(n)); p1 = stats.t.sf(np.sign(r.effect_re) * t, n - 1)
            rows.append({"cancer": c, "set": r.set, "test": f"V2_{name}", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.effect_re, "n": n, "val_effect": m, "val_se": sd / np.sqrt(n),
                         "same_sign": bool(np.sign(m) == np.sign(r.effect_re)), "p_one_sided": p1, "success": bool(np.sign(m) == np.sign(r.effect_re) and p1 < 0.05), "status": "tested"})
    # ---- V3 cis host coupling in the validation networks ----
    for g in ("tumor", "normal"):
        f = Path(a.vnet) / c / g / "l1_cis.tsv.gz"
        if not f.exists():
            continue
        e = pd.read_csv(f, sep="\t"); e = e[e.host_gene].set_index(["site_id", "gene_id"])
        q = json.load(open(Path(a.vnet) / c / g / "summary.json")).get("design_cols", 4)
        for cset in (C_cis, C_all):
            sub = cset[cset.group == g]
            for r in sub.itertuples():
                k = (r.site_id, r.gene_id)
                if k not in e.index:
                    rows.append({"cancer": c, "set": r.set, "test": f"V3_{g}", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.z_re, "n": 0, "status": "not_testable"}); continue
                x = e.loc[k]; n = int(x.n); df = n - q - 1
                tt = x.r * np.sqrt(df / (1 - x.r ** 2)) if abs(x.r) < 1 else np.inf; p1 = stats.t.sf(np.sign(r.z_re) * tt, max(df, 1))
                rows.append({"cancer": c, "set": r.set, "test": f"V3_{g}", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.z_re, "n": n, "val_effect": x.r, "same_sign": bool(np.sign(x.r) == np.sign(r.z_re)),
                             "p_one_sided": p1, "success": bool(np.sign(x.r) == np.sign(r.z_re) and p1 < 0.05), "status": "tested"})
    # ---- V4 hubs (same cancer) and V5 rewiring effect ----
    hd = Path(a.vrew) / c / "hub_dimensions.tsv"
    if hd.exists():
        h = pd.read_csv(hd, sep="\t").set_index("site_id"); deg = h.deg_L1 + h.deg_L2
        pct = deg.rank(pct=True)
        for r in hub[hub.cancer == c].itertuples():
            if r.site_id not in h.index or np.isnan(h.loc[r.site_id, "rewiring_z"]):
                rows.append({"cancer": c, "set": f"H_{r.classification}", "test": "V4_hub", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.rewiring_z, "n": 0, "status": "not_testable"}); continue
            z = h.loc[r.site_id, "rewiring_z"]; dp = pct[r.site_id]
            rows.append({"cancer": c, "set": f"H_{r.classification}", "test": "V4_hub", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.rewiring_z, "n": int(h.loc[r.site_id, "n_edges_tested"]),
                         "val_effect": z, "val_degree_pct": dp, "success": bool(z >= 1.64 and dp >= 0.8), "status": "tested"})
        for r in R_c.itertuples():
            if r.site_id not in h.index or np.isnan(h.loc[r.site_id, "rewiring_z"]):
                rows.append({"cancer": c, "set": "R_c", "test": "V5_rewiring", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.effect_re, "n": 0, "status": "not_testable"}); continue
            z = h.loc[r.site_id, "rewiring_z"]
            rows.append({"cancer": c, "set": "R_c", "test": "V5_rewiring", "site_id": r.site_id, "gene_name": r.gene_name, "disc_effect": r.effect_re, "n": int(h.loc[r.site_id, "n_edges_tested"]), "val_effect": z,
                         "same_sign": bool(z > 0), "success": bool(z >= 1.64), "status": "tested"})
V = pd.DataFrame(rows); V.to_csv(out / "validation_candidates.tsv", sep="\t", index=False)
summ = []
for (c, s, t), d in V.groupby(["cancer", "set", "test"]):
    tested = d[d.status == "tested"]; n_t = len(tested)
    rec = {"cancer": c, "set": s, "test": t, "n_candidates": len(d), "n_testable": n_t, "frac_testable": round(n_t / len(d), 3) if len(d) else np.nan}
    if n_t and "same_sign" in tested.columns:
        ss = int(tested.same_sign.fillna(False).sum()); rec.update({"same_sign": ss, "sign_agreement": round(ss / n_t, 3), "binomial_p": stats.binomtest(ss, n_t, 0.5, alternative="greater").pvalue})
    if n_t and "success" in tested.columns:
        rec.update({"replicated": int(tested.success.fillna(False).sum()), "replication_rate": round(float(tested.success.fillna(False).mean()), 3)})
    summ.append(rec)
S = pd.DataFrame(summ); S.to_csv(out / "validation_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(S.to_string(index=False))
