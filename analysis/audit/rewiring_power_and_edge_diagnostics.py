#!/usr/bin/env python3
"""Final rewiring audit (2026-11-17, D-047). Existing outputs only; bounded diagnostics, no new permutation test.

1. Resolution: per cancer × layer, observed vs expected counts at p <= k/(B+1) for k = 1, 2, 5, 10 (uniform null);
   p-value needed for BH discovery of 1 / 10 / 100 edges; permutations needed; cost from the runtime of the original run.
2. Power (analytic): SE(Δz) = sqrt(1/(n_T - q - 1) + 1/(n_N - q - 1)) with median per-edge n and q = design columns;
   minimum detectable |Δz| at 80% power for a single-edge BH discovery (two-sided p = 0.05/E) and for p = 0.05 (one edge).
3. The 139 exploratory parametric edges (FDR < 0.05, outside KIRC): Δz with 95% CI, permutation p, distinct sites/genes,
   leave-one-patient-out stability (max |Δ shift|, sign kept, parametric p range), and covariate sensitivity (correlations
   on unadjusted logit levels and log2 CPM instead of residuals).
Outputs: results/tables/audit/rewiring_final_{resolution,power,parametric_edges}.tsv
"""
import json, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]; DD = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
RW, NW = DD / "processed/discovery/rewiring", DD / "processed/discovery/networks"; OUT = ROOT / "results/tables/audit"
CAN = ["BRCA", "HNSC", "KIRC", "LIHC", "LUAD", "STAD", "THCA"]; LAY = ["L1cis", "L1trans", "L2"]
KEY = {"L1cis": ["site_id", "gene_id"], "L1trans": ["site_id", "gene_id"], "L2": ["site_a", "site_b"]}
res, pw, sel = [], [], []
for c in CAN:
    sm = json.load(open(RW / c / "summary.json")); q = json.load(open(NW / c / "tumor/summary.json")).get("design_cols", 4)
    tot_edges = sum(sm[l]["edges_tested"] for l in LAY if l in sm)
    for l in LAY:
        e = pd.read_csv(RW / c / f"rewiring_{l}.tsv.gz", sep="\t"); E = len(e); B = 1000
        row = {"cancer": c, "layer": l, "edges": E, "pairs": sm["n_pairs"], "runtime_s_all_layers_1000perm": sm.get("runtime_s")}
        for k in (1, 2, 5, 10):
            row[f"obs_p_le_{k}/1001"] = int((e.p_perm <= k / 1001 + 1e-12).sum()); row[f"exp_p_le_{k}/1001"] = round(E * k / 1001, 1)
        for kd in (1, 10, 100):
            pneed = 0.05 * kd / E; row[f"p_needed_bh_{kd}_edges"] = pneed; row[f"perms_needed_{kd}_edges"] = math.ceil(1 / pneed - 1)
        row["cost_factor_for_10_edges"] = round(row["perms_needed_10_edges"] / B, 1)
        res.append(row)
        nT, nN = float(e.n_T.median()), float(e.n_N.median()); se = math.sqrt(1 / (nT - q - 1) + 1 / (nN - q - 1))
        z1 = stats.norm.isf(0.05 / E / 2); z05 = stats.norm.isf(0.025); zp = stats.norm.isf(0.2)
        pw.append({"cancer": c, "layer": l, "edges": E, "median_n_T": nT, "median_n_N": nN, "design_cols": q, "se_delta_z": round(se, 3),
                   "mde_delta_z_single_bh_discovery": round((z1 + zp) * se, 2), "mde_delta_z_nominal_0.05": round((z05 + zp) * se, 2),
                   "observed_abs_dz_q99": round(float(e.delta_z.abs().quantile(0.99)), 2)})
        if c == "KIRC":
            continue
        sef = np.sqrt(1 / (e.n_T - 3) + 1 / (e.n_N - 3)); pz = 2 * stats.norm.sf(np.abs(e.delta_z / sef)); fp = multipletests(pz, method="fdr_bh")[1]
        s = e[fp < 0.05].copy(); s["se"] = sef[fp < 0.05]; s["p_param"] = pz[fp < 0.05]; s["fdr_param"] = fp[fp < 0.05]; s["cancer"] = c; s["layer"] = l
        sel.append(s)
S = pd.concat(sel, ignore_index=True)
S["ci_lo"] = S.delta_z - 1.96 * S.se; S["ci_hi"] = S.delta_z + 1.96 * S.se
S["a"] = S.site_id.fillna(S.get("site_a")); S["b"] = S.gene_id.fillna(S.get("site_b"))
# leave-one-patient-out and covariate sensitivity, from residuals (adjusted) and from raw values (unadjusted)
expr = pd.read_parquet(DD / "processed/discovery/expression/log2cpm.parquet")      # genes x samples or samples x genes
cov = pd.read_csv(DD / "processed/discovery/expression/covariates.tsv", sep="\t").set_index("sample")
import pyarrow.parquet as pq
MX = DD / "intermediate/discovery_cohort/matrix"; sites_all = pd.read_csv(MX / "sites.tsv", sep="\t", usecols=["site_id"]).site_id
need_sites = sorted(set(S.a) | set(S.b[S.layer == "L2"])); ridx = pd.Index(sites_all).get_indexer(need_sites)
pfl = pq.ParquetFile(MX / "level_wide.parquet"); pfe = pq.ParquetFile(MX / "er_wide.parquet")
smp = [x for x in pfl.schema.names if x in cov.index]
LV = pd.concat([pfl.read(columns=smp[i:i + 60]).to_pandas().iloc[ridx] for i in range(0, len(smp), 60)], axis=1); LV.index = need_sites
ER = pd.concat([pfe.read(columns=smp[i:i + 60]).to_pandas().iloc[ridx] for i in range(0, len(smp), 60)], axis=1); ER.index = need_sites
Y = np.log((LV + 0.01) / 1.02 / (1 - (LV + 0.01) / 1.02)).where(ER >= 20)
if expr.shape[0] < expr.shape[1] and set(expr.index) & set(cov.index):
    expr = expr.T
def corr(a, b):
    m = a.notna() & b.notna()
    return (np.corrcoef(a[m], b[m])[0, 1], int(m.sum())) if m.sum() >= 10 and a[m].std() > 0 and b[m].std() > 0 else (np.nan, int(m.sum()))
rows = []
for c, g in S.groupby("cancer"):
    RT = pd.read_parquet(NW / c / "tumor/residuals.parquet"); RN = pd.read_parquet(NW / c / "normal/residuals.parquet")
    ET = pd.read_parquet(NW / c / "tumor/expr_residuals.parquet"); EN = pd.read_parquet(NW / c / "normal/expr_residuals.parquet")
    pt = cov.loc[RT.index, "patient_id"]; pn = cov.loc[RN.index, "patient_id"]
    for _, x in g.iterrows():
        a, b, l = x.a, x.b, x.layer
        BT = (ET if l != "L2" else RT); BN = (EN if l != "L2" else RN)
        if a not in RT.columns or b not in BT.columns:
            rows.append({}); continue
        dz = []
        for p in sorted(set(pt) & set(pn)):
            kt, kn = pt.index[pt != p], pn.index[pn != p]
            rt, nt = corr(RT.loc[kt, a], BT.loc[kt, b]); rn, nn = corr(RN.loc[kn, a], BN.loc[kn, b])
            if np.isfinite(rt) and np.isfinite(rn):
                z = np.arctanh(np.clip(rt, -.999, .999)) - np.arctanh(np.clip(rn, -.999, .999))
                dz.append((z, 2 * stats.norm.sf(abs(z) / math.sqrt(1 / (nt - 3) + 1 / (nn - 3)))))
        dz = np.array(dz)
        # unadjusted: raw logit level and log2 CPM in the same tumour / normal samples
        tsm, nsm = list(RT.index), list(RN.index)
        ua = Y.loc[a]; ub = (expr[b] if l != "L2" else Y.loc[b]) if (l == "L2" or b in expr.columns) else None
        if ub is not None:
            rut, _ = corr(ua.reindex(tsm), ub.reindex(tsm)); run, _ = corr(ua.reindex(nsm), ub.reindex(nsm))
            dz_un = np.arctanh(np.clip(rut, -.999, .999)) - np.arctanh(np.clip(run, -.999, .999))
        else:
            dz_un = np.nan
        rows.append({"loo_max_abs_shift": float(np.max(np.abs(dz[:, 0] - x.delta_z))) if len(dz) else np.nan,
                     "loo_sign_kept_all": bool(np.all(np.sign(dz[:, 0]) == np.sign(x.delta_z))) if len(dz) else np.nan,
                     "loo_max_p_param": float(dz[:, 1].max()) if len(dz) else np.nan, "loo_frac_p_lt_1e-4": float((dz[:, 1] < 1e-4).mean()) if len(dz) else np.nan,
                     "delta_z_unadjusted": dz_un})
    print(c, "done", flush=True)
S = pd.concat([S.reset_index(drop=True), pd.DataFrame(rows, index=S.index)], axis=1)
S["unadjusted_same_sign"] = np.sign(S.delta_z_unadjusted) == np.sign(S.delta_z)
pd.DataFrame(res).to_csv(OUT / "rewiring_final_resolution.tsv", sep="\t", index=False)
pd.DataFrame(pw).to_csv(OUT / "rewiring_final_power.tsv", sep="\t", index=False)
cols = ["cancer", "layer", "a", "b", "n_T", "n_N", "r_T", "r_N", "delta_z", "ci_lo", "ci_hi", "p_perm", "p_param", "fdr_param",
        "loo_max_abs_shift", "loo_sign_kept_all", "loo_max_p_param", "loo_frac_p_lt_1e-4", "delta_z_unadjusted", "unadjusted_same_sign"]
S[cols].to_csv(OUT / "rewiring_final_parametric_edges.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(pd.DataFrame(res)[["cancer", "layer", "edges", "obs_p_le_1/1001", "exp_p_le_1/1001", "obs_p_le_10/1001", "exp_p_le_10/1001", "perms_needed_10_edges", "cost_factor_for_10_edges", "runtime_s_all_layers_1000perm"]].to_string(index=False))
print(pd.DataFrame(pw).to_string(index=False))
print(f"\n139 edges: {len(S)}; distinct first endpoints (sites) {S.a.nunique()}; distinct partners {S.b.nunique()}")
print("top sites:", S.a.value_counts().head(5).to_dict()); print("top partners:", S.b.value_counts().head(5).to_dict())
print("per cancer-layer:", S.groupby(['cancer', 'layer']).size().to_dict())
print("p_perm of the 139: at floor", int((S.p_perm <= 1 / 1001 + 1e-12).sum()), "; median", S.p_perm.median())
print("|Δz| median %.2f; CI half-width median %.2f; min n_T %d n_N %d" % (S.delta_z.abs().median(), (1.96 * S.se).median(), S.n_T.min(), S.n_N.min()))
print("LOO: sign kept in all %d/%d; max-p across LOO < 0.05 in %d; median max shift %.2f" % (int(S.loo_sign_kept_all.sum()), int(S.loo_sign_kept_all.notna().sum()), int((S.loo_max_p_param < 0.05).sum()), S.loo_max_abs_shift.median()))
print("unadjusted same sign: %d/%d; median |Δz| unadjusted %.2f" % (int(S.unadjusted_same_sign.sum()), int(S.delta_z_unadjusted.notna().sum()), S.delta_z_unadjusted.abs().median()))
