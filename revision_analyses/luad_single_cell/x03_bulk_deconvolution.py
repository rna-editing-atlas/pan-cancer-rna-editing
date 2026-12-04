#!/usr/bin/env python3
"""D-058 X3 (plan X3 + amendment B4): single-cell-referenced composition sensitivity in the D-057 bulk cohorts.
Reference = GSE131907 (primary) or GSE308103 (replication) pseudobulk per harmonised group; NNLS on length-normalised bulk TPM.
Composition covariates -> D-057 C5-type PD replication model (validation) and C3-type partial correlations (both cohorts).
Usage: x03_bulk_deconvolution.py <ref_tag> where ref_tag in {gse131907, gse308103}"""
import sys, json, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import nnls
import statsmodels.api as sm
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
sys.path.insert(0, str(ROOT / "revision_analyses/luad_robustness"))
import qlib as q
from qlib import fu, CAND, DECM, UNIV, rep, summarise
warnings.simplefilter("ignore", RuntimeWarning)
REF = sys.argv[1] if len(sys.argv) > 1 else "gse131907"
INT = Path("data/intermediate/luad_singlecell_2026-11-20")
GROUPS = ["tumour_sample_epithelial", "AT1", "AT2", "other_nonmalignant_epithelial", "endothelial", "fibroblast_stromal", "smooth_muscle_pericyte",
          "T_cells", "B_cells", "NK_cells", "myeloid", "mast"]
PRIM = ["endothelial", "AT1", "AT2"]
# ---------------- reference profiles (group x gene CPM); built by x01b/x02 helpers -> files ref_profile_<tag>.parquet, ref_cells_<tag>.tsv
prof = pd.read_parquet(INT / f"ref_profile_{REF}.parquet")            # genes (symbol) x groups
prof = prof[[g for g in GROUPS if g in prof.columns]]
spec = {}
for g in prof.columns:
    oth = prof.drop(columns=g).max(1); r = (prof[g] + 1) / (oth + 1); ok = prof[g] >= 10
    spec[g] = r[ok].sort_values(ascending=False).head(50).index.tolist()
markers = sorted({m for v in spec.values() for m in v})
# ---------------- bulk TPM
feat = pd.read_csv(ROOT / "data/reference/gencode_v50/features.bed", sep="\t", header=None, usecols=[0, 1, 2, 3, 4])
feat = feat[feat[3].astype(str).str.startswith(("exon", "UTR", "CDS"))] if feat[3].astype(str).str.startswith(("exon", "UTR", "CDS")).any() else feat
def union_len(d):
    iv = d.sort_values(1)[[1, 2]].to_numpy(); tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None or s > ce: tot += 0 if cs is None else ce - cs; cs, ce = s, e
        else: ce = max(ce, e)
    return tot + (ce - cs)
glen = feat.groupby(4).apply(union_len)
res = {}; checks = {}
for S, setname in (("discovery", "discovery"), ("validation", "validation")):
    E = q.D / f"processed/{S}/expression"
    C = pd.read_parquet(E / "counts.parquet"); gn = pd.read_csv(E / "genes.tsv", sep="\t")
    L = glen.reindex(C.index).astype(float); ok = L.notna() & (L > 0)
    rpk = C[ok].div(L[ok] / 1e3, axis=0); tpm = rpk.div(rpk.sum(0), axis=1) * 1e6
    sym = gn.set_index("gene_id").gene_name.reindex(tpm.index)
    tpm = tpm.groupby(sym.values).sum()
    mk = [m for m in markers if m in tpm.index]; checks[f"{setname}_marker_overlap"] = len(mk) / len(markers)
    A = prof.loc[mk].to_numpy(); props, recon_r = {}, {}
    for smp in tpm.columns:
        b = tpm.loc[mk, smp].to_numpy(); w, _ = nnls(A, b); props[smp] = w / w.sum() if w.sum() > 0 else w
        recon_r[smp] = stats.spearmanr(A @ w, b)[0]
    P = pd.DataFrame(props, index=prof.columns).T; checks[f"{setname}_median_recon_spearman"] = float(np.median(list(recon_r.values())))
    res[setname] = P
# ---------------- per-patient deltas and models
PT = pd.read_csv(ROOT / "results/luad_robustness/q03_per_patient.tsv", sep="\t")
out_part, out_c5, rows_c3, coll = [], [], [], []
def prank(y, x, Z):
    R = lambda a: stats.rankdata(a)
    X = np.column_stack([np.ones(len(y))] + [R(Z[:, k]) for k in range(Z.shape[1])])
    rs = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
    return float(np.corrcoef(rs(R(y)), rs(R(x)))[0, 1])
def boot(fn, n, B=2000, seed=q.SEED):
    r = np.random.default_rng(seed); v = []
    for _ in range(B):
        i = r.integers(0, n, n)
        try: v.append(fn(i))
        except Exception: pass
    v = np.asarray(v, float); v = v[np.isfinite(v)]; return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
agree = {}
for S, setname in (("discovery", "discovery"), ("validation", "validation")):
    co = fu.Cohort(S, "LUAD", sites=list(CAND.index)); P = res[setname]
    dP = pd.DataFrame(P.loc[co.pairs.tumour].to_numpy() - P.loc[co.pairs.normal].to_numpy(), columns=P.columns, index=co.patients)
    t = PT[PT.set == setname].set_index("patient").reindex(co.patients)
    dP.assign(set=setname, mean_dlogit=t.mean_dlogit.values, d_ADARB1=t.d_ADARB1.values).to_csv(OUT / f"x03_{REF}_dprop_{setname}.tsv", sep="\t")
    # agreement with D-057 signature deltas for the same types
    for g, sig in (("endothelial", "d_endothelial"), ("AT1", "d_AT1"), ("AT2", "d_AT2"), ("fibroblast_stromal", "d_fibroblast"), ("smooth_muscle_pericyte", "d_smooth muscle/pericyte"), ("myeloid", "d_macrophage")):
        if g in dP.columns and sig in t.columns: agree[f"{setname}:{g}"] = float(stats.spearmanr(dP[g], t[sig])[0])
    y = t.mean_dlogit.to_numpy(); n = len(y); x = t.d_ADARB1.to_numpy(); Z = dP[[g for g in PRIM if g in dP.columns]].to_numpy()
    Xz = pd.DataFrame(np.column_stack([x, Z]), columns=["dADARB1"] + [f"d_{g}" for g in PRIM]); Xz = (Xz - Xz.mean()) / Xz.std(ddof=1)
    for k in Xz.columns:
        f = sm.OLS(Xz[k], sm.add_constant(Xz.drop(columns=k))).fit(); coll.append({"ref": REF, "set": setname, "variable": k, "vif": float(1 / max(1 - f.rsquared, 1e-12)),
                                                                                  "rho_with_dADARB1": float(stats.spearmanr(Xz[k], Xz["dADARB1"])[0])})
    est = prank(y, x, Z); lo, hi = boot(lambda i: prank(y[i], x[i], Z[i]), n)
    rows_c3.append({"ref": REF, "set": setname, "target": "ADARB1", "given": "+".join(f"dprop_{g}" for g in PRIM), "partial_rho": est, "ci_low": lo, "ci_high": hi, "n": n})
    for j, g in enumerate(PRIM):
        xj = Z[:, j]; est = prank(y, xj, x[:, None]); lo, hi = boot(lambda i: prank(y[i], xj[i], x[i][:, None]), n)
        rows_c3.append({"ref": REF, "set": setname, "target": f"dprop_{g}", "given": "ADARB1", "partial_rho": est, "ci_low": lo, "ci_high": hi, "n": n})
        r0 = stats.spearmanr(y, xj)[0]; lo, hi = boot(lambda i: stats.spearmanr(y[i], xj[i])[0], n)
        rows_c3.append({"ref": REF, "set": setname, "target": f"dprop_{g}", "given": "(none)", "partial_rho": r0, "ci_low": lo, "ci_high": hi, "n": n})
    if setname == "validation":
        s0 = q.cstats(co, "M0"); e0 = s0.effect.to_numpy(); se0 = s0.se.to_numpy()
        Zall = dP.to_numpy(); sd = Zall.std(0, ddof=1); sd[sd == 0] = 1; Zc = (Zall - Zall.mean(0)) / sd
        _, _, Vt = np.linalg.svd(Zc, full_matrices=False); V = Vt[:2].T; ie = list(dP.columns).index("endothelial"); V = V * np.sign(V[ie] + 1e-12)
        pcs = (Zall / sd) @ V
        prim_cov = co.cov_t[fu.COVCOLS].to_numpy(float) - co.cov_n[fu.COVCOLS].to_numpy(float)
        SPEC = {"PD primary (reference)": prim_cov, "sc-dprop endothelial+AT1+AT2": Z, "sc-dprop endothelial+AT1+AT2 + dADARB1": np.column_stack([Z, x]),
                "sc-dprop PC1+PC2 (uncentred)": pcs, "PD primary + sc-dprop endothelial+AT1+AT2": np.column_stack([prim_cov, Z])}
        for nm, dX in SPEC.items():
            s = fu.stats_pd(co.dy(), dX); s.index = co.sites; s.loc[~UNIV["PD1"], ["effect", "se", "n"]] = np.nan; rr = rep(s)
            r = s.effect.to_numpy() / e0; kk = s.se.to_numpy() / se0
            out_c5.append({"ref": REF, "model": nm, "testable_decreases": summarise(rr)["testable"], "replicated_decreases": summarise(rr)["replicated"],
                           "replicated_increases": summarise(rr, ~DECM)["replicated"], "median_retention_decreases": float(np.nanmedian(r[DECM])),
                           "median_se_ratio_decreases": float(np.nanmedian(kk[DECM])), "median_retention_increases": float(np.nanmedian(r[~DECM])),
                           "covariate_range": "; ".join(f"col{j}: {int((dX[:, j] > 0).sum())} above/{int((dX[:, j] < 0).sum())} below 0 (median {np.median(dX[:, j]):+.3f})" for j in range(dX.shape[1]))})
pd.DataFrame(out_c5).to_csv(OUT / f"x03_{REF}_C5_models.tsv", sep="\t", index=False)
pd.DataFrame(rows_c3).to_csv(OUT / f"x03_{REF}_C3_partial.tsv", sep="\t", index=False)
pd.DataFrame(coll).to_csv(OUT / f"x03_{REF}_collinearity.tsv", sep="\t", index=False)
for k, P in res.items(): P.to_csv(OUT / f"x03_{REF}_proportions_{k}.tsv", sep="\t")
checks["agreement_with_D057_signatures"] = agree; checks["markers_per_group"] = {g: len(v) for g, v in spec.items()}
json.dump(checks, open(OUT / f"x03_{REF}_checks.json", "w"), indent=1)
print(json.dumps(checks, indent=1)); print(pd.DataFrame(out_c5).to_string()); print(pd.DataFrame(rows_c3).round(3).to_string()); print(pd.DataFrame(coll).round(2).to_string())
