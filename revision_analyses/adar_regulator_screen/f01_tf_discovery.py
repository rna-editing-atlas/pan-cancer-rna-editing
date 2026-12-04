#!/usr/bin/env python3
"""D-059 Phase 2 discovery (plan: D1, D1-s1, D1-s2, D2) in TCGA-LUAD. No editing data are used."""
import numpy as np, pandas as pd
import flib as f

t0 = f.now(); log = f.Log("f01")
C, L, lib = f.load_tcga_luad()
cols = pd.Index(L.columns)
typ = cols.str[13:15]
tum = [c for c in cols if c[13:16] == "01A"]
# one tumour aliquot per patient (first in sorted order)
tum = sorted(tum); seen = set(); T = []
for c in tum:
    if c[:12] not in seen:
        seen.add(c[:12]); T.append(c)
N = [c for c in cols if c[13:15] == "11"]
log("samples", {"tumour_01A_one_per_patient": len(T), "normal_11": len(N)})

# covariates
pur = pd.read_csv(f.EXT / "tcga_pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
pur = pur.dropna(subset=["purity"]).drop_duplicates("array").set_index("array").purity
cl = pd.read_csv(f.EXT / "xena_gdc/TCGA-LUAD.clinical.tsv.gz", sep="\t", index_col=0, low_memory=False)
cov = pd.DataFrame(index=T)
cov["purity"] = [pur.get(s[:15], np.nan) for s in T]
cov["sex"] = [1.0 if cl.loc[s, "gender.demographic"] == "male" else (0.0 if cl.loc[s, "gender.demographic"] == "female" else np.nan) if s in cl.index else np.nan for s in T]
cov["age"] = [pd.to_numeric(cl.loc[s, "age_at_index.demographic"], errors="coerce") if s in cl.index else np.nan for s in T]
cov["log10_lib"] = np.log10(lib[T].to_numpy())
S = f.signature_scores(L, T)
cov = cov.join(S)
cc = cov.dropna().index.tolist()
log("complete_cases", {"n": len(cc), "missing_purity": int(cov.purity.isna().sum()), "missing_age": int(cov.age.isna().sum()), "missing_sex": int(cov.sex.isna().sum())})

# expressed universe
cpm = np.power(2.0, L[T]) - 1
expressed = (cpm >= 1).mean(1) >= 0.20
TF = [t for t in f.tf_universe() if t in L.index and expressed.get(t, False)]
targets = [g for g in f.TARGETS if g in L.index]
tinfo = {g: {"in_matrix": g in L.index, "frac_tumours_cpm_ge1": float((cpm.loc[g] >= 1).mean()) if g in L.index else None,
             "median_cpm": float(cpm.loc[g].median()) if g in L.index else None} for g in f.TARGETS}
log("targets", tinfo)
screened = [g for g in targets if expressed.get(g, False)]
log("universe", {"TFs_listed": len(f.tf_universe()), "TFs_expressed": len(TF), "targets_screened": screened})

# amendment C1: expression PCs (hidden factors)
EG = expressed[expressed].index
M = L.loc[EG, cc].to_numpy(float); M = (M - M.mean(1, keepdims=True)) / np.where(M.std(1, keepdims=True) > 0, M.std(1, keepdims=True), 1)
U, s_, Vt = np.linalg.svd(M, full_matrices=False)
PCS = Vt[:20].T * s_[:20]; varexp = (s_ ** 2 / (s_ ** 2).sum())[:20]
log("expression_PCs", {"genes": int(len(EG)), "var_explained_first10": [round(float(v), 4) for v in varexp[:10]]})
pcdf = pd.DataFrame(PCS, index=cc, columns=[f"ePC{i + 1}" for i in range(20)])
pcdf.to_csv(f.OUT / "f01_tcga_expression_pcs.tsv", sep="\t")
base = cov.loc[cc, ["purity"] + list(f.SIG) + ["log10_lib", "sex", "age"]].to_numpy(float)
Zk = {K: (np.column_stack([base, PCS[:, :K]]) if K else base) for K in (0, 5, 10, 20)}
Zpur = cov.loc[cc, ["purity", "log10_lib", "sex", "age"]].to_numpy(float)
KP = 10
rows = []
for g in screened:
    y = L.loc[g, cc].to_numpy(float)
    for t in TF:
        if t == g:
            continue
        x = L.loc[t, cc].to_numpy(float)
        r = dict(target=g, tf=t)
        for K in (0, 5, 10, 20):
            b, se, p, n = f.ols_hc3(y, x, Zk[K]); r[f"beta_K{K}"] = b; r[f"se_K{K}"] = se; r[f"p_K{K}"] = p
        r["n"] = n
        r["prho"], r["prho_p"] = f.partial_spearman(y, x, Zk[KP])
        r["beta_nocomp_K0"], _, r["p_nocomp_K0"], _ = f.ols_hc3(y, x, Zpur)
        rows.append(r)
R = pd.DataFrame(rows)
for K in (0, 5, 10, 20):
    R[f"fdr_K{K}"] = np.nan
    for g in screened:
        m = R.target == g; R.loc[m, f"fdr_K{K}"] = f.bh(R.loc[m, f"p_K{K}"])
    R[f"cand_K{K}"] = (R[f"fdr_K{K}"] < 0.05) & (R[f"beta_K{K}"].abs() >= 0.10)
R["beta"], R["se"], R["p"], R["fdr"], R["candidate"] = R.beta_K10, R.se_K10, R.p_K10, R.fdr_K10, R.cand_K10
R["p_nocomp"] = R.p_nocomp_K0; R["beta_nocomp"] = R.beta_nocomp_K0
log("X_candidates_by_K", {g: {K: int(((R.target == g) & R[f"cand_K{K}"]).sum()) for K in (0, 5, 10, 20)} for g in screened})

# D2: tumour-normal direction, TCGA pairs
pairs = [(c, next((t for t in T if t[:12] == c[:12]), None)) for c in N]
pairs = [(n_, t_) for n_, t_ in pairs if t_ is not None]
pairs = list({n_[:12]: (n_, t_) for n_, t_ in pairs}.values())
from scipy import stats
d2 = []
for t in TF + screened:
    a = L.loc[t, [p[1] for p in pairs]].to_numpy(float) - L.loc[t, [p[0] for p in pairs]].to_numpy(float)
    try:
        w = stats.wilcoxon(a).pvalue
    except ValueError:
        w = np.nan
    d2.append(dict(gene=t, pairs=len(pairs), median_log2fc=float(np.median(a)), frac_lower=float((a < 0).mean()), p=float(w)))
D2 = pd.DataFrame(d2).drop_duplicates("gene"); D2["fdr"] = f.bh(D2.p)
log("D2_pairs", len(pairs))
log("D2_targets", D2[D2.gene.isin(f.TARGETS)].round(4).to_dict("records"))

R = R.merge(D2.rename(columns={"gene": "tf", "median_log2fc": "tf_TN_log2fc", "frac_lower": "tf_frac_lower", "p": "tf_TN_p", "fdr": "tf_TN_fdr"})[["tf", "tf_TN_log2fc", "tf_frac_lower", "tf_TN_p", "tf_TN_fdr"]], on="tf", how="left")
R.to_csv(f.OUT / "f01_D1_discovery_tcga.tsv.gz", sep="\t", index=False, compression="gzip")
D2.to_csv(f.OUT / "f01_D2_tumour_normal_tcga.tsv", sep="\t", index=False)
cov.to_csv(f.OUT / "f01_tcga_covariates.tsv", sep="\t")
summ = {g: {"tested": int((R.target == g).sum()), "fdr05": int(((R.target == g) & (R.fdr < 0.05)).sum()),
            "candidates": int(((R.target == g) & R.candidate).sum()),
            "candidates_pos": int(((R.target == g) & R.candidate & (R.beta > 0)).sum()),
            "candidates_K0": int(((R.target == g) & R.cand_K0).sum())} for g in screened}
log("D1_summary", summ)
for g in screened:
    top = R[(R.target == g) & R.candidate].sort_values("p").head(15)[["tf", "beta", "fdr", "prho", "beta_K0"]]
    log(f"D1_top_{g}", top.round(4).to_dict("records"))
log.save()
f.ledger("F01", "Phase 2 discovery D1 (amendment C1: K=10 expression PCs) + sensitivities, D2 (TCGA-LUAD)", "f01_tf_discovery.py", "done",
         "; ".join(f"{g}: {summ[g]['candidates']} candidates of {summ[g]['tested']}" for g in screened) + f"; n={len(cc)} tumours; {len(pairs)} T-N pairs",
         "f01_D1_discovery_tcga.tsv.gz; f01_D2_tumour_normal_tcga.tsv; f01_tcga_covariates.tsv; f01_tcga_expression_pcs.tsv", started=t0)
