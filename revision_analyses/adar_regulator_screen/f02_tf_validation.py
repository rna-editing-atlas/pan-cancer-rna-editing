#!/usr/bin/env python3
"""D-059 Phase 2 bulk validation V1 (GSE40419) and V2 (GSE87340), expression only. Plan + amendment C1."""
import numpy as np, pandas as pd
import flib as f

t0 = f.now(); log = f.Log("f02")
D1 = pd.read_csv(f.OUT / "f01_D1_discovery_tcga.tsv.gz", sep="\t")
TFS = sorted(set(D1.tf)); targets = sorted(set(D1.target))
COH = {"V1": ("discovery", "GSE40419", 5), "V2": ("validation", "GSE87340", 3)}


def pcs(M, k):
    M = (M - M.mean(1, keepdims=True)) / np.where(M.std(1, keepdims=True) > 0, M.std(1, keepdims=True), 1)
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    return Vt[:k].T * s[:k]


res = []; pairres = []; info = {}
for v, (S, gse, K) in COH.items():
    C, L, lib, cov = f.load_study(S)
    cv = cov[(cov.cohort == gse) & (~cov.qc_excluded.astype(bool))]
    T = [s for s in cv[cv.tumor_normal == "tumor"]["sample"] if s in L.columns]
    Nn = [s for s in cv[cv.tumor_normal == "normal"]["sample"] if s in L.columns]
    pid = cv.set_index("sample").patient_id
    pairs = [(n_, t_) for t_ in T for n_ in Nn if pid[t_] == pid[n_]]
    cpm = np.power(2.0, L[T]) - 1
    EG = cpm.index[(cpm >= 1).mean(1) >= 0.20]
    sig = f.signature_scores(L, T).to_numpy(float)
    cpcs = pcs(sig.T, 3)
    epcs = pcs(L.loc[EG, T].to_numpy(float), K)
    Z = np.column_stack([cpcs, epcs, np.log10(lib[T].to_numpy())])
    Z0 = np.column_stack([cpcs, np.log10(lib[T].to_numpy())])
    # paired change: uncentred composition PCs of delta signatures (D-057 A4 rule)
    tn = [p[1] for p in pairs]; nn = [p[0] for p in pairs]
    allS = f.signature_scores(L, tn + nn)
    dS = allS.loc[tn].to_numpy() - allS.loc[nn].to_numpy()
    sd = dS.std(0, ddof=0); sd[sd == 0] = 1
    Zc = (dS - dS.mean(0)) / sd; _, _, Vt = np.linalg.svd(Zc, full_matrices=False)
    dpc = (dS / sd) @ Vt[:2].T
    info[v] = {"cohort": gse, "tumours": len(T), "pairs": len(pairs), "K_expression_PCs": K, "expressed_genes": int(len(EG))}
    for g in targets:
        if g not in L.index:
            continue
        y = L.loc[g, T].to_numpy(float); dy = L.loc[g, tn].to_numpy(float) - L.loc[g, nn].to_numpy(float)
        tgt_cnt = C.loc[g, T]
        for t in TFS:
            if t not in L.index or t == g:
                continue
            x = L.loc[t, T].to_numpy(float)
            if np.std(x) == 0:
                continue
            b, se, p, n = f.ols_hc3(y, x, Z)
            b0, se0, p0, _ = f.ols_hc3(y, x, Z0)
            dx = L.loc[t, tn].to_numpy(float) - L.loc[t, nn].to_numpy(float)
            bd, sed, pd_, nd = f.ols_hc3(dy, dx, dpc) if np.std(dx) > 0 else (np.nan,) * 4
            res.append(dict(cohort=v, target=g, tf=t, beta=b, se=se, p=p, n=n, beta_noePC=b0, p_noePC=p0,
                            beta_paired=bd, p_paired=pd_, pairs=nd, target_median_count=float(np.median(tgt_cnt))))
R = pd.DataFrame(res)
log("cohorts", info)
W = R.pivot_table(index=["target", "tf"], columns="cohort", values=["beta", "se", "p", "beta_paired", "p_paired", "beta_noePC", "p_noePC"])
W.columns = [f"{a}_{b}" for a, b in W.columns]; W = W.reset_index()
m = [f.fe_meta([r.beta_V1, r.beta_V2], [r.se_V1, r.se_V2]) for r in W.itertuples()]
W["meta_beta"], W["meta_se"], W["meta_p"] = zip(*m)
W = W.merge(D1[["target", "tf", "beta", "fdr", "candidate", "beta_K0", "fdr_K0", "cand_K0"]].rename(columns={"beta": "disc_beta", "fdr": "disc_fdr", "candidate": "disc_candidate"}), on=["target", "tf"], how="left")
W["meta_q_candidates"] = np.nan
for g in targets:
    mm = (W.target == g) & W.disc_candidate.fillna(False)
    W.loc[mm, "meta_q_candidates"] = f.bh(W.loc[mm, "meta_p"])
sgn = np.sign(W.disc_beta)
W["same_sign_both"] = (np.sign(W.beta_V1) == sgn) & (np.sign(W.beta_V2) == sgn)
W["replicated"] = W.disc_candidate.fillna(False) & (W.meta_q_candidates < 0.05) & W.same_sign_both
W["paired_same_sign_both"] = (np.sign(W.beta_paired_V1) == sgn) & (np.sign(W.beta_paired_V2) == sgn)
W.to_csv(f.OUT / "f02_validation_bulk.tsv.gz", sep="\t", index=False, compression="gzip")
R.to_csv(f.OUT / "f02_validation_bulk_long.tsv.gz", sep="\t", index=False, compression="gzip")
summ = {g: {"discovery_candidates": int(((W.target == g) & W.disc_candidate.fillna(False)).sum()),
            "same_sign_both": int(((W.target == g) & W.disc_candidate.fillna(False) & W.same_sign_both).sum()),
            "replicated": int(((W.target == g) & W.replicated).sum())} for g in targets}
log("summary", summ)
for g in targets:
    log(f"replicated_{g}", W[(W.target == g) & W.replicated].sort_values("meta_p")[["tf", "disc_beta", "beta_V1", "beta_V2", "meta_q_candidates", "beta_paired_V1", "beta_paired_V2"]].round(4).to_dict("records"))
ifn = W[(W.target == "ADAR") & W.tf.isin(f.IFN_SET)][["tf", "disc_beta", "disc_fdr", "beta_K0", "fdr_K0", "beta_V1", "p_V1", "beta_V2", "p_V2", "meta_p", "replicated"]]
log("IFN_set_ADAR", ifn.round(4).to_dict("records"))
log.save()
f.ledger("F02", "Phase 2 bulk validation V1/V2 (amendment C1 models)", "f02_tf_validation.py", "done",
         "; ".join(f"{g}: {summ[g]['replicated']}/{summ[g]['discovery_candidates']} replicated" for g in targets),
         "f02_validation_bulk.tsv.gz; f02_validation_bulk_long.tsv.gz", started=t0)
