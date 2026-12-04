#!/usr/bin/env python3
"""D-063 Workstream A (plan §2): editing-expression coupling on paired T-N differences.
Gene level is the primary inference unit (discovery GSE40419; replication GSE87340, GSE140343)."""
import numpy as np, pandas as pd, scipy.stats as ss
import dlib as d

log = d.Log("a01"); t0 = d.now()
T = d.site_table()
M172 = pd.read_csv(d.OUT / "a00_matched_R172.tsv.gz", sep="\t")
need = sorted(set(T.index[T.R420]) | set(M172.bg_site))
SIG = {"endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN", "capillary endothelial": "CA4 HPGD", "AT1": "AGER RTKN2 CLIC5 EMP2", "AT2": "SFTPC SFTPA1 SFTPA2 SFTPD LAMP3",
       "fibroblast": "COL1A1 COL1A2 DCN LUM PDGFRA", "smooth muscle/pericyte": "ACTA2 MYH11 DES CNN1 RGS5", "macrophage": "CD68 CD163 MARCO C1QA C1QB",
       "lymphocyte": "PTPRC CD3E MS4A1 CD79A NKG7 GZMB", "lymphatic": "PROX1 LYVE1 CCL21", "ciliated/club": "FOXJ1 CAPS TPPP3 SCGB1A1 SCGB3A2",
       "proliferation": "MKI67 TOP2A CCNB1 BIRC5 CDK1"}                    # identical to v01 / q03 SIG
SIG = {k: s.split() for k, s in SIG.items()}
MINPAT = 15


def rank_resid(y, Z):
    ry = ss.rankdata(y)
    if Z is None or Z.shape[1] == 0: return ry - ry.mean()
    RZ = np.column_stack([np.ones(len(y))] + [ss.rankdata(z) for z in Z.T])
    b, *_ = np.linalg.lstsq(RZ, ry, rcond=None); return ry - RZ @ b


def pspear(x, y, Z=None):
    o = np.isfinite(x) & np.isfinite(y)
    if Z is not None: o &= np.isfinite(Z).all(1)
    nn = int(o.sum())
    if nn < MINPAT: return np.nan, np.nan, nn
    k = 0 if Z is None else Z.shape[1]
    rx = rank_resid(x[o], None if Z is None else Z[o]); ry = rank_resid(y[o], None if Z is None else Z[o])
    if rx.std() == 0 or ry.std() == 0: return np.nan, np.nan, nn
    r = float(np.corrcoef(rx, ry)[0, 1]); dfree = nn - 2 - k
    if dfree < 3: return r, np.nan, nn
    t = r * np.sqrt(dfree / max(1e-12, 1 - r * r)); return r, float(2 * ss.t.sf(abs(t), dfree)), nn


def bh(p):
    p = np.asarray(p, float); out = np.full(len(p), np.nan); o = np.isfinite(p)
    if o.sum(): out[o] = ss.false_discovery_control(p[o])
    return out


R = {}; G = {}
for c in d.COHORTS:
    co = d.v.CohortData(c, sites=need)
    E = d.v.COHORTS[c][1]
    cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t")
    cpm.index = genes.gene_id.str.split(".").str[0].to_numpy() if len(cpm) == len(genes) and not cpm.index.astype(str).str.startswith("ENSG").any() else cpm.index.astype(str).str.split(".").str[0]
    cpm = cpm[~cpm.index.duplicated()]
    tum, nor = list(co.pairs.tumour), list(co.pairs.normal)
    dE = pd.DataFrame(cpm[tum].to_numpy() - cpm[nor].to_numpy(), index=cpm.index)
    lvlN = pd.DataFrame(cpm[nor].to_numpy(), index=cpm.index)
    # covariates (paired differences)
    gn = genes.drop_duplicates("gene_name").set_index("gene_name").gene_id.str.split(".").str[0]
    sc = {}
    smp = tum + nor
    for k, gl in SIG.items():
        X = cpm.loc[[gn[g] for g in gl if g in gn.index and gn[g] in cpm.index], smp]
        sc[k] = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0).mean(0)
    sc = pd.DataFrame(sc)
    dd = pd.DataFrame({k: sc.loc[tum, k].to_numpy() - sc.loc[nor, k].to_numpy() for k in sc.columns})
    Zc = dd[list(SIG)].to_numpy(); Zs = (Zc - Zc.mean(0)) / Zc.std(0, ddof=1); _, _, Vt = np.linalg.svd(Zs, full_matrices=False)
    V1 = Vt[0] * np.sign(Vt[0][list(SIG).index("endothelial")]); pc1 = (Zc / Zc.std(0, ddof=1)) @ V1
    dAEI = co.cov_t.AEI_pct.to_numpy(float) - co.cov_n.AEI_pct.to_numpy(float)
    dB1 = co.cov_t.ADARB1_log2cpm.to_numpy(float) - co.cov_n.ADARB1_log2cpm.to_numpy(float)
    dDep = co.cov_t.log10_pairs.to_numpy(float) - co.cov_n.log10_pairs.to_numpy(float)
    Z1 = np.column_stack([dAEI, dB1, pc1]); Z2 = np.column_stack([Z1, dDep])
    dy = co.dy(); sidx = {s: i for i, s in enumerate(co.sites)}
    minc = np.minimum(co.ct, co.cn)
    log(f"{c}_pairs", {"pairs": len(co.pairs), "patients": int(co.pairs.patient.nunique()), "sites_loaded": len(co.sites)})

    # ---- site level (descriptive + matched set test)
    rows = []
    for s in need:
        if s not in sidx: continue
        g = T.at[s, "gene_id1"].split(".")[0]
        if g not in dE.index: continue
        x = dy[sidx[s]]; y = dE.loc[g].to_numpy()
        r0, p0, n0 = pspear(x, y)
        rows.append({"site_id": s, "gene": T.at[s, "gene"], "rho": r0, "p": p0, "n": n0,
                     "median_dexpr": float(np.nanmedian(y)), "median_dlogit": float(np.nanmedian(x))})
    SR = pd.DataFrame(rows).set_index("site_id"); R[c] = SR

    # ---- gene level, primary (R172 genes; and R420 genes as secondary)
    for setname in ("R172", "R420"):
        gl = []
        for g, sub in T[T[setname]].groupby("gene_id1"):
            ii = [sidx[s] for s in sub.index if s in sidx]; g0 = g.split(".")[0]
            if not ii or g0 not in dE.index: continue
            x = np.nanmean(dy[ii], axis=0) if len(ii) > 1 else dy[ii[0]]
            with np.errstate(all="ignore"): x = np.where(np.isfinite(dy[ii]).any(0), np.nanmean(dy[ii], axis=0), np.nan)
            y = dE.loc[g0].to_numpy()
            r0, p0, n0 = pspear(x, y); r1, p1, _ = pspear(x, y, Z1); r2, p2, _ = pspear(x, y, Z2)
            x50 = np.where((minc[ii] >= 50).any(0), np.nanmean(np.where(minc[ii] >= 50, dy[ii], np.nan), axis=0), np.nan)
            r3, p3, n3 = pspear(x50, y)
            gl.append({"gene_id": g0, "gene": sub.gene.iloc[0], "n_sites": len(ii), "n_patients": n0, "rho": r0, "p": p0,
                       "rho_s1_AEI_ADARB1_PC1": r1, "p_s1": p1, "rho_s2_plus_depth": r2, "p_s2": p2, "rho_s3_ge50reads": r3, "p_s3": p3, "n_s3": n3,
                       "median_dexpr": float(np.nanmedian(y)), "median_dediting": float(np.nanmedian(x)), "median_normal_log2cpm": float(np.nanmedian(lvlN.loc[g0]))})
        GL = pd.DataFrame(gl); GL["fdr"] = bh(GL.p); GL["fdr_s1"] = bh(GL.p_s1); GL["fdr_s3"] = bh(GL.p_s3)
        G[(c, setname)] = GL
        GL.to_csv(d.OUT / f"a01_gene_{setname}_{c}.tsv", sep="\t", index=False)
    SR.to_csv(d.OUT / f"a01_site_{c}.tsv.gz", sep="\t", compression="gzip")
    del co

# ---- summaries
for setname in ("R172", "R420"):
    disc = G[("GSE40419", setname)]
    sig = disc[disc.fdr < 0.05]
    log(f"A2_{setname}_discovery", {"genes_tested": int(disc.p.notna().sum()), "fdr_lt_0.05": len(sig),
                                    "positive": int((sig.rho > 0).sum()), "negative": int((sig.rho < 0).sum()),
                                    "median_rho": float(disc.rho.median()), "fdr_s1_lt_0.05": int((disc.fdr_s1 < 0.05).sum()),
                                    "fdr_s3_lt_0.05": int((disc.fdr_s3 < 0.05).sum())})
    rep = []
    for _, r in sig.iterrows():
        row = {"gene": r.gene, "gene_id": r.gene_id, "rho_disc": r.rho, "fdr_disc": r.fdr, "rho_s1_disc": r.rho_s1_AEI_ADARB1_PC1}
        for c in ("GSE87340", "GSE140343"):
            vt = G[(c, setname)].set_index("gene_id")
            if r.gene_id in vt.index and np.isfinite(vt.at[r.gene_id, "p"]):
                rv, pv = vt.at[r.gene_id, "rho"], vt.at[r.gene_id, "p"]
                p1 = pv / 2 if np.sign(rv) == np.sign(r.rho) else 1 - pv / 2
                row.update({f"rho_{c}": rv, f"n_{c}": vt.at[r.gene_id, "n_patients"], f"p1_{c}": p1, f"rho_s1_{c}": vt.at[r.gene_id, "rho_s1_AEI_ADARB1_PC1"]})
            else:
                row.update({f"rho_{c}": np.nan, f"n_{c}": np.nan, f"p1_{c}": np.nan, f"rho_s1_{c}": np.nan})
        rep.append(row)
    RP = pd.DataFrame(rep)
    if len(RP):
        allp = np.concatenate([RP.p1_GSE87340.to_numpy(), RP.p1_GSE140343.to_numpy()]); q = bh(allp); k = len(RP)
        RP["q_GSE87340"] = q[:k]; RP["q_GSE140343"] = q[k:]
        RP["replicated_GSE87340"] = RP.p1_GSE87340 < 0.05; RP["replicated_GSE140343"] = RP.p1_GSE140343 < 0.05
        RP["replicated_both"] = RP.replicated_GSE87340 & RP.replicated_GSE140343
    RP.to_csv(d.OUT / f"a01_replication_{setname}.tsv", sep="\t", index=False)
    log(f"A3_{setname}_replication", {"discovery_genes": len(RP),
        "rep_GSE87340": int(RP.get("replicated_GSE87340", pd.Series(dtype=bool)).sum()),
        "rep_GSE140343": int(RP.get("replicated_GSE140343", pd.Series(dtype=bool)).sum()),
        "rep_both": int(RP.get("replicated_both", pd.Series(dtype=bool)).sum()),
        "q_lt_0.05_any": int(((RP.get("q_GSE87340", pd.Series(dtype=float)) < 0.05) | (RP.get("q_GSE140343", pd.Series(dtype=float)) < 0.05)).sum()) if len(RP) else 0})
    # concordance of gene rho between cohorts
    mg = None
    for c in d.COHORTS:
        x = G[(c, setname)].set_index("gene_id")[["rho"]].rename(columns={"rho": c}); mg = x if mg is None else mg.join(x, how="outer")
    conc = {f"{a}~{b}": [float(ss.spearmanr(mg[a], mg[b], nan_policy="omit")[0]), int(mg[[a, b]].dropna().shape[0])]
            for a, b in (("GSE40419", "GSE87340"), ("GSE40419", "GSE140343"), ("GSE87340", "GSE140343"))}
    log(f"A3_{setname}_rho_concordance", conc)
    log(f"A3_{setname}_median_rho_by_cohort", {c: float(G[(c, setname)].rho.median()) for c in d.COHORTS})

# matched set tests at site level (R172 vs matched background): coupling rho and host-gene dexpr
ST = {}
for c in d.COHORTS:
    SR = R[c]
    ST[c] = {"rho": d.set_test(SR.rho, T, "R172", M172), "median_dexpr": d.set_test(SR.median_dexpr, T, "R172", M172)}
    # gene-level host dexpr: unique genes
log("A_set_tests_R172_site_level", ST)
log.save()
d.ledger("A", "P", "a01_editing_expression.py", "done",
         "; ".join(f"{s}: disc {log.d[f'A2_{s}_discovery']['fdr_lt_0.05']} genes FDR<0.05, rep87 {log.d[f'A3_{s}_replication']['rep_GSE87340']}, rep140 {log.d[f'A3_{s}_replication']['rep_GSE140343']}, both {log.d[f'A3_{s}_replication']['rep_both']}" for s in ("R172", "R420")),
         "a01_*", started=t0)
