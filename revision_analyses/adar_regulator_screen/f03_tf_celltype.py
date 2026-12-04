#!/usr/bin/env python3
"""D-059 Phase 2 cell-type validation V3 (GSE308103) and V4 (GSE131907) of discovery candidates + IFN set,
and amendment C2 exploratory within-cell-type ADARB1 screen (X2). Patient/sample-level pseudobulk only."""
import numpy as np, pandas as pd
from scipy import stats
import flib as f

t0 = f.now(); log = f.Log("f03")
W = pd.read_csv(f.OUT / "f02_validation_bulk.tsv.gz", sep="\t")
cand = W[W.disc_candidate.fillna(False) | ((W.target == "ADAR") & W.tf.isin(f.IFN_SET))][["target", "tf", "disc_beta", "replicated"]]
TFALL = set(f.tf_universe())


def prep_308103():
    PB = pd.read_parquet(f.SC / "gse308103_pseudobulk.parquet")
    nu = pd.read_csv(f.SC / "gse308103_nuclei.tsv.gz", sep="\t")
    nu = nu[nu.qc]
    ncell = nu.groupby(["patient", "tissue", "type"]).size()
    meta = pd.DataFrame([c.split("|") for c in PB.columns], columns=["patient", "tissue", "type"], index=PB.columns)
    meta["cells"] = [ncell.get((a, b, c), 0) for a, b, c in meta[["patient", "tissue", "type"]].itertuples(index=False)]
    meta["status"] = (meta.tissue != "Normal").astype(int)
    return PB, meta


def prep_131907():
    import sys
    sys.path.insert(0, str(f.ROOT / "revision_analyses/luad_single_cell"))
    PB = pd.read_parquet(f.SC / "gse131907/gse131907_lung_pseudobulk_umi.parquet")
    pc = pd.read_csv(f.SC / "gse131907/gse131907_percell_adar.tsv.gz", sep="\t", index_col=0)
    from x01b_gse131907_analysis_harm import harm
    parts = [c.split("|") for c in PB.columns]
    keep = [i for i, p in enumerate(parts) if p[1] in ("nLung", "tLung")]
    PB = PB.iloc[:, keep]; parts = [parts[i] for i in keep]
    grp = [harm(p[2], None if p[3] == "NA" else p[3]) for p in parts]
    pat = [p[0].replace("LUNG_N", "P").replace("LUNG_T", "P") for p in parts]
    tis = ["Tumour" if p[1] == "tLung" else "Normal" for p in parts]
    key = [f"{a}|{b}|{c}" for a, b, c in zip(pat, tis, grp)]
    PB = PB.T.groupby(key).sum().T
    pc = pc[pc.Sample_Origin.isin(["nLung", "tLung"])]
    pc["group"] = [harm(a, b) for a, b in zip(pc.Cell_type, pc.Cell_subtype)]
    pc["key"] = pc.Sample.str.replace("LUNG_N", "P").str.replace("LUNG_T", "P") + "|" + np.where(pc.Sample_Origin == "tLung", "Tumour", "Normal") + "|" + pc.group
    nc = pc.key.value_counts()
    meta = pd.DataFrame([c.split("|") for c in PB.columns], columns=["patient", "tissue", "type"], index=PB.columns)
    meta["cells"] = [int(nc.get(c, 0)) for c in PB.columns]
    meta["status"] = (meta.tissue != "Normal").astype(int)
    return PB, meta


def celltype_tests(PB, meta, ds, pairs_list, tf_genes_target, min_cells=20):
    out = []; ctinfo = {}
    for ct in sorted(meta.type.unique()):
        m = meta[(meta.type == ct)]
        okfrac = (m.cells >= min_cells).mean()
        m = m[m.cells >= min_cells]
        pts = sorted(set(m[m.status == 0].patient) & set(m[m.status == 1].patient))
        ctinfo[ct] = {"samples_with_ge20": int(len(m)), "frac_samples_ge20": round(float(okfrac), 3), "pairs": len(pts)}
        if okfrac < 0.8 or len(m) < 10:
            continue
        X = PB[m.index]; lib = X.sum(0)
        Lg = np.log2(X / lib * 1e6 + 1)
        Zc = np.column_stack([m.status.to_numpy(float), np.log10(lib.to_numpy(float))])
        M = Lg.loc[(X > 0).mean(1) >= 0.5].to_numpy(float)
        M = (M - M.mean(1, keepdims=True)) / np.where(M.std(1, keepdims=True) > 0, M.std(1, keepdims=True), 1)
        Vt = np.linalg.svd(M, full_matrices=False)[2]; ep = Vt[:3].T
        Zp = np.column_stack([Zc, ep])
        nidx = [m[(m.patient == p) & (m.status == 0)].index[0] for p in pts]
        tidx = [m[(m.patient == p) & (m.status == 1)].index[0] for p in pts]
        for g, tfs in tf_genes_target.items():
            if g not in X.index:
                continue
            cnt = X.loc[g]; det_ok = (cnt >= 10).mean()
            y = Lg.loc[g].to_numpy(float); sel = (cnt >= 10).to_numpy()
            for t, sign in tfs:
                if t not in X.index or t == g or Lg.loc[t].std() == 0:
                    continue
                x = Lg.loc[t].to_numpy(float)
                r, p = f.partial_spearman(y, x, Zc)
                rp, pp = f.partial_spearman(y, x, Zp)
                rs, ps = (f.partial_spearman(y[sel], x[sel], Zc[sel]) if sel.sum() >= 10 else (np.nan, np.nan))
                dy = Lg.loc[g, tidx].to_numpy() - Lg.loc[g, nidx].to_numpy(); dx = Lg.loc[t, tidx].to_numpy() - Lg.loc[t, nidx].to_numpy()
                rd, pdd = stats.spearmanr(dy, dx) if len(pts) >= 5 else (np.nan, np.nan)
                out.append(dict(dataset=ds, celltype=ct, target=g, tf=t, disc_sign=sign, samples=len(m), pairs=len(pts),
                                target_frac_ge10=float(det_ok), prho=r, p=p, prho_ePC3=rp, p_ePC3=pp, prho_ge10=rs, p_ge10=ps,
                                rho_paired=float(rd), p_paired=float(pdd), median_target_count=float(np.median(cnt))))
    return pd.DataFrame(out), ctinfo


sets = {}
for g, sub in cand.groupby("target"):
    sets[g] = list(zip(sub.tf, np.sign(sub.disc_beta)))
res = []; info = {}
for ds, prep in (("GSE308103", prep_308103), ("GSE131907", prep_131907)):
    PB, meta = prep()
    r, ci = celltype_tests(PB, meta, ds, None, sets)
    info[ds] = ci; res.append(r)
    if ds == "GSE308103":
        PB3, M3 = PB, meta
    else:
        PB4, M4 = PB, meta
V = pd.concat(res, ignore_index=True)
V["supports"] = (np.sign(V.prho) == V.disc_sign) & (V.p < 0.05) & (V.target_frac_ge10 >= 0.8)
V["q_within_celltype"] = np.nan
for (ds, ct, g), idx in V.groupby(["dataset", "celltype", "target"]).groups.items():
    V.loc[idx, "q_within_celltype"] = f.bh(V.loc[idx, "p"])
V.to_csv(f.OUT / "f03_celltype_validation.tsv.gz", sep="\t", index=False, compression="gzip")
log("celltypes", info)
S = V.groupby(["target", "tf"]).agg(celltypes_tested=("celltype", "size"), celltypes_support=("supports", "sum"),
                                     support_list=("celltype", lambda s: ";".join(sorted(set(V.loc[s.index][V.loc[s.index, "supports"]].dataset.str[-6:] + ":" + V.loc[s.index][V.loc[s.index, "supports"]].celltype))))).reset_index()
S.to_csv(f.OUT / "f03_celltype_support_summary.tsv", sep="\t", index=False)
log("support_counts", {g: {"candidates_tested": int((S.target == g).sum()), "with_any_support": int(((S.target == g) & (S.celltypes_support > 0)).sum())} for g in sets})
log("ADARB1_candidates", S[S.target == "ADARB1"].to_dict("records"))
log("IFN_ADAR", S[(S.target == "ADAR") & S.tf.isin(f.IFN_SET)].to_dict("records"))

# ---------------- X2 (amendment C2): exploratory within-cell-type ADARB1 screen in GSE308103 fibroblast/endothelial
x2 = []
for ct in ("fibroblast_stromal", "endothelial"):
    tfs = [(t, 1.0) for t in sorted(TFALL) if t in PB3.index]
    m = M3[(M3.type == ct) & (M3.cells >= 20)]
    expressed = PB3.loc[[t for t, _ in tfs], m.index].gt(0).mean(1) >= 0.5
    tfs = [(t, s) for t, s in tfs if expressed.get(t, False)]
    r, _ = celltype_tests(PB3, M3[M3.type == ct], "GSE308103", None, {"ADARB1": tfs})
    r["q"] = f.bh(r.p); r["q_paired"] = f.bh(r.p_paired); x2.append(r)
X2 = pd.concat(x2, ignore_index=True)
X2["hit"] = (X2.q < 0.05) & (X2.q_paired < 0.05) & (np.sign(X2.prho) == np.sign(X2.rho_paired))
# check in GSE131907 same cell type
hits = X2[X2.hit]
chk = []
for ct, sub in hits.groupby("celltype"):
    r, _ = celltype_tests(PB4, M4[M4.type == ct], "GSE131907", None, {"ADARB1": [(t, np.sign(rr)) for t, rr in zip(sub.tf, sub.prho)]})
    chk.append(r)
CHK = pd.concat(chk, ignore_index=True) if chk else pd.DataFrame()
X2.to_csv(f.OUT / "f03_X2_within_type_ADARB1_screen.tsv.gz", sep="\t", index=False, compression="gzip")
CHK.to_csv(f.OUT / "f03_X2_check_gse131907.tsv", sep="\t", index=False)
log("X2", {ct: {"tfs_tested": int((X2.celltype == ct).sum()), "hits": int(((X2.celltype == ct) & X2.hit).sum()),
                "top": X2[(X2.celltype == ct) & X2.hit].sort_values("p").head(12)[["tf", "prho", "rho_paired", "q", "q_paired"]].round(4).to_dict("records")}
           for ct in ("fibroblast_stromal", "endothelial")})
if len(CHK):
    log("X2_check", CHK[["celltype", "tf", "samples", "target_frac_ge10", "prho", "p", "rho_paired", "p_paired"]].round(4).to_dict("records"))
log.save()
f.ledger("F03", "Phase 2 cell-type validation V3/V4 + X2 exploratory ADARB1 screen", "f03_tf_celltype.py", "done",
         "; ".join(f"{g}: {int(((S.target == g) & (S.celltypes_support > 0)).sum())}/{int((S.target == g).sum())} with cell-type support" for g in sets)
         + f"; X2 hits {int(X2.hit.sum())}", "f03_celltype_validation.tsv.gz; f03_celltype_support_summary.tsv; f03_X2_*", started=t0)
