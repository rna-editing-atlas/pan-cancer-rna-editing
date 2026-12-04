#!/usr/bin/env python3
"""D-059 Phase 3: candidate regulators and editing (plan links L1-L5). Associations only; no mediation or causal claim."""
import glob, sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from scipy import stats
import flib as f
sys.path.insert(0, str(f.ROOT / "revision_analyses/replication_audit"))
import fu_lib as fu  # noqa: E402

t0 = f.now(); log = f.Log("f06")
T = pd.read_csv(f.OUT / "f05_tf_candidate_table.tsv", sep="\t")
cand = []
for g in ("ADAR", "ADARB1", "ADARB2"):
    sub = T[(T.target == g) & T.tier.isin(["Tier 1", "Tier 2"])].sort_values("rank_within_target").head(10)
    cand += [(g, t, "candidate") for t in sub.tf]
cand += [("ADAR", t, "IFN set") for t in f.IFN_SET if ("ADAR", t, "candidate") not in cand]
cand += [("reference", "ADAR", "reference gene"), ("reference", "ADARB1", "reference gene")]
CAND = pd.DataFrame(cand, columns=["target", "gene", "role"])
log("phase3_genes", CAND.to_dict("records"))
GENES = sorted(set(CAND.gene))

# ---------------- site sets (frozen before outcomes; plan Phase 3)
fz = pd.read_csv(f.ROOT / "results/luad_single_cell/s00_frozen_sites.tsv", sep="\t")
REP196 = fz[(fz.set == "decrease") & fz.replicated_P.astype(bool)].site_id.tolist()
gt = pd.read_csv(f.ROOT / "results/luad_robustness/q04_C7_gtex_sites.tsv.gz", sep="\t")
dec591 = set(fz[fz.set == "decrease"].site_id)
ADB1SET = sorted(set(gt[(gt["rho_ADARB1__all mapped tissues"] >= 0.5)].site_id) & dec591)
U = pd.read_csv(f.ROOT / "results/adar1_perturbation_binding/y00_universe_U.tsv.gz", sep="\t", usecols=["site_id", "S1"])
S1 = U[U.S1.astype(bool)].site_id.tolist()
log("sets", {"rep196": len(REP196), "ADARB1_set_GTEx_rho_ge_0.5": len(ADB1SET), "S1": len(S1)})


def index_pairs(SET, sites):
    """per pair: tumour/normal index over sites measurable (>=20 reads) in that library; delta over sites measurable in both."""
    c = fu.Cohort(SET, "LUAD", sites=sites)
    Gt, Gn = c.lt * c.ct, c.ln * c.cn
    It = np.nansum(np.where(c.mt, Gt, 0), 0) / np.maximum(np.nansum(np.where(c.mt, c.ct, 0), 0), 1)
    In = np.nansum(np.where(c.mn, Gn, 0), 0) / np.maximum(np.nansum(np.where(c.mn, c.cn, 0), 0), 1)
    both = c.mt & c.mn
    dI = (np.nansum(np.where(both, Gt, 0), 0) / np.maximum(np.nansum(np.where(both, c.ct, 0), 0), 1)
          - np.nansum(np.where(both, Gn, 0), 0) / np.maximum(np.nansum(np.where(both, c.cn, 0), 0), 1))
    nb = both.sum(0)
    return pd.DataFrame({"tumour": c.pairs.tumour.to_numpy(), "normal": c.pairs.normal.to_numpy(), "idx_t": It, "idx_n": In, "d_idx": dI, "sites_both": nb})


def pcs(M, k):
    M = (M - M.mean(1, keepdims=True)) / np.where(M.std(1, keepdims=True) > 0, M.std(1, keepdims=True), 1)
    U_, s, Vt = np.linalg.svd(M, full_matrices=False)
    return Vt[:k].T * s[:k]


rows = []
# ---------------- L1 TCGA global editing (REDIportal AEI)
C, Lx, lib = f.load_tcga_luad()
cov = pd.read_csv(f.OUT / "f01_tcga_covariates.tsv", sep="\t", index_col=0)
pcT = pd.read_csv(f.OUT / "f01_tcga_expression_pcs.tsv", sep="\t", index_col=0)
aei = pd.read_csv(f.EXT / "tier1_published/rediportal_v3_sampleindex/rediportal_v3_TCGA_sample_AEI.tsv", sep="\t")
aei = aei[aei.study == "TCGA-LUAD"].copy(); aei["s16"] = aei["sample"].str[:16]
aei = aei.drop_duplicates("s16").set_index("s16").AEI
cc = [s for s in pcT.index if s in aei.index]
base = cov.loc[cc, ["purity"] + list(f.SIG) + ["log10_lib", "sex", "age"]].to_numpy(float)
Z = np.column_stack([base, pcT.loc[cc].iloc[:, :10].to_numpy()])
y = aei.loc[cc].to_numpy(float)
log("L1_tcga_n", len(cc))
for _, r in CAND.iterrows():
    if r.gene not in Lx.index:
        continue
    x = Lx.loc[r.gene, cc].to_numpy(float)
    b, se, p, n = f.ols_hc3(y, x, Z)
    b0, _, p0, _ = f.ols_hc3(y, x, base)
    extra = {}
    tg = r.target if r.target in ("ADAR", "ADARB1") else None
    if tg and tg != r.gene:
        bt, _, pt, _ = f.ols_hc3(y, x, np.column_stack([Z, Lx.loc[tg, cc].to_numpy(float)]))
        extra = {"beta_plus_target": bt, "p_plus_target": pt}
    rows.append(dict(link="L1", data="TCGA-LUAD tumours (REDIportal AEI)", outcome="AEI", sample_role="independent", **r.to_dict(), beta=b, se=se, p=p, n=n, beta_K0=b0, p_K0=p0, **extra))

# ---------------- study cohorts V1/V2: L1 (AEI), L2 (S1 index), L3 (rep196 delta), L4 (ADARB1 set delta)
for v, S, gse, K in (("V1", "discovery", "GSE40419", 5), ("V2", "validation", "GSE87340", 3)):
    Cs, L, libs, covs = f.load_study(S)
    cv = covs[(covs.cohort == gse) & (~covs.qc_excluded.astype(bool))].set_index("sample")
    T_ = [s for s in cv.index[cv.tumor_normal == "tumor"] if s in L.columns]
    cpm = np.power(2.0, L[T_]) - 1; EG = cpm.index[(cpm >= 1).mean(1) >= 0.20]
    Zt = np.column_stack([pcs(f.signature_scores(L, T_).to_numpy(float).T, 3), pcs(L.loc[EG, T_].to_numpy(float), K), np.log10(libs[T_].to_numpy())])
    s1 = index_pairs(S, S1).set_index("tumour")
    sel = [s for s in T_ if s in s1.index]
    for _, r in CAND.iterrows():
        if r.gene not in L.index:
            continue
        x = L.loc[r.gene, T_].to_numpy(float)
        b, se, p, n = f.ols_hc3(cv.loc[T_, "AEI_pct"].to_numpy(float), x, Zt)
        rows.append(dict(link="L1", data=f"{gse} tumours", outcome="AEI", sample_role="independent of TF selection", **r.to_dict(), beta=b, se=se, p=p, n=n))
        ii = [T_.index(s) for s in sel]
        b, se, p, n = f.ols_hc3(s1.loc[sel, "idx_t"].to_numpy(float), x[ii], Zt[ii])
        rows.append(dict(link="L2", data=f"{gse} tumours", outcome="S1 increase-site index (1,203 sites)", sample_role="S1 selected with discovery+validation data" if v else "", **r.to_dict(), beta=b, se=se, p=p, n=n))
    for link, sites, lab in (("L3", REP196, "replicated decreases (196)"), ("L4", ADB1SET, "GTEx ADARB1-tracking decreases")):
        ip = index_pairs(S, sites)
        ip = ip[ip.tumour.isin(T_) & ip.normal.isin(cv.index)]
        tn, nn = ip.tumour.tolist(), ip.normal.tolist()
        allS = f.signature_scores(L, tn + nn); dS = allS.loc[tn].to_numpy() - allS.loc[nn].to_numpy()
        sd = dS.std(0, ddof=0); sd[sd == 0] = 1
        Vt = np.linalg.svd((dS - dS.mean(0)) / sd, full_matrices=False)[2]; dpc = (dS / sd) @ Vt[:2].T
        role = "out-of-sample" if v == "V2" else "in-sample (sites selected in this cohort)"
        log(f"{link}_{v}", {"pairs": len(ip), "median_sites_both": float(ip.sites_both.median()), "median_d_idx": float(ip.d_idx.median()), "frac_negative": float((ip.d_idx < 0).mean())})
        for _, r in CAND.iterrows():
            if r.gene not in L.index:
                continue
            dx = L.loc[r.gene, tn].to_numpy(float) - L.loc[r.gene, nn].to_numpy(float)
            b, se, p, n = f.ols_hc3(ip.d_idx.to_numpy(float), dx, dpc)
            b0, se0, p0, _ = f.ols_hc3(ip.d_idx.to_numpy(float), dx, None)
            rows.append(dict(link=link, data=f"{gse} pairs", outcome=f"change in index, {lab}", sample_role=role, **r.to_dict(), beta=b, se=se, p=p, n=n, beta_nocomp=b0, p_nocomp=p0))

R = pd.DataFrame(rows)
R["q_within_link_data_target"] = np.nan
for k, idx in R[R.role != "reference gene"].groupby(["link", "data", "outcome", "target"]).groups.items():
    R.loc[idx, "q_within_link_data_target"] = f.bh(R.loc[idx, "p"])

# ---------------- L5 Maynard: TF expression vs decrease-site editing across cell-type groups (exploratory)
SCR = f.ROOT / "results/luad_single_cell"; MD = f.SC / "maynard"
cells = pd.read_csv(SCR / "s06_cells_tier1.tsv", sep="\t", index_col=0); cells = cells[cells.qc_pass]
man = pd.read_csv(SCR / "s02_maynard_manifest.tsv", sep="\t").set_index("run_accession")
mats, bcs, feats = [], [], None
for bd in sorted(MD.iterdir()):
    if bd.name.startswith("TEST") or not (bd / "DONE").exists():
        continue
    if int(man[man.batch == bd.name].tier.iloc[0]) != 1:
        continue
    raw = bd / "solo_gene/raw"
    if feats is None:
        feats = pd.read_csv(raw / "features.tsv", sep="\t", header=None)
    mats.append(scipy.io.mmread(raw / "umiDedup-NoDedup.mtx").tocsc()); bcs += pd.read_csv(raw / "barcodes.tsv", header=None)[0].tolist()
X = sp.hstack(mats).tocsc(); sym = feats[1].values
keepc = [i for i, b in enumerate(bcs) if b in cells.index]
X = X[:, keepc]; bc = [bcs[i] for i in keepc]
meta = cells.loc[bc, ["patient", "tissue", "group"]]
libc = np.asarray(X.sum(0)).ravel()
gi = {g: int(np.flatnonzero(sym == g)[0]) for g in GENES if (sym == g).any()}
grpkey = (meta.patient + "|" + meta.tissue + "|" + meta.group).to_numpy()
G = pd.DataFrame({g: np.asarray(X[gi[g], :].todense()).ravel() for g in gi}, index=bc)
G["lib"] = libc; G["key"] = grpkey
agg = G.groupby("key").sum(); ncell = G.groupby("key").size()
cpmg = agg[list(gi)].div(agg.lib, axis=0) * 1e6
e4 = pd.read_csv(SCR / "e4_celltype_adar_association.tsv", sep="\t")
l5 = []
for _, u in e4[(e4.gene == "ADARB1") & e4.rho.notna()].iterrows():
    grps = [c[4:] for c in e4.columns if c.startswith("idx_") and pd.notna(u[c])]
    idx = pd.Series({gname: u[f"idx_{gname}"] for gname in grps})
    keys = [f"{u.patient}|{u.tissue}|{gname}" for gname in grps]
    for _, r in CAND.iterrows():
        if r.gene not in cpmg.columns:
            continue
        xv = cpmg.loc[keys, r.gene].to_numpy()
        rho = stats.spearmanr(xv, idx.to_numpy())[0] if np.std(xv) > 0 else np.nan
        l5.append(dict(link="L5", patient=u.patient, tissue=u.tissue, set=u.set, n_groups=len(grps), **r.to_dict(), rho=rho))
L5 = pd.DataFrame(l5)
L5s = L5.groupby(["set", "target", "gene", "role"]).rho.agg(["count", "mean", "min", "max"]).reset_index()
R.to_csv(f.OUT / "f06_regulator_editing.tsv", sep="\t", index=False)
L5.to_csv(f.OUT / "f06_L5_maynard_celltype.tsv", sep="\t", index=False); L5s.to_csv(f.OUT / "f06_L5_maynard_summary.tsv", sep="\t", index=False)
show = R[["link", "data", "target", "gene", "role", "beta", "p", "q_within_link_data_target", "sample_role"]]
log("results", show.round(4).to_dict("records"))
log("L5", L5s.round(3).to_dict("records"))
log.save()
nsig = R[(R.role != "reference gene") & (R.q_within_link_data_target < 0.05)]
f.ledger("F06", "Phase 3 regulator-editing links L1-L5", "f06_regulator_editing.py", "done",
         f"{len(CAND)} genes; {len(nsig)} candidate-link tests at q<0.05: " + "; ".join(sorted(set(nsig.link + ':' + nsig.gene + '(' + nsig.data.str.split().str[0] + ')'))),
         "f06_regulator_editing.tsv; f06_L5_*", started=t0)
