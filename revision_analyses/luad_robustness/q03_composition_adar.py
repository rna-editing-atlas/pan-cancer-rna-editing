#!/usr/bin/env python3
"""D-057 Family 3 (C1-C6, C9): tissue composition, ADAR associations and concentration of the LUAD decreases. Plan §Family 3."""
import warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats
import statsmodels.api as sm
import qlib as q
from qlib import fu, CAND, DEC, DECM, LU, OUT, UNIV, rep, cstats, summarise
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q03"); rng = np.random.default_rng(q.SEED)
SIG = {"endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN", "capillary endothelial": "CA4 HPGD", "AT1": "AGER RTKN2 CLIC5 EMP2", "AT2": "SFTPC SFTPA1 SFTPA2 SFTPD LAMP3",
       "fibroblast": "COL1A1 COL1A2 DCN LUM PDGFRA", "smooth muscle/pericyte": "ACTA2 MYH11 DES CNN1 RGS5", "macrophage": "CD68 CD163 MARCO C1QA C1QB",
       "lymphocyte": "PTPRC CD3E MS4A1 CD79A NKG7 GZMB", "lymphatic": "PROX1 LYVE1 CCL21", "ciliated/club": "FOXJ1 CAPS TPPP3 SCGB1A1 SCGB3A2",
       "proliferation": "MKI67 TOP2A CCNB1 BIRC5 CDK1"}
SIG = {k: v.split() for k, v in SIG.items()}; SIGN = list(SIG)
COMPO = [s for s in SIGN]                                    # composition PCA uses all 11 signatures (plan C2)


def boot(fn, n, B=2000, seed=q.SEED):
    r = np.random.default_rng(seed); v = []
    for _ in range(B):
        i = r.integers(0, n, n)
        try: v.append(fn(i))
        except Exception: pass
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def prank(y, x, Z):
    """rank partial correlation of y and x given columns of Z (rank residuals)."""
    R = lambda a: stats.rankdata(a)
    X = np.column_stack([np.ones(len(y))] + [R(Z[:, k]) for k in range(Z.shape[1])]) if Z.size else np.ones((len(y), 1))
    res = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
    return float(np.corrcoef(res(R(y)), res(R(x)))[0, 1])


# ---------------------------------------------------------------- per-patient table (both cohorts)
PT = {}; LIB = {}
for S, setname in (("discovery", "discovery"), ("validation", "validation")):
    c = fu.Cohort(S, "LUAD", sites=list(DEC)); E = q.D / f"processed/{S}/expression"
    cpm = pd.read_parquet(E / "log2cpm.parquet"); gn = pd.read_csv(E / "genes.tsv", sep="\t").drop_duplicates("gene_name").set_index("gene_name").gene_id
    cv = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample"); smp = list(c.pairs.tumour) + list(c.pairs.normal)
    sc = {}
    for k, gl in SIG.items():
        X = cpm.loc[[gn[g] for g in gl if g in gn.index], smp]; sc[k] = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0).mean(0)
    sc = pd.DataFrame(sc); sc["ADARB1"] = cv.loc[smp, "ADARB1_log2cpm"]; sc["ADAR1"] = cv.loc[smp, "ADAR_log2cpm"]; sc["AEI"] = cv.loc[smp, "AEI_pct"]
    t = pd.DataFrame({"patient": c.patients, "mean_dlogit": np.nanmean(c.dy(), 0)})
    for k in sc.columns: t["d_" + k] = sc.loc[c.pairs.tumour, k].to_numpy() - sc.loc[c.pairs.normal, k].to_numpy()
    Z = t[["d_" + s for s in COMPO]].to_numpy(); Zs = (Z - Z.mean(0)) / Z.std(0, ddof=1); U, Sv, Vt = np.linalg.svd(Zs, full_matrices=False)
    t["compPC1"] = U[:, 0] * Sv[0]; t["compPC2"] = U[:, 1] * Sv[1]
    log(f"{setname}_compPCA", {"var_explained": (Sv ** 2 / (Sv ** 2).sum())[:3].round(3).tolist(), "PC1_loadings": dict(zip(COMPO, Vt[0].round(2))), "PC2_loadings": dict(zip(COMPO, Vt[1].round(2)))})
    PT[setname] = t; LIB[setname] = (c, sc)
pd.concat([v.assign(set=k) for k, v in PT.items()]).to_csv(OUT / "q03_per_patient.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- C1 Spearman with bootstrap, BH across 14 per cohort
t1 = q.now(); c1 = []
VARS = ["ADARB1", "ADAR1", "AEI"] + SIGN
for st, t in PT.items():
    y = t.mean_dlogit.to_numpy(); n = len(t); rows = []
    for v in VARS:
        x = t["d_" + v].to_numpy(); rho, p = stats.spearmanr(y, x)
        lo, hi = boot(lambda i: stats.spearmanr(y[i], x[i])[0], n); rows.append({"set": st, "variable": "Δ" + v, "rho": rho, "ci_low": lo, "ci_high": hi, "p": p, "n": n})
    r = pd.DataFrame(rows); r["bh_within_cohort"] = q.bh(r.p); c1.append(r)
C1 = pd.concat(c1); C1.to_csv(OUT / "q03_C1_associations.tsv", sep="\t", index=False); log("C1", C1.round(3).to_dict("records"))
top = lambda st: ", ".join(f"{r.variable} {r.rho:.2f}" for r in C1[(C1.set == st) & (C1.bh_within_cohort < 0.05)].sort_values("rho", key=abs, ascending=False).itertuples())
q.ledger("C1", "P", "q03_composition_adar.py", "done", f"BH<0.05 discovery: {top('discovery')} | validation: {top('validation')}", "q03_C1_associations.tsv", started=t1)

# ---------------------------------------------------------------- C2 collinearity
t1 = q.now(); c2 = []
for st, t in PT.items():
    M = t[["d_" + v for v in VARS]]; R = M.corr("spearman"); R.to_csv(OUT / f"q03_C2_spearman_matrix_{st}.tsv", sep="\t")
    Xz = (M - M.mean()) / M.std(ddof=1); vif = {}
    for k in M.columns:
        others = Xz.drop(columns=k); f = sm.OLS(Xz[k], sm.add_constant(others)).fit(); vif[k] = float(1 / max(1 - f.rsquared, 1e-12))
    for k in M.columns:
        c2.append({"set": st, "variable": k.replace("d_", "Δ"), "rho_with_dADARB1": float(R.loc["d_ADARB1", k]), "vif_all14": vif[k],
                   "rho_with_compPC1": float(stats.spearmanr(t[k], t.compPC1)[0]), "rho_with_compPC2": float(stats.spearmanr(t[k], t.compPC2)[0])})
C2 = pd.DataFrame(c2); C2.to_csv(OUT / "q03_C2_collinearity.tsv", sep="\t", index=False); log("C2", C2.round(3).to_dict("records"))
nd = {st: C2[(C2.set == st) & (C2.variable != "ΔADARB1") & (C2.rho_with_dADARB1.abs() >= 0.8)].variable.tolist() for st in PT}
vifb = {st: float(C2[(C2.set == st) & (C2.variable == "ΔADARB1")].vif_all14.iloc[0]) for st in PT}
log("C2_rule", {"signatures_with_abs_rho_ge_0.8": nd, "VIF_dADARB1_all14": vifb})
q.ledger("C2", "P", "q03_composition_adar.py", "done", f"|rho(ΔADARB1,Δsig)|>=0.8: {nd}; VIF(ΔADARB1 | all 13 others): {', '.join(f'{k} {v:.1f}' for k, v in vifb.items())}", "q03_C2_*.tsv", started=t1)

# ---------------------------------------------------------------- C3 partial associations
t1 = q.now(); c3 = []
for st, t in PT.items():
    y = t.mean_dlogit.to_numpy(); n = len(t)
    def add(target, ctrl):
        x = t["d_" + target].to_numpy() if target in VARS else t[target].to_numpy(); Z = np.column_stack([t["d_" + c].to_numpy() if c in VARS else t[c].to_numpy() for c in ctrl])
        est = prank(y, x, Z); lo, hi = boot(lambda i: prank(y[i], x[i], Z[i]), n)
        c3.append({"set": st, "target": target, "given": " + ".join(ctrl), "partial_rho": est, "ci_low": lo, "ci_high": hi, "ci_excludes_0": bool(lo > 0 or hi < 0), "n": n})
    for s in SIGN: add("ADARB1", [s])
    add("ADARB1", ["compPC1", "compPC2"])
    for s in SIGN: add(s, ["ADARB1"])
    add("compPC1", ["ADARB1"]); add("compPC2", ["ADARB1"])
C3 = pd.DataFrame(c3); C3.to_csv(OUT / "q03_C3_partial.tsv", sep="\t", index=False); log("C3", C3.round(3).to_dict("records"))
pc = C3[(C3.target == "ADARB1") & (C3.given == "compPC1 + compPC2")]
comp_given = C3[(C3.target != "ADARB1") & (C3.given == "ADARB1")]
verdict = {}
for st in PT:
    a = bool(pc[pc.set == st].ci_excludes_0.iloc[0]); b = comp_given[(comp_given.set == st) & comp_given.ci_excludes_0].target.tolist(); verdict[st] = {"ADARB1_given_compPC_excludes_0": a, "composition_given_ADARB1_excluding_0": b}
log("C3_rule", verdict)
q.ledger("C3", "P", "q03_composition_adar.py", "done", "; ".join(f"{st}: ΔADARB1|compPC1+2 rho {pc[pc.set == st].partial_rho.iloc[0]:.2f} ({pc[pc.set == st].ci_low.iloc[0]:.2f} to {pc[pc.set == st].ci_high.iloc[0]:.2f}); signatures|ΔADARB1 excluding 0: {verdict[st]['composition_given_ADARB1_excluding_0']}" for st in PT),
         "q03_C3_partial.tsv", started=t1)

# ---------------------------------------------------------------- C4 cross-sectional within normals / tumours
t1 = q.now(); c4 = []
for st, (c, sc) in LIB.items():
    for grp, lv, cvm, cols in (("normal", c.ln, c.mn, list(c.pairs.normal)), ("tumour", c.lt, c.mt, list(c.pairs.tumour))):
        y = np.where(cvm, fu.logit(lv), np.nan); y = y - np.nanmean(y, 1, keepdims=True); out = np.nanmean(y, 0); n = len(out)
        A = sc.loc[cols, "ADARB1"].to_numpy(); En = sc.loc[cols, "endothelial"].to_numpy()
        for nm, x, Z in (("ADARB1", A, np.empty((n, 0))), ("endothelial", En, np.empty((n, 0))), ("ADARB1 | endothelial", A, En[:, None]), ("endothelial | ADARB1", En, A[:, None])):
            est = prank(out, x, Z); lo, hi = boot(lambda i: prank(out[i], x[i], Z[i]), n)
            c4.append({"set": st, "group": grp, "association": nm, "rank_rho": est, "ci_low": lo, "ci_high": hi, "n_libraries": n, "rho_ADARB1_endothelial": float(stats.spearmanr(A, En)[0])})
C4 = pd.DataFrame(c4); C4.to_csv(OUT / "q03_C4_cross_sectional.tsv", sep="\t", index=False); log("C4", C4.round(3).to_dict("records"))
q.ledger("C4", "S", "q03_composition_adar.py", "done", "; ".join(f"{r.set} {r.group} {r.association}: {r.rank_rho:.2f} ({r.ci_low:.2f} to {r.ci_high:.2f})" for r in C4.itertuples() if "|" in r.association), "q03_C4_cross_sectional.tsv", started=t1)

# ---------------------------------------------------------------- C5 composition/ADARB1 in the validation PD model
t1 = q.now(); co = fu.Cohort("validation", "LUAD", sites=list(CAND.index)); c5 = []
cv = pd.read_csv(q.D / "processed/validation/expression/covariates.tsv", sep="\t").set_index("sample"); tv = PT["validation"]
assert list(tv.patient) == list(co.patients)
prim = (cv.loc[co.pairs.tumour, fu.COVCOLS].to_numpy(float) - cv.loc[co.pairs.normal, fu.COVCOLS].to_numpy(float))
e0 = cstats(co, "M0").effect.to_numpy()
SPEC = {"PD primary (reference)": prim, "(a) ΔADARB1": tv[["d_ADARB1"]].to_numpy(), "(b) Δendothelial + ΔAT1 + ΔAT2": tv[["d_endothelial", "d_AT1", "d_AT2"]].to_numpy(),
        "(c) composition PC1 + PC2": tv[["compPC1", "compPC2"]].to_numpy(), "(d) primary + Δendothelial": np.column_stack([prim, tv.d_endothelial]),
        "(e) primary + ΔADARB1": np.column_stack([prim, tv.d_ADARB1])}
for nm, dX in SPEC.items():
    s = fu.stats_pd(co.dy(), dX); s.index = co.sites; s.loc[~UNIV["PD1"], ["effect", "se", "n"]] = np.nan; rr = rep(s); r = s.effect.to_numpy() / e0
    c5.append({"model": nm, "covariates": dX.shape[1], "testable_decreases": summarise(rr)["testable"], "replicated_decreases": summarise(rr)["replicated"],
               "replicated_increases": summarise(rr, ~DECM)["replicated"], "median_retention_decreases": float(np.nanmedian(r[DECM])), "median_retention_increases": float(np.nanmedian(r[~DECM]))})
C5 = pd.DataFrame(c5); C5.to_csv(OUT / "q03_C5_adjusted_replication.tsv", sep="\t", index=False); log("C5", C5.round(3).to_dict("records"))
q.ledger("C5", "S", "q03_composition_adar.py", "done", "; ".join(f"{r.model.split(')')[0]}{')' if r.model.startswith('(') else ''}: {r.replicated_decreases}/{r.testable_decreases} (ret {r.median_retention_decreases:.2f}; inc {r.replicated_increases})" for r in C5.itertuples()),
         "q03_C5_adjusted_replication.tsv", started=t1)

# ---------------------------------------------------------------- C6 site-level ADARB1 vs endothelial tracking, decreases vs background (discovery)
t1 = q.now(); c, sc = LIB["discovery"]; P = c.pairs; npd = len(P)
st_ = pd.read_csv(q.MAT["discovery"] / "sites.tsv", sep="\t", usecols=["site_id", "chrom", "pos"])
PCT = pd.read_csv(q.R49 / "r01_per_cancer_tests.tsv.gz", sep="\t"); el = PCT[PCT.cancer == "LUAD"].set_index("site_id")
rows_ = st_.site_id.isin(el.index).to_numpy(); ids = st_.site_id.to_numpy()[rows_]
smp = list(P.tumour) + list(P.normal)
lv = pq.read_table(q.MAT["discovery"] / "level_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)[rows_]
er = np.nan_to_num(pq.read_table(q.MAT["discovery"] / "er_wide.parquet", columns=smp).to_pandas().to_numpy(np.float32)[rows_])
dy = np.where((er[:, :npd] >= 20) & (er[:, npd:] >= 20), fu.logit(lv[:, :npd]) - fu.logit(lv[:, npd:]), np.nan); del lv, er
dA = PT["discovery"].d_ADARB1.to_numpy(); dE = PT["discovery"].d_endothelial.to_numpy()
res = []
for j in range(len(ids)):
    m = np.isfinite(dy[j])
    if m.sum() < 20: res.append((np.nan, np.nan, np.nan, int(m.sum()))); continue
    a = stats.spearmanr(dy[j, m], dA[m])[0]; e = stats.spearmanr(dy[j, m], dE[m])[0]; p_ = prank(dy[j, m], dA[m], dE[m][:, None]); res.append((a, e, p_, int(m.sum())))
SL = pd.DataFrame(res, columns=["rho_dADARB1", "rho_dendothelial", "partial_rho_dADARB1_given_dendothelial", "pairs"], index=ids)
cls = np.where(SL.index.isin(DEC), "591 decreases", np.where(SL.index.isin(CAND.index[~DECM]), "467 increases", "background (LUAD-eligible, not candidate)"))
SL["class"] = cls; pos = st_.set_index("site_id").loc[ids]; SL["chrom"] = pos.chrom.to_numpy(); SL["pos"] = pos.pos.to_numpy()
SL.to_csv(OUT / "q03_C6_site_level.tsv.gz", sep="\t", compression="gzip")
c6 = []; ok = SL.pairs >= 20
SL["locus"] = fu.locus_ids(SL[["chrom", "pos"]]).to_numpy()
for col in ("rho_dADARB1", "rho_dendothelial", "partial_rho_dADARB1_given_dendothelial"):
    bgv = SL.loc[ok & (SL["class"].str.startswith("background")), col].dropna()
    for k in ("591 decreases", "467 increases"):
        cv_ = SL.loc[ok & (SL["class"] == k)]; v = cv_[col].dropna(); lid = cv_.loc[v.index, "locus"].to_numpy()
        ul = np.unique(lid); g = [np.where(lid == u)[0] for u in ul]; bs = []
        bb = bgv.to_numpy(); br = np.random.default_rng(q.SEED)
        for _ in range(1000):
            pick = np.concatenate([g[i] for i in br.integers(0, len(g), len(g))]); bs.append(np.median(v.to_numpy()[pick]) - np.median(bb[br.integers(0, len(bb), len(bb))]))
        c6.append({"statistic": col, "set": k, "sites": len(v), "median": float(v.median()), "background_sites": len(bgv), "background_median": float(bgv.median()),
                   "difference": float(v.median() - bgv.median()), "ci_low": float(np.percentile(bs, 2.5)), "ci_high": float(np.percentile(bs, 97.5)), "mannwhitney_p": float(stats.mannwhitneyu(v, bgv).pvalue)})
C6 = pd.DataFrame(c6); C6.to_csv(OUT / "q03_C6_site_level_summary.tsv", sep="\t", index=False); log("C6", C6.round(3).to_dict("records"))
q.ledger("C6", "X", "q03_composition_adar.py", "done", "; ".join(f"{r.set} {r.statistic}: median {r.median:.2f} vs background {r.background_median:.2f} (diff {r.difference:+.2f}, CI {r.ci_low:+.2f} to {r.ci_high:+.2f})" for r in C6.itertuples() if r.set.startswith("591")),
         "q03_C6_*.tsv*", started=t1)

# ---------------------------------------------------------------- C9 concentration (validation)
t1 = q.now(); c9 = []; base = rep(cstats(co, "M0")); s0 = cstats(co, "M0")
gene = LU.gene_name.reindex(CAND.index).fillna("intergenic")
gd = gene[DECM].value_counts()
for gname in gd.index:
    keep = pd.Series(~((gene == gname) & DECM).to_numpy(), index=CAND.index); rr = rep(s0, family=keep)
    c9.append({"analysis": "(a) leave one gene out", "excluded": gname, "excluded_decrease_sites": int(gd[gname]), "replicated_decreases": int((rr.replicated.to_numpy() & DECM & keep.to_numpy()).sum()),
               "testable_decreases": int(((rr.val_cohorts_testable > 0).to_numpy() & DECM & keep.to_numpy()).sum())})
top10 = list(gd.index[:10]); keep = pd.Series(~(gene.isin(top10) & DECM).to_numpy(), index=CAND.index); rr = rep(s0, family=keep)
c9.append({"analysis": "(b) exclude the 10 genes with most decrease sites", "excluded": ", ".join(f"{g} ({gd[g]})" for g in top10), "excluded_decrease_sites": int(gd[top10].sum()),
           "replicated_decreases": int((rr.replicated.to_numpy() & DECM & keep.to_numpy()).sum()), "testable_decreases": int(((rr.val_cohorts_testable > 0).to_numpy() & DECM & keep.to_numpy()).sum())})
tt = (base.val_cohorts_testable > 0).to_numpy() & DECM
for col in ("region", "repeat_class"):
    grp = LU[col].reindex(CAND.index).fillna("NA")
    for k in grp[tt].value_counts().index:
        m = tt & (grp == k).to_numpy(); kk = int((base.replicated.to_numpy() & m).sum()); n_ = int(m.sum())
        ci = stats.binomtest(kk, n_).proportion_ci(method="exact")
        c9.append({"analysis": f"(c) by {col}", "excluded": k, "replicated_decreases": kk, "testable_decreases": n_, "frac": kk / n_, "ci_low": float(ci.low), "ci_high": float(ci.high)})
pm = PT["validation"].mean_dlogit.to_numpy(); order = np.argsort(pm)
for nm, rm in (("(d) exclude the 3 patients with the most negative mean Δlogit", order[:3]), ("(d) exclude the 3 patients with the least negative mean Δlogit", order[-3:])):
    kp = [i for i in range(len(pm)) if i not in set(rm)]; rr = rep(cstats(co.keep(kp), "M0"))
    c9.append({"analysis": nm, "excluded": ", ".join(co.patients[rm]), **{k: v for k, v in zip(("testable_decreases", "replicated_decreases"), (summarise(rr)["testable"], summarise(rr)["replicated"]))}})
C9 = pd.DataFrame(c9); C9.to_csv(OUT / "q03_C9_concentration.tsv", sep="\t", index=False)
lg = C9[C9.analysis.str.startswith("(a)")]
c9s = {"leave_one_gene_out_min": int(lg.replicated_decreases.min()), "leave_one_gene_out_max": int(lg.replicated_decreases.max()),
       "most_influential_gene": lg.loc[lg.replicated_decreases.idxmin(), "excluded"], "genes": int(len(lg)), "max_sites_per_gene": int(gd.iloc[0]), "top_gene": gd.index[0]}
log("C9_summary", c9s); log("C9_other", C9[~C9.analysis.str.startswith("(a)")].round(3).to_dict("records"))
conc = pd.read_csv(q.ROOT / "results/replication_audit/a02_luad_per_patient_concentration.tsv", sep="\t")
log("C9_top10pct_share_D051", conc.groupby("set").share_of_negative_sum_from_top10pct_sites.median().round(3).to_dict())
q.ledger("C9", "S", "q03_composition_adar.py", "done", f"leave-one-gene-out {c9s['leave_one_gene_out_min']}-{c9s['leave_one_gene_out_max']} ({c9s['genes']} genes); " +
         "; ".join(f"{r.analysis.split(')')[0]}) {r.excluded[:40]}: {r.replicated_decreases}/{r.testable_decreases}" for r in C9[C9.analysis.str.match(r"\((b|d)\)")].itertuples()), "q03_C9_concentration.tsv", started=t1)
q.ledger("C10", "D", "(none)", "not run (by plan)", "ADAR1 iCLIP/perturbation (D-053) and ADAR2 knockdown (D-052) results restated unchanged with tissue and assay limits; no new test")
log.save()
