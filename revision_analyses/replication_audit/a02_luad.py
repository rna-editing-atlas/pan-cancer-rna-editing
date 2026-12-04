#!/usr/bin/env python3
"""Follow-up a02: LUAD decrease candidates — invariance of the leave-one-out function, leave-one-patient-out under the
legacy (L) and primary (P; Amendment A) procedures (same family as their baselines), corrected per-patient summaries, ADARB1 change,
composition signatures with uncertainty, cross-cancer comparison (selection-aware). Spec: analysis_specification."""
import json
import numpy as np, pandas as pd
from scipy import stats
import fu_lib as fu
from fu_lib import OUT, R49, R50, A, D, bh
log = {}
def say(k, v):
    log[k] = v; print(k, "=", v, flush=True)
PV = pd.read_csv(A / "per_cancer_effects_validation.tsv.gz", sep="\t", index_col=0)
PC = pd.read_csv(A / "per_cancer_effects_discovery.tsv.gz", sep="\t", index_col=0)
C2 = pd.read_csv(R49 / "r01_C2_site_cancer.tsv", sep="\t"); PCT = pd.read_csv(R49 / "r01_per_cancer_tests.tsv.gz", sep="\t")
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t"); LU = T2[T2.cancer == "LUAD"].set_index("site_id")
sub = C2[C2.cancer == "LUAD"]; cand = pd.DataFrame({"direction": np.sign(sub.effect.to_numpy())}, index=pd.Index(sub.site_id, name="site_id"))
dec = cand.direction < 0; DEC = cand.index[dec]
co = fu.Cohort("validation", "LUAD", sites=list(cand.index)); assert list(co.sites) == list(cand.index)
TS = {m: fu.table_stats(PV, m, "LUAD") for m in ("M0", "M1", "PD1")}
UNIV = {m: TS[m].n.reindex(cand.index).notna().to_numpy() for m in TS}          # frozen per-cohort site universe

def cstats(c, m):
    s = fu.cohort_stats(c, m); s.loc[~UNIV[m], ["effect", "se"]] = np.nan; s.loc[~UNIV[m], "n"] = np.nan
    return s

# ------------------------------------------------ 1. invariance: library-level recomputation == frozen table == primary
inv = []
for m in ("M0", "M1", "PD1"):
    s = cstats(co, m); f = TS[m].reindex(cand.index); k = f.n.notna().to_numpy()
    r = {"model": m, "sites_in_universe": int(k.sum()), "n_identical": bool((s.n[k].to_numpy() == f.n[k].to_numpy()).all()),
         "max_abs_diff_effect": float(np.nanmax(np.abs(s.effect[k].to_numpy() - f.effect[k].to_numpy()))),
         "max_abs_diff_se": float(np.nanmax(np.abs(s.se[k].to_numpy() - f.se[k].to_numpy())))}
    for proc in ("L", "P"):
        a = fu.replication_table(cand, {"LUAD": s}, proc); b = fu.replication_table(cand, {"LUAD": TS[m]}, proc)
        tt = b.val_cohorts_testable > 0
        r[f"{proc}_class_identical"] = bool((a.val_class == b.val_class).all()); r[f"{proc}_replicated_ids_identical"] = bool(set(a.index[a.replicated]) == set(b.index[b.replicated]))
        r[f"{proc}_max_rel_diff_p"] = float(np.max(np.abs(a.val_pooled_p1[tt] - b.val_pooled_p1[tt]) / b.val_pooled_p1[tt].clip(lower=1e-300)))
        r[f"{proc}_max_rel_diff_q"] = float(np.max(np.abs(a.val_pooled_fdr1[tt] - b.val_pooled_fdr1[tt]) / b.val_pooled_fdr1[tt].clip(lower=1e-300)))
        r[f"{proc}_replicated_decreases"] = int((a.replicated & dec).sum())
    inv.append(r)
INV = pd.DataFrame(inv); INV.to_csv(OUT / "a02_lopo_invariance.tsv", sep="\t", index=False); print(INV.T.to_string())
assert INV[["n_identical", "L_class_identical", "P_class_identical", "L_replicated_ids_identical", "P_replicated_ids_identical"]].all().all()
assert (INV[["L_max_rel_diff_p", "P_max_rel_diff_p", "L_max_rel_diff_q", "P_max_rel_diff_q"]] < 1e-4).all().all()   # float32 storage of extracted levels (r03) -> ~1e-5 relative

# ------------------------------------------------ 2. leave-one-patient-out
famdec = pd.Series(dec.to_numpy(), index=cand.index)
CONF = {"legacy pipeline (normal reference; BH over increases+decreases) — faithful robustness check": ("M0", "L", None),
        "primary (one-cohort t test, df n-1; BH over increases+decreases)": ("M0", "P", None),
        "sensitivity: t test, BH among decreases only (D-050 leave-one-out pipeline)": ("M0", "P", famdec),
        "sensitivity: pooled-residual (PR; t, df n-1 approx.)": ("M1", "P", None),
        "sensitivity: paired-difference (PD; t, df n-4)": ("PD1", "P", None)}
P = co.yt.shape[1]; it = []; site_rows = {}
for label, (m, proc, fam) in CONF.items():
    base = fu.replication_table(cand, {"LUAD": cstats(co, m)}, proc, family=fam)
    bt = (base.val_cohorts_testable > 0) & dec; br = base.replicated & dec
    nrep = np.zeros(len(cand), int); ntest = np.zeros(len(cand), int); emin = np.full(len(cand), np.inf); emax = np.full(len(cand), -np.inf); nsame = np.zeros(len(cand), int)
    it.append({"analysis": label, "removed_patient": "none (full sample)", "pairs": P, "testable_decreases": int(bt.sum()), "replicated_decreases": int(br.sum()),
               "testable_increases": int(((base.val_cohorts_testable > 0) & ~dec).sum()), "replicated_increases": int((base.replicated & ~dec).sum()),
               "family_size": int(base.val_pooled_fdr1.notna().sum()), "lost_testability": 0, "lost_significance_still_testable": 0, "gained": 0,
               "median_effect_testable_decreases": float(base.val_pooled_effect[bt].median())})
    for j in range(P):
        v = fu.replication_table(cand, {"LUAD": cstats(co.keep(np.r_[0:j, j + 1:P]), m)}, proc, family=fam)
        vt = (v.val_cohorts_testable > 0); vr = v.replicated
        it.append({"analysis": label, "removed_patient": co.patients[j], "pairs": P - 1, "testable_decreases": int((vt & dec).sum()), "replicated_decreases": int((vr & dec).sum()),
                   "testable_increases": int((vt & ~dec).sum()), "replicated_increases": int((vr & ~dec).sum()), "family_size": int(v.val_pooled_fdr1.notna().sum()),
                   "lost_testability": int((br & ~vt).sum()), "lost_significance_still_testable": int((br & vt & ~vr).sum()), "gained": int((~br & vr & dec).sum()),
                   "baseline_testable_now_untestable": int((bt & ~vt).sum()),
                   "median_effect_testable_decreases": float(v.val_pooled_effect[vt & dec].median())})
        nrep += vr.to_numpy(); ntest += vt.to_numpy(); e = v.val_pooled_effect.to_numpy(); ok = np.isfinite(e)
        emin[ok] = np.minimum(emin[ok], e[ok]); emax[ok] = np.maximum(emax[ok], e[ok]); nsame += (ok & (np.sign(e) == cand.direction.to_numpy()))
    site_rows[label] = pd.DataFrame({"direction": cand.direction, "full_effect": base.val_pooled_effect, "full_se": base.val_pooled_se, "full_n": base.val_LUAD_n, "full_p1": base.val_pooled_p1,
                                     "full_fdr": base.val_pooled_fdr1, "full_class": base.val_class, "lopo_iterations": P, "lopo_testable": ntest, "lopo_replicated": nrep,
                                     "lopo_same_direction": nsame, "lopo_effect_min": np.where(np.isfinite(emin), emin, np.nan), "lopo_effect_max": np.where(np.isfinite(emax), emax, np.nan)}, index=cand.index)
IT = pd.DataFrame(it); IT.to_csv(OUT / "a02_lopo_iterations.tsv", sep="\t", index=False)
summ = []
for label, g in IT.groupby("analysis", sort=False):
    b = g.iloc[0]; l = g.iloc[1:]; s = site_rows[label]; sd = s[dec.to_numpy()]; bt = sd.full_class.ne("not_testable") & sd.full_class.ne("outside_family"); br = sd.full_class.isin(fu.REP)
    rel = (sd.lopo_effect_max - sd.lopo_effect_min) / sd.full_effect.abs()
    summ.append({"analysis": label, "baseline_testable_decreases": int(b.testable_decreases), "baseline_replicated_decreases": int(b.replicated_decreases),
                 "lopo_replicated_min": int(l.replicated_decreases.min()), "lopo_replicated_max": int(l.replicated_decreases.max()), "lopo_replicated_median": float(l.replicated_decreases.median()),
                 "lopo_testable_min": int(l.testable_decreases.min()), "lopo_testable_max": int(l.testable_decreases.max()),
                 "max_lost_testability_among_baseline_replicated": int(l.lost_testability.max()), "max_baseline_testable_now_untestable": int(l.baseline_testable_now_untestable.max()),
                 "max_lost_significance_still_testable": int(l.lost_significance_still_testable.max()), "max_gained": int(l.gained.max()),
                 "most_influential_patient": l.loc[l.replicated_decreases.idxmin(), "removed_patient"],
                 "baseline_replicated_sites_replicated_in_all_iterations": int((br & (sd.lopo_replicated == sd.lopo_iterations)).sum()),
                 "baseline_replicated_sites_replicated_in_ge90pct_iterations": int((br & (sd.lopo_replicated >= 0.9 * sd.lopo_iterations)).sum()),
                 "testable_sites_same_direction_in_all_testable_iterations": int((bt & (sd.lopo_same_direction == sd.lopo_testable)).sum()),
                 "replicated_sites_direction_stable": int((br & (sd.lopo_same_direction == sd.lopo_testable)).sum()),
                 "median_relative_effect_range_replicated": float(rel[br].median()), "max_relative_effect_range_replicated": float(rel[br].max()),
                 "baseline_replicated_increases": int(b.replicated_increases), "lopo_increases_min": int(l.replicated_increases.min()), "lopo_increases_max": int(l.replicated_increases.max())})
SUMM = pd.DataFrame(summ); SUMM.to_csv(OUT / "a02_lopo_summary.tsv", sep="\t", index=False); print(SUMM.T.to_string())
pd.concat([v.assign(analysis=k).reset_index() for k, v in site_rows.items()]).to_csv(OUT / "a02_lopo_sites.tsv.gz", sep="\t", index=False, compression="gzip")
PRIMARY = "primary (one-cohort t test, df n-1; BH over increases+decreases)"
prim = site_rows[PRIMARY]; REPL = prim.index[prim.full_class.isin(fu.REP) & dec.to_numpy()]; TESTD = prim.index[prim.full_class.ne("not_testable") & dec.to_numpy()]
say("primary_replicated_decreases", len(REPL)); say("primary_testable_decreases", len(TESTD))

# ------------------------------------------------ 3. per-patient summaries (corrected denominators)
cov = {S: pd.read_csv(D / f"processed/{S}/expression/covariates.tsv", sep="\t").set_index("sample") for S in ("discovery", "validation")}
SIGS = {"alveolar": "AGER EMP2 CLIC5 RTKN2 SFTPC SFTPA1 SFTPA2 SFTPD LAMP3".split(), "endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN".split(),
        "stromal": "COL1A1 COL1A2 COL3A1 DCN LUM FAP PDGFRB ACTA2 SPARC THY1 FN1 POSTN COL5A1 COL6A3 MMP2".split(),
        "immune": "PTPRC CD2 CD3D CD3E CD3G CD8A CD19 MS4A1 CD79A LCK ITGAL IL2RG CCL5 GZMB NKG7".split()}
COH = {"discovery": fu.Cohort("discovery", "LUAD", sites=list(DEC)), "validation": fu.Cohort("validation", "LUAD", sites=list(DEC))}
SETS = {"all 591 discovery decrease candidates": list(DEC), "318 validation-testable decrease candidates": list(TESTD), "replicated decrease candidates (selected on validation)": list(REPL)}
pp = []; legacy = {}
for S, c in COH.items():
    dy = c.dy(); df_ = c.dfrac(); pos = pd.Series(np.arange(len(c.sites)), index=c.sites)
    # legacy (D-050) formula reproduced: boolean of NaN comparison averaged over all sites
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); old = np.array([np.nanmean(dy[:, j] < 0) for j in range(dy.shape[1])])
    legacy[S] = old
    for nm, ids in SETS.items():
        ix = pos[ids].to_numpy()
        r = fu.patient_direction_summary(dy[ix], c.ct[ix], c.cn[ix], df_[ix])
        r.insert(0, "set", "discovery" if S == "discovery" else "validation"); r.insert(1, "site_set", nm); r.insert(2, "patient", c.patients); r.insert(3, "tumour", c.pairs.tumour.to_numpy()); r.insert(4, "normal", c.pairs.normal.to_numpy())
        r = r.rename(columns={"mean_change": "mean_dlogit", "median_change": "median_dlogit"})
        if nm.startswith("all"): r["legacy_frac_sites_decreased_D050"] = old
        pp.append(r)
PP = pd.concat(pp, ignore_index=True)
# covariate and signature changes
for S in ("discovery", "validation"):
    E = D / f"processed/{S}/expression"; cpm = pd.read_parquet(E / "log2cpm.parquet"); g = pd.read_csv(E / "genes.tsv", sep="\t"); sym = g.drop_duplicates("gene_name").set_index("gene_name").gene_id
    m = PP.set == ("discovery" if S == "discovery" else "validation"); cs = PP[m]; c = COH[S]; smp = list(c.pairs.tumour) + list(c.pairs.normal)
    for k, gl in SIGS.items():
        ids3 = [sym[x] for x in gl if x in sym.index]; X = cpm.loc[ids3, smp]; Z = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0).mean(0)
        PP.loc[m, f"d_{k}"] = Z[cs.tumour].to_numpy() - Z[cs.normal].to_numpy()
    for k, col in (("ADARB1", "ADARB1_log2cpm"), ("ADAR1", "ADAR_log2cpm"), ("AEI", "AEI_pct")):
        PP.loc[m, f"d_{k}"] = cov[S].loc[cs.tumour, col].to_numpy() - cov[S].loc[cs.normal, col].to_numpy()
PP.to_csv(OUT / "a02_luad_per_patient.tsv", sep="\t", index=False)
ps = []
for (st, nm), g in PP.groupby(["set", "site_set"], sort=False):
    v = g[g.n_finite > 0]; w = stats.wilcoxon(v.frac_decreasing - 0.5) if len(v) > 5 else None
    ps.append({"set": st, "site_set": nm, "patients": len(g), "patients_no_finite_site": int((g.n_finite == 0).sum()), "sites_in_set": int(g.n_sites_in_set.iloc[0]),
               "median_finite_sites": float(g.n_finite.median()), "min_finite_sites": int(g.n_finite.min()), "max_finite_sites": int(g.n_finite.max()),
               "median_frac_decreasing": float(v.frac_decreasing.median()), "iqr_frac_decreasing": "%.3f–%.3f" % tuple(np.percentile(v.frac_decreasing, [25, 75])),
               "min_frac_decreasing": float(v.frac_decreasing.min()), "max_frac_decreasing": float(v.frac_decreasing.max()),
               "patients_majority_decreasing": int((v.frac_decreasing > 0.5).sum()), "patients_ge_60pct": int((v.frac_decreasing >= 0.6).sum()), "patients_ge_75pct": int((v.frac_decreasing >= 0.75).sum()),
               "median_frac_decreasing_nonzero": float(v.frac_decreasing_nonzero.median()), "patients_majority_decreasing_nonzero": int((v.frac_decreasing_nonzero > 0.5).sum()),
               "median_n_zero": float(g.n_zero.median()), "patients_mean_dlogit_negative": int((v.mean_dlogit < 0).sum()), "patients_median_dlogit_negative": int((v.median_dlogit < 0).sum()),
               "patients_mean_dfrac_negative": int((v.mean_dfrac < 0).sum()), "patients_median_dfrac_negative": int((v.median_dfrac < 0).sum()),
               "median_of_patient_mean_dlogit": float(v.mean_dlogit.median()), "median_of_patient_median_dlogit": float(v.median_dlogit.median()),
               "median_of_patient_mean_dfrac": float(v.mean_dfrac.median()), "median_of_patient_median_dfrac": float(v.median_dfrac.median()),
               "wilcoxon_p_frac_vs_0.5": float(w.pvalue) if w else np.nan,
               "legacy_D050_median_frac": float(g.legacy_frac_sites_decreased_D050.median()) if "legacy_frac_sites_decreased_D050" in g and g.legacy_frac_sites_decreased_D050.notna().any() else np.nan,
               "legacy_D050_patients_majority": int((g.legacy_frac_sites_decreased_D050 > 0.5).sum()) if g.get("legacy_frac_sites_decreased_D050") is not None and g.legacy_frac_sites_decreased_D050.notna().any() else np.nan})
PS = pd.DataFrame(ps); PS.to_csv(OUT / "a02_luad_per_patient_summary.tsv", sep="\t", index=False); print(PS.T.to_string())
# does the mean depend on a subset of sites? share of the summed negative change carried by the top decile of sites, per patient
conc = []
for S, c in COH.items():
    dfr = c.dfrac()
    for j in range(dfr.shape[1]):
        v = dfr[:, j]; v = v[np.isfinite(v)]; neg = np.sort(v[v < 0])
        if len(v) < 20 or neg.size == 0: continue
        k = max(1, int(round(0.1 * len(v)))); conc.append({"set": S, "patient": c.patients[j], "finite": len(v), "share_of_negative_sum_from_top10pct_sites": float(neg[:k].sum() / neg.sum()),
                                                            "trimmed_mean_dfrac_10pct": float(stats.trim_mean(v, 0.1)), "median_dfrac": float(np.median(v)), "mean_dfrac": float(v.mean())})
CONC = pd.DataFrame(conc); CONC.to_csv(OUT / "a02_luad_per_patient_concentration.tsv", sep="\t", index=False)
say("concentration", CONC.groupby("set").agg(patients=("patient", "size"), median_share_top10pct=("share_of_negative_sum_from_top10pct_sites", "median"),
     trimmed_mean_negative=("trimmed_mean_dfrac_10pct", lambda x: int((x < 0).sum())), median_negative=("median_dfrac", lambda x: int((x < 0).sum()))).round(3).to_dict("index"))

# ------------------------------------------------ 4. ADARB1 change and composition (observational)
main = PP[PP.site_set.str.startswith("all")]
comp = []; mods = []
for st, cs in main.groupby("set", sort=False):
    cs = cs.reset_index(drop=True); n = len(cs)
    say(f"{st}_ADARB1", {"patients": n, "median_change": round(float(cs.d_ADARB1.median()), 3), "mean_change": round(float(cs.d_ADARB1.mean()), 3),
        "ci95_mean": [round(float(x), 3) for x in stats.t.interval(0.95, n - 1, cs.d_ADARB1.mean(), stats.sem(cs.d_ADARB1))], "patients_lower": int((cs.d_ADARB1 < 0).sum()),
        "wilcoxon_p": float(stats.wilcoxon(cs.d_ADARB1).pvalue), "median_change_ADAR1": round(float(cs.d_ADAR1.median()), 3), "wilcoxon_p_ADAR1": float(stats.wilcoxon(cs.d_ADAR1).pvalue)})
    y = cs.mean_dlogit.to_numpy()
    for k in ("ADARB1", "ADAR1", "AEI", "alveolar", "endothelial", "stromal", "immune"):
        x = cs[f"d_{k}"].to_numpy(); rho, p = stats.spearmanr(y, x); lo, hi = fu.boot_ci(lambda i: stats.spearmanr(y[i], x[i])[0], n)
        comp.append({"set": st, "outcome": "patient mean Δlogit over 591 decrease candidates", "variable": f"Δ{k}", "statistic": "Spearman rho", "estimate": rho, "ci95_low": lo, "ci95_high": hi, "p": p, "n": n})
    for a_, b_ in (("ADARB1", "endothelial"), ("ADARB1", "alveolar"), ("ADARB1", "stromal"), ("ADARB1", "immune"), ("endothelial", "alveolar")):
        x1, x2 = cs[f"d_{a_}"].to_numpy(), cs[f"d_{b_}"].to_numpy(); rho, p = stats.spearmanr(x1, x2); lo, hi = fu.boot_ci(lambda i: stats.spearmanr(x1[i], x2[i])[0], n)
        comp.append({"set": st, "outcome": f"Δ{a_}", "variable": f"Δ{b_}", "statistic": "Spearman rho", "estimate": rho, "ci95_low": lo, "ci95_high": hi, "p": p, "n": n})
    def partial(i, target, ctrl):
        d = cs.iloc[i]; rk = d[["mean_dlogit", f"d_{target}"] + [f"d_{c}" for c in ctrl]].rank().to_numpy(); X = np.column_stack([np.ones(len(rk))] + [rk[:, 2 + q] for q in range(len(ctrl))])
        res = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]; return float(np.corrcoef(res(rk[:, 0]), res(rk[:, 1]))[0, 1])
    for target, ctrl in (("ADARB1", ["endothelial", "alveolar"]), ("ADARB1", ["endothelial", "alveolar", "stromal", "immune"]), ("endothelial", ["ADARB1"]), ("alveolar", ["ADARB1"]),
                         ("endothelial", ["ADARB1", "alveolar"])):
        est = partial(np.arange(n), target, ctrl); lo, hi = fu.boot_ci(lambda i: partial(i, target, ctrl), n)
        comp.append({"set": st, "outcome": "patient mean Δlogit over 591 decrease candidates", "variable": f"Δ{target} | " + ", ".join("Δ" + c for c in ctrl), "statistic": "partial Spearman rho (rank residuals)",
                     "estimate": est, "ci95_low": lo, "ci95_high": hi, "p": np.nan, "n": n})
    import statsmodels.api as sm
    z = lambda v: (v - v.mean()) / v.std(ddof=1)
    for nm, vars_ in (("ΔADARB1 only", ["ADARB1"]), ("Δendothelial + Δalveolar", ["endothelial", "alveolar"]), ("ΔADARB1 + Δendothelial + Δalveolar", ["ADARB1", "endothelial", "alveolar"]),
                      ("ΔADARB1 + all four signatures", ["ADARB1", "endothelial", "alveolar", "stromal", "immune"])):
        X = sm.add_constant(np.column_stack([z(cs[f"d_{v}"].to_numpy()) for v in vars_])); f = sm.OLS(y, X).fit(); ci = f.conf_int()
        vif = [float(1 / (1 - sm.OLS(X[:, q + 1], np.delete(X, q + 1, 1)).fit().rsquared)) if len(vars_) > 1 else 1.0 for q in range(len(vars_))]
        for q, v in enumerate(["intercept"] + vars_):
            mods.append({"set": st, "model": nm, "term": v if v == "intercept" else f"Δ{v} (per SD)", "coef_dlogit": f.params[q], "ci95_low": ci[q, 0], "ci95_high": ci[q, 1], "p": f.pvalues[q],
                         "n": n, "r2": f.rsquared, "adj_r2": f.rsquared_adj, "df_resid": f.df_resid, "vif": np.nan if q == 0 else vif[q - 1]})
    # normal-lung cross-sectional: ADARB1 vs signature scores (is ADARB1 a marker of composition in normal tissue?)
COMP = pd.DataFrame(comp); COMP.to_csv(OUT / "a02_luad_composition_correlations.tsv", sep="\t", index=False); print(COMP.round(3).to_string())
MODS = pd.DataFrame(mods); MODS.to_csv(OUT / "a02_luad_composition_models.tsv", sep="\t", index=False); print(MODS.round(3).to_string())

# ------------------------------------------------ 5. cross-cancer comparison (selection-aware; exploratory)
dn = LU.loc[DEC]; PCTw = PCT.set_index(["site_id", "cancer"])
valL = TS["M0"].reindex(DEC); vok = (valL.n >= 10) & (valL.se > 0)
xc = []
def xrow(src, c, e, s_, n_, sigdec=None, siginc=None):
    ok = (n_ >= 10) & s_.notna() & (s_ > 0); e, s_, n_ = e[ok], s_[ok], n_[ok]
    if not ok.sum(): return
    pn = 2 * stats.t.sf(np.abs(e / s_), n_ - 1); qn = bh(pn)
    eL, sL = dn.disc_effect[ok], dn.disc_se[ok]; z = (eL - e) / np.sqrt(sL ** 2 + s_ ** 2); qz = bh(2 * stats.norm.sf(np.abs(z)))
    r = {"comparison_cancer": c, "data": src, "sites_testable": int(ok.sum()), "frac_negative": float((e < 0).mean()), "median_effect": float(e.median()),
         "q25_effect": float(e.quantile(0.25)), "q75_effect": float(e.quantile(0.75)), "nominal_decrease": int(((e < 0) & (pn < 0.05)).sum()), "nominal_increase": int(((e > 0) & (pn < 0.05)).sum()),
         "fdr05_decrease_within_these_sites": int(((e < 0) & (qn < 0.05)).sum()), "fdr05_increase_within_these_sites": int(((e > 0) & (qn < 0.05)).sum()),
         "median_LUAD_discovery_effect_same_sites": float(eL.median()), "interaction_LUADdisc_more_negative_fdr05": int(((z < 0) & (qz < 0.05)).sum())}
    k2 = ok & vok.reindex(ok.index).fillna(False)
    if k2.sum():
        e2, s2 = e.reindex(k2.index[k2]), s_.reindex(k2.index[k2]); eV, sV = valL.effect[k2], valL.se[k2]; z2 = (eV - e2) / np.sqrt(sV ** 2 + s2 ** 2); q2 = bh(2 * stats.norm.sf(np.abs(z2)))
        r.update({"sites_also_testable_in_LUAD_validation": int(k2.sum()), "median_LUAD_validation_effect_same_sites": float(eV.median()), "median_effect_comparison_same_sites": float(e2.median()),
                  "interaction_LUADval_more_negative_fdr05": int(((z2 < 0) & (q2 < 0.05)).sum()), "frac_LUADval_more_negative": float((eV < e2).mean())})
    if sigdec is not None: r["discovery_perCancer_FDR05_decrease_genomewide_family"] = int(sigdec); r["discovery_perCancer_FDR05_increase_genomewide_family"] = int(siginc)
    xc.append(r)
for c in ["BRCA", "HNSC", "KIRC", "LIHC", "STAD", "THCA"]:
    pc = PC.reindex(DEC); sig = PCT[(PCT.cancer == c) & (PCT.fdr_within_cancer < 0.05) & PCT.site_id.isin(DEC)]
    xrow("discovery", c, pc[f"{fu.M0}__{c}__effect"], pc[f"{fu.M0}__{c}__se"], pc[f"{fu.M0}__{c}__n"], (sig.effect < 0).sum(), (sig.effect > 0).sum())
for c in ["HNSC", "KIRC", "LIHC"]:
    pv = PV.reindex(DEC); xrow("validation cohort", c, pv[f"{fu.M0}__{c}__effect"], pv[f"{fu.M0}__{c}__se"], pv[f"{fu.M0}__{c}__n"])
XC = pd.DataFrame(xc); XC.to_csv(OUT / "a02_luad_cross_cancer.tsv", sep="\t", index=False); print(XC.round(3).T.to_string())
sigany = PCT[(PCT.cancer != "LUAD") & (PCT.fdr_within_cancer < 0.05) & PCT.site_id.isin(DEC)].merge(LU[["gene_name", "vep_Amino_acids", "recoding"]], left_on="site_id", right_index=True)
sigany.to_csv(OUT / "a02_luad_decrease_sites_significant_in_other_cancers.tsv", sep="\t", index=False)
say("LUADdec_sites_sig_decrease_other_cancer", {"sites_any": int(sigany[sigany.effect < 0].site_id.nunique()), "by_cancer": sigany[sigany.effect < 0].groupby("cancer").size().to_dict()})
say("LUADdec_sites_sig_increase_other_cancer", {"sites_any": int(sigany[sigany.effect > 0].site_id.nunique()), "by_cancer": sigany[sigany.effect > 0].groupby("cancer").size().to_dict()})
say("LUADdec_recoding_in_other_cancers", sigany[sigany.recoding.astype(bool)][["site_id", "gene_name", "cancer", "effect", "fdr_within_cancer"]].round(4).to_dict("records"))
# selection effect: discovery vs validation LUAD effect on the testable decrease candidates (winner's curse check)
tt = prim.loc[TESTD]; de = dn.disc_effect[TESTD]
say("selection_shrinkage", {"testable": len(TESTD), "median_disc_effect": round(float(de.median()), 3), "median_val_effect": round(float(tt.full_effect.median()), 3),
     "ratio_of_medians": round(float(tt.full_effect.median() / de.median()), 3), "slope_val_on_disc_through_origin": round(float((de * tt.full_effect).sum() / (de ** 2).sum()), 3),
     "median_disc_dfrac": round(float(dn.disc_dfrac[TESTD].median()), 4), "median_val_dfrac": round(float(dn.val_dfrac[TESTD].median()), 4)})
# LUSC (7 pairs; descriptive)
cv = cov["discovery"]; lus = cv[(cv.cancer_type == "LUSC") & ~cv.qc_excluded.astype(bool)]; pt = lus[lus.tumor_normal == "tumor"].patient_id; pn_ = lus[lus.tumor_normal == "normal"].patient_id
pairs = [(t_, n_) for p in sorted(set(pt) & set(pn_)) for t_ in pt.index[pt == p] for n_ in pn_.index[pn_ == p]]
Lg = pd.read_parquet(fu.NL / "gate3_level.parquet"); Cg = pd.read_parquet(fu.NL / "gate3_cov.parquet"); Ts, Ns = [a for a, b in pairs], [b for a, b in pairs]
k = (Cg.loc[DEC, Ts].to_numpy() >= 20) & (Cg.loc[DEC, Ns].to_numpy() >= 20); dd = np.where(k, fu.logit(Lg.loc[DEC, Ts].to_numpy()) - fu.logit(Lg.loc[DEC, Ns].to_numpy()), np.nan)
nm_ = np.isfinite(dd).sum(1); sel = nm_ >= 5
with np.errstate(invalid="ignore"):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); sm_ = np.nanmean(dd, 1)
lp = fu.patient_direction_summary(dd)
say("LUSC", {"pairs": len(pairs), "sites_ge5_pairs": int(sel.sum()), "frac_site_mean_negative": round(float((sm_[sel] < 0).mean()), 3), "median_site_mean_dlogit": round(float(np.median(sm_[sel])), 3),
             "binomial_ci95_frac_negative_sites_not_independent": [round(x, 3) for x in stats.binomtest(int((sm_[sel] < 0).sum()), int(sel.sum())).proportion_ci()],
             "per_patient_frac_decreasing": [round(float(x), 3) for x in lp.frac_decreasing], "per_patient_finite": lp.n_finite.tolist(), "patients_majority_decreasing": int((lp.frac_decreasing > 0.5).sum()),
             "median_dADARB1": round(float(np.median(cv.loc[Ts, "ADARB1_log2cpm"].to_numpy() - cv.loc[Ns, "ADARB1_log2cpm"].to_numpy())), 3)})
json.dump(log, open(OUT / "a02_log.json", "w"), indent=1, default=str)
