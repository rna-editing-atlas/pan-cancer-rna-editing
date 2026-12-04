#!/usr/bin/env python3
"""D-062 B3: targeted technical sensitivity analyses for GSE140343 (plan §3 B3, amendment A1). Frozen procedure P throughout
(fu_lib / vlib unchanged); only the input data or the BH family change as stated per analysis.
Needs n01 outputs (library covariates)."""
import itertools, copy, warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats as ss
import nlib as n
from nlib import v, fu, CAND, DECM

warnings.simplefilter("ignore", RuntimeWarning)
log = n.Log("n02"); t0 = n.now(); rng = np.random.default_rng(n.SEED)
co = v.CohortData("GSE140343", sites=list(CAND.index)); P = len(co.pairs)
assert list(co.sites) == list(CAND.index)
r140 = pd.read_csv(n.V61 / "V1_site_results.tsv.gz", sep="\t", index_col=0).reindex(CAND.index)
tst = (r140.testability == "testable").to_numpy(); m = tst & DECM
S, _, r87, r7 = n.frozen_sets()


def summ(r, mask=DECM):
    x = v.summarise(r, mask); t = (r.val_cohorts_testable > 0).to_numpy() & mask
    x["fraction"] = x["replicated"] / x["testable"] if x["testable"] else np.nan
    x["same_direction_fraction"] = x["same_direction"] / x["testable"] if x["testable"] else np.nan
    x["median_effect"] = float(np.nanmedian(r.val_LUAD_effect.to_numpy()[t])) if t.any() else np.nan
    return x


def run(c, family=None, model="M0"):
    return summ(v.rep({"LUAD": v.stats(c, model)}, family=family))


base = run(co); log("primary_reproduced", base)
assert base["replicated"] == 395 and base["testable"] == 481
res = {"primary": base}

# ---------------------------------------------------------------------------------------- B3a coverage-matched thinning
M = v.COHORTS["GSE140343"][0]
allsites = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id
ix = pd.Index(allsites).get_indexer(CAND.index)
Ed = pq.read_table(M / "edited_wide.parquet", columns=sorted(set(co.pairs.tumour) | set(co.pairs.normal))).to_pandas().iloc[ix]
et = Ed[co.pairs.tumour].to_numpy(float); en = Ed[co.pairs.normal].to_numpy(float)
chk = np.where(co.ct > 0, et / np.where(co.ct > 0, co.ct, 1), np.nan)
assert np.nanmax(np.abs(np.where(co.ct >= 20, chk - co.lt, 0))) < 1e-4, "level != edited/reads"
thin = []
for b in range(20):
    g = np.random.default_rng(n.SEED + b)
    ct, cn = np.maximum(co.ct, 0), np.maximum(co.cn, 0); mn_ = np.minimum(ct, cn)
    e_t, e_n = np.maximum(et, 0), np.maximum(en, 0)
    big_t = ct > cn
    ok = mn_ > 0
    tt = e_t.copy(); nn = e_n.copy()
    sel = ok & big_t; tt[sel] = g.hypergeometric(e_t[sel].astype(int), (ct - e_t)[sel].astype(int), mn_[sel].astype(int))
    sel = ok & ~big_t & (cn > ct); nn[sel] = g.hypergeometric(e_n[sel].astype(int), (cn - e_n)[sel].astype(int), mn_[sel].astype(int))
    c2 = copy.copy(co)
    c2.ct = mn_; c2.cn = mn_.copy()
    c2.lt = np.where(ok, tt / np.where(ok, mn_, 1), np.nan); c2.ln = np.where(ok, nn / np.where(ok, mn_, 1), np.nan)
    c2.mt = c2.ct >= v.MIN_READS; c2.mn = c2.cn >= v.MIN_READS
    c2.yt = np.where(c2.mt, fu.logit(c2.lt), np.nan); c2.yn = np.where(c2.mn, fu.logit(c2.ln), np.nan)
    thin.append(run(c2))
TH = pd.DataFrame(thin); TH.to_csv(n.OUT / "n02_B3a_thinning_replicates.tsv", sep="\t", index=False)
res["B3a_coverage_matched"] = {"replicates": 20, **{k: [float(TH[k].median()), float(TH[k].min()), float(TH[k].max())]
                               for k in ("testable", "replicated", "fraction", "same_direction_fraction", "median_effect")}}
log("B3a", res["B3a_coverage_matched"])

# ---------------------------------------------------------------------------------------- B3b consistently measurable
both = (co.mt & co.mn).sum(1)
fam = pd.Series(both >= int(np.ceil(0.8 * P)), index=CAND.index)
r = v.rep({"LUAD": v.stats(co, "M0")}, family=fam); res["B3b_measurable_80pct"] = summ(r, DECM & fam.to_numpy())
res["B3b_measurable_80pct"]["min_pairs"] = int(np.ceil(0.8 * P)); log("B3b", res["B3b_measurable_80pct"])

# ---------------------------------------------------------------------------------------- B3c >=50 reads
c50 = v.CohortData("GSE140343", sites=list(CAND.index), min_reads=50); res["B3c_min_reads_50"] = run(c50); log("B3c", res["B3c_min_reads_50"])
del c50

# ---------------------------------------------------------------------------------------- B3e technical covariates
LC = pd.read_csv(n.OUT / "n01_library_covariates.tsv", sep="\t", index_col=0)
LC = LC.join(pd.read_csv(n.OUT / "n01b_fragment_length.tsv", sep="\t", index_col=0)[["frag_unspliced_median"]])      # A3
d = co.dy()[m]; pm = np.nanmean(d, 0)
COV = {"duplicate_fraction": "duplicate_fraction", "unique_mapped_pct": "star_unique_mapped_pct", "mismatch_rate_pct": "star_mismatch_rate_pct",
       "nofeature_frac": "nofeature_frac", "mito_frac": "mito_frac", "insert_median": "insert_median", "measurable_sites": "measurable",
       "frag_unspliced_median (A3)": "frag_unspliced_median"}
rows = []
for k, c in COV.items():
    dx = LC.loc[co.pairs.tumour, c].to_numpy(float) - LC.loc[co.pairs.normal, c].to_numpy(float)
    rho, p = ss.spearmanr(pm, dx); rows.append({"covariate_difference": k, "spearman_rho": rho, "p": p})
dx = np.log10(LC.loc[co.pairs.tumour, "usable_read_pairs_after_filters"].to_numpy(float)) - np.log10(LC.loc[co.pairs.normal, "usable_read_pairs_after_filters"].to_numpy(float))
rho, p = ss.spearmanr(pm, dx); rows.append({"covariate_difference": "log10_usable_pairs", "spearman_rho": rho, "p": p})
E1 = pd.DataFrame(rows); E1["bh_within_B3e"] = fu.bh(E1.p.to_numpy()); E1.to_csv(n.OUT / "n02_B3e_patient_correlations.tsv", sep="\t", index=False)
log("B3e_i", E1.round(4).to_dict("records"))
ddup = np.abs(LC.loc[co.pairs.tumour, "duplicate_fraction"].to_numpy() - LC.loc[co.pairs.normal, "duplicate_fraction"].to_numpy())
small = np.argsort(ddup)[:25]; e2 = run(co.keep(small))
rand = np.array([run(co.keep(np.sort(rng.choice(P, 25, replace=False))))["replicated"] for _ in range(2000)])
e2["random25_median"] = float(np.median(rand)); e2["random25_ci"] = np.percentile(rand, [2.5, 97.5]).tolist()
e2["percentile_vs_random25"] = float((rand <= e2["replicated"]).mean()); e2["max_abs_ddup_in_subset"] = float(ddup[small].max())
res["B3e_ii_smallest_ddup_25"] = e2; log("B3e_ii", e2)
pd.DataFrame({"replicated": rand}).to_csv(n.OUT / "n02_B3e_random25.tsv.gz", sep="\t", index=False, compression="gzip")
q03 = pd.read_csv(n.ROOT / "results/qc/gse140343/gate_results.tsv", sep="\t")
q03 = set(q03[(q03.gate == "Q03") & (q03.status == "FAIL")]["sample"])
keep = np.where(~co.pairs.normal.isin(q03).to_numpy())[0]
e3 = run(co.keep(keep)); e3["pairs"] = len(keep); e3["excluded_normals"] = sorted(q03); res["B3e_iii_without_Q03_fail"] = e3; log("B3e_iii", e3)

# ---------------------------------------------------------------------------------------- B3f matched background
ANN = pd.read_csv(n.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "region", "repeat_class"]).set_index("site_id")
bg_sites = [s for s in co.universe if s not in set(CAND.index)]
bg = v.CohortData("GSE140343", sites=bg_sites)
sb = fu.stats_m0(bg.dy()); sb.index = bg.sites; okb = (sb.n >= fu.N_MIN).to_numpy()
def feats(c, mask):
    lvl = np.nanmean(np.where(c.mn, c.ln, np.nan), 1); cov = np.nanmedian(np.where((c.ct > 0) & (c.cn > 0), (c.ct + c.cn) / 2, np.nan), 1)
    a = ANN.reindex(c.sites)
    rc = np.where(a.repeat_class.to_numpy() == "Alu", "Alu", "nonAlu")
    rg = a.region.to_numpy(); rg = np.where(np.isin(rg, ["CDS", "UTR3", "intron"]), rg, "other")
    return pd.DataFrame({"site_id": c.sites, "level_N": lvl, "cov": cov, "rep": rc, "reg": rg})[mask]
FD = feats(co, m); FB = feats(bg, okb)
allf = pd.concat([FD, FB]); qs_l = np.nanquantile(allf.level_N, np.linspace(0, 1, 11)); qs_c = np.nanquantile(allf["cov"], np.linspace(0, 1, 11))
for F in (FD, FB):
    F["dl"] = np.clip(np.searchsorted(qs_l, F.level_N, side="right") - 1, 0, 9); F["dc"] = np.clip(np.searchsorted(qs_c, F["cov"], side="right") - 1, 0, 9)
    F["stratum"] = F.rep + "|" + F.reg + "|" + F.dl.astype(str) + "|" + F.dc.astype(str)
FD.to_csv(n.OUT / "n02_B3f_decrease_strata.tsv.gz", sep="\t", index=False, compression="gzip")
FB.to_csv(n.OUT / "n02_B3f_background_strata.tsv.gz", sep="\t", index=False, compression="gzip")
dyB = pd.DataFrame(bg.dy(), index=bg.sites); dyD = pd.DataFrame(co.dy(), index=co.sites)


def matched(setmask, tag):
    F = FD[FD.site_id.isin(CAND.index[setmask])]
    pool = {s: list(g.site_id) for s, g in FB.groupby("stratum")}
    g = np.random.default_rng(n.SEED); used = set(); match = []
    for _, r_ in F.sample(frac=1, random_state=n.SEED).iterrows():
        cands = [x for x in pool.get(r_.stratum, []) if x not in used]
        pick = list(g.choice(cands, min(5, len(cands)), replace=False)) if cands else []
        used.update(pick); match += [(r_.site_id, x) for x in pick]
    MT = pd.DataFrame(match, columns=["decrease", "background"])
    dsites = MT.decrease.unique(); bsites = MT.background.unique()
    A = dyD.loc[dsites].to_numpy(); B = dyB.loc[bsites].to_numpy()
    per = np.nanmean(A, 0) - np.nanmean(B, 0)
    w = ss.wilcoxon(per)
    eD = np.nanmean(A, 1); eB = np.nanmean(B, 1); site_diff = np.nanmedian(eD) - np.nanmedian(eB)
    boot = []
    for _ in range(2000):
        i = g.integers(0, P, P); boot.append(np.nanmedian(np.nanmean(A[:, i], 1)) - np.nanmedian(np.nanmean(B[:, i], 1)))
    out = {"set": tag, "decreases_matched": int(len(dsites)), "decreases_in_set_testable": int(len(F)), "background_sites": int(len(bsites)),
           "patients_decrease_below_background": int((per < 0).sum()), "patients": int(np.isfinite(per).sum()),
           "median_patient_difference": float(np.nanmedian(per)), "wilcoxon_p": float(w.pvalue),
           "median_site_effect_decreases": float(np.nanmedian(eD)), "median_site_effect_matched_background": float(np.nanmedian(eB)),
           "site_median_difference": float(site_diff), "site_median_difference_boot_ci": np.percentile(boot, [2.5, 97.5]).tolist()}
    MT.to_csv(n.OUT / f"n02_B3f_matches_{tag}.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame({"patient": co.patients, "difference": per}).to_csv(n.OUT / f"n02_B3f_per_patient_{tag}.tsv", sep="\t", index=False)
    return out
B3f = [matched(m, "testable_decreases"), matched(m & CAND.index.isin(S["R420"]), "R420"), matched(m & CAND.index.isin(S["R172"]), "R172")]
res["B3f_matched_background"] = B3f; log("B3f", B3f)
pd.DataFrame(B3f).to_csv(n.OUT / "n02_B3f_summary.tsv", sep="\t", index=False)
del bg, dyB

# ---------------------------------------------------------------------------------------- B3g leave-two-out
l2 = np.array([run(co.keep(np.delete(np.arange(P), [i, j])))["replicated"] for i, j in itertools.combinations(range(P), 2)])
res["B3g_leave_two_out"] = {"combinations": len(l2), "min": int(l2.min()), "median": float(np.median(l2)), "max": int(l2.max())}; log("B3g", res["B3g_leave_two_out"])

# ---------------------------------------------------------------------------------------- B3h three-cohort concordance
e140 = r140.val_LUAD_effect.to_numpy(); e87 = r87.val_LUAD_effect.to_numpy(); t87 = (r87.val_cohorts_testable > 0).to_numpy()
dis = n.DISC.to_numpy(); m3 = m & t87
R420m = CAND.index.isin(S["R420"])
res["B3h_three_cohort"] = {"decreases_testable_both_validations": int(m3.sum()),
    "negative_in_all_three": int((m3 & (dis < 0) & (e87 < 0) & (e140 < 0)).sum()),
    "rho_discovery_GSE87340": float(ss.spearmanr(dis[m3], e87[m3])[0]), "rho_discovery_GSE140343": float(ss.spearmanr(dis[m3], e140[m3])[0]),
    "rho_GSE87340_GSE140343": float(ss.spearmanr(e87[m3], e140[m3])[0]),
    "R420_negative_GSE87340_of_testable": [int((R420m & t87 & (e87 < 0)).sum()), int((R420m & t87).sum())],
    "R420_negative_GSE140343_of_testable": [int((R420m & tst & (e140 < 0)).sum()), int((R420m & tst).sum())]}
log("B3h", res["B3h_three_cohort"])

# ---------------------------------------------------------------------------------------- B3i bias-strength sensitivity (A1)
s0 = v.stats(co, "M0")
def rep_shift(b=0.0, f=0.0):
    s = s0.copy(); dm = s.index.isin(CAND.index[DECM])
    s.loc[dm, "effect"] = s.loc[dm, "effect"] * (1 - f) + b
    return summ(v.rep({"LUAD": s}))
grid_b = np.round(np.arange(0, 2.001, 0.01), 3); Bb = pd.DataFrame([{"b": b, **rep_shift(b=b)} for b in grid_b])
grid_f = np.round(np.arange(0, 1.001, 0.01), 3); Bf = pd.DataFrame([{"f": f, **rep_shift(f=f)} for f in grid_f])
Bb.to_csv(n.OUT / "n02_B3i_uniform_shift.tsv", sep="\t", index=False); Bf.to_csv(n.OUT / "n02_B3i_attenuation.tsv", sep="\t", index=False)
first = lambda T, col, thr: float(T[T.fraction < thr][col].min()) if (T.fraction < thr).any() else None
res["B3i_bias_strength"] = {"b50": first(Bb, "b", 0.5), "b25": first(Bb, "b", 0.25), "b0": float(Bb[Bb.replicated == 0].b.min()) if (Bb.replicated == 0).any() else None,
    "f50": first(Bf, "f", 0.5), "f25": first(Bf, "f", 0.25),
    "reference_T1_background_median_shift": 0.064, "reference_matched_background_site_median": B3f[0]["median_site_effect_matched_background"],
    "median_testable_decrease_effect": base["median_effect"]}
log("B3i", res["B3i_bias_strength"])

log("results", res); log.save()
n.ledger("N02", "B3", "n02_b3_sensitivity.py", "done",
         f"B3a {res['B3a_coverage_matched']['replicated'][0]:.0f}/{res['B3a_coverage_matched']['testable'][0]:.0f}; B3b {res['B3b_measurable_80pct']['replicated']}/{res['B3b_measurable_80pct']['testable']}; "
         f"B3c {res['B3c_min_reads_50']['replicated']}/{res['B3c_min_reads_50']['testable']}; B3f patients below bg {B3f[0]['patients_decrease_below_background']}/{B3f[0]['patients']}; "
         f"L2O {res['B3g_leave_two_out']['min']}-{res['B3g_leave_two_out']['max']}; b50 {res['B3i_bias_strength']['b50']}; f50 {res['B3i_bias_strength']['f50']}",
         "n02_*", started=t0)
