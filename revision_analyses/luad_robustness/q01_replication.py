#!/usr/bin/env python3
"""D-057 Family 1 (R1-R6): checks of the central LUAD replication claim. Plan §Family 1."""
import itertools, warnings
import numpy as np, pandas as pd
from scipy import stats
import qlib as q
from qlib import fu, CAND, DEC, DECM, LU, OUT, TS, UNIV, FLAG, rep, cstats, summarise
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q01"); t0 = q.now(); rng = np.random.default_rng(q.SEED)
co = fu.Cohort("validation", "LUAD", sites=list(CAND.index)); assert list(co.sites) == list(CAND.index)
NP = co.yt.shape[1]

# ---------------------------------------------------------------- R1 reproduction gate
R1 = {m: summarise(rep(cstats(co, m))) for m in ("M0", "M1", "PD1")}
log("R1", R1)
assert (R1["M0"]["testable"], R1["M0"]["replicated"], R1["M1"]["replicated"], R1["PD1"]["replicated"]) == (318, 196, 189, 166), "R1 gate failed"
assert R1["M0"]["same_direction"] == 296
q.ledger("R1", "P (gate)", "q01_replication.py", "done", "reproduced exactly: M0 196/318 (296 same direction), PR 189, PD 166", "q01_log.json", started=t0)

base = rep(cstats(co, "M0")); TEST = (base.val_cohorts_testable > 0).to_numpy() & DECM
de = LU.disc_effect.reindex(CAND.index).to_numpy()

def ratio_stats(r):
    t = (r.val_cohorts_testable > 0).to_numpy() & DECM; v = r.val_pooled_effect.to_numpy()
    return float(np.median(v[t]) / np.median(de[t])), float((de[t] * v[t]).sum() / (de[t] ** 2).sum())

# ---------------------------------------------------------------- R2 patient bootstrap
t1 = q.now(); B = 2000; rows = []
for b in range(B):
    idx = rng.integers(0, NP, NP); r = rep(cstats(co.keep(idx), "M0")); s = summarise(r); mr, sl = ratio_stats(r)
    rows.append({**s, "frac_replicated": s["replicated"] / max(s["testable"], 1), "frac_same_direction": s["same_direction"] / max(s["testable"], 1),
                 "ratio_of_medians": mr, "slope": sl})
BT = pd.DataFrame(rows); BT.to_csv(OUT / "q01_R2_bootstrap.tsv.gz", sep="\t", index=False, compression="gzip")
mr0, sl0 = ratio_stats(base)
pct = lambda c: [float(np.percentile(BT[c], 2.5)), float(np.percentile(BT[c], 97.5))]
cp = lambda k, n: [float(x) for x in stats.binomtest(k, n).proportion_ci(method="exact")]
R2 = {"replicated": 196, "testable": 318, "frac": 196 / 318, "boot_ci_replicated": pct("replicated"), "boot_ci_frac": pct("frac_replicated"),
      "boot_ci_testable": pct("testable"), "clopper_pearson_frac_sites_as_independent": cp(196, 318),
      "same_direction": 296, "frac_same_direction": 296 / 318, "boot_ci_frac_same_direction": pct("frac_same_direction"), "clopper_pearson_same_direction": cp(296, 318),
      "ratio_of_medians": mr0, "boot_ci_ratio_of_medians": pct("ratio_of_medians"), "slope_through_origin": sl0, "boot_ci_slope": pct("slope"), "B": B}
log("R2", R2)
q.ledger("R2", "P", "q01_replication.py", "done",
         f"replicated 196/318 (0.616); patient-bootstrap 95% CI {R2['boot_ci_replicated'][0]:.0f}-{R2['boot_ci_replicated'][1]:.0f} sites, fraction {R2['boot_ci_frac'][0]:.3f}-{R2['boot_ci_frac'][1]:.3f}; "
         f"direction 296/318, CI {R2['boot_ci_frac_same_direction'][0]:.3f}-{R2['boot_ci_frac_same_direction'][1]:.3f}; val/disc ratio of medians {mr0:.3f} ({R2['boot_ci_ratio_of_medians'][0]:.3f}-{R2['boot_ci_ratio_of_medians'][1]:.3f})",
         "q01_R2_bootstrap.tsv.gz", started=t1)

# ---------------------------------------------------------------- R3 leave-two-out and subsampling
t1 = q.now(); rows = []
for i, j in itertools.combinations(range(NP), 2):
    keep = [k for k in range(NP) if k not in (i, j)]; s = summarise(rep(cstats(co.keep(keep), "M0")))
    rows.append({"design": "leave-two-out", "k_pairs": NP - 2, "removed": f"{co.patients[i]},{co.patients[j]}", **s})
for k in (10, 15, 20, 24):
    for b in range(200):
        keep = np.sort(rng.choice(NP, k, replace=False)); s = summarise(rep(cstats(co.keep(keep), "M0")))
        rows.append({"design": "random subset", "k_pairs": k, "removed": "", **s})
R3 = pd.DataFrame(rows); R3.to_csv(OUT / "q01_R3_subsampling.tsv", sep="\t", index=False)
R3s = R3.groupby(["design", "k_pairs"]).agg(n=("replicated", "size"), rep_median=("replicated", "median"), rep_min=("replicated", "min"), rep_max=("replicated", "max"),
                                            rep_q025=("replicated", lambda x: np.percentile(x, 2.5)), rep_q975=("replicated", lambda x: np.percentile(x, 97.5)),
                                            testable_median=("testable", "median"), same_dir_median=("same_direction", "median")).reset_index()
R3s["rep_frac_of_testable_median"] = (R3.assign(f=R3.replicated / R3.testable).groupby(["design", "k_pairs"]).f.median()).to_numpy()
R3s.to_csv(OUT / "q01_R3_summary.tsv", sep="\t", index=False); log("R3", R3s.round(3).to_dict("records"))
r20 = R3s[(R3s.design == "random subset") & (R3s.k_pairs == 20)].iloc[0]
q.ledger("R3", "S", "q01_replication.py", "done", "leave-two-out replicated %d-%d (median %.0f); random 20 pairs median %.0f (95%% %.0f-%.0f); 10 pairs median %.0f" % (
    *R3s.loc[R3s.design == "leave-two-out", ["rep_min", "rep_max", "rep_median"]].iloc[0], r20.rep_median, r20.rep_q025, r20.rep_q975,
    R3s[(R3s.k_pairs == 10)].rep_median.iloc[0]), "q01_R3_*.tsv", started=t1)

# ---------------------------------------------------------------- R4 testability accounting
t1 = q.now()
cod = fu.Cohort("validation", "LUAD", sites=list(DEC))
both = (cod.mt & cod.mn).sum(1); edt = ((cod.lt >= 0.01) & cod.mt).sum(1); edn = ((cod.ln >= 0.01) & cod.mn).sum(1)
inU = UNIV["M0"][DECM]; nU = TS["M0"].n.reindex(DEC).to_numpy()
reason = np.where(inU & (nU >= 10), "testable", np.where(inU, "in validation universe, <10 pairs measurable in both samples",
         np.where((cod.mt.sum(1) < 10) | (cod.mn.sum(1) < 10), "not eligible in validation: <10 tumour or <10 normal libraries with >=20 reads",
                  np.where((edt < 10) | (edn < 10), "not eligible in validation: edited (>=0.01) in <10 measurable tumour or normal libraries", "not eligible in validation: other"))))
R4t = pd.DataFrame({"site_id": DEC, "reason": reason, "pairs_measurable_both": both, "tumour_libs_measurable": cod.mt.sum(1), "normal_libs_measurable": cod.mn.sum(1),
                    "tumour_libs_edited": edt, "normal_libs_edited": edn, "disc_effect": LU.loc[DEC, "disc_effect"].to_numpy(), "disc_dfrac": LU.loc[DEC, "disc_dfrac"].to_numpy(),
                    "disc_median_cov": LU.loc[DEC, "disc_median_cov"].to_numpy(), "disc_level_normal": LU.loc[DEC, "disc_mean_level_normal"].to_numpy(),
                    "region": LU.loc[DEC, "region"].to_numpy(), "repeat_class": LU.loc[DEC, "repeat_class"].to_numpy()})
R4t.to_csv(OUT / "q01_R4_testability.tsv", sep="\t", index=False)
assert (R4t.reason == "testable").sum() == 318
tt = R4t.reason == "testable"; cmp = []
for c in ("disc_effect", "disc_dfrac", "disc_median_cov", "disc_level_normal"):
    a, b = R4t.loc[tt, c], R4t.loc[~tt, c]; cmp.append({"variable": c, "median_testable": float(a.median()), "median_untestable": float(b.median()), "test": "Mann-Whitney", "p": float(stats.mannwhitneyu(a, b).pvalue)})
for c in ("region", "repeat_class"):
    ct = pd.crosstab(R4t[c].fillna("NA"), tt); cmp.append({"variable": c, "median_testable": np.nan, "median_untestable": np.nan, "test": "chi-square", "p": float(stats.chi2_contingency(ct)[1]),
                                                          "detail": "; ".join(f"{k}: {int(v[True])}/{int(v.sum())} testable" for k, v in ct.iterrows())})
CMP = pd.DataFrame(cmp); CMP["bh"] = q.bh(CMP.p); CMP.to_csv(OUT / "q01_R4_testable_vs_untestable.tsv", sep="\t", index=False)
log("R4_reasons", R4t.reason.value_counts().to_dict()); log("R4_compare", CMP.round(4).to_dict("records"))
q.ledger("R4", "D/S", "q01_replication.py", "done", "; ".join(f"{k}: {v}" for k, v in R4t.reason.value_counts().items()), "q01_R4_*.tsv", started=t1)

# ---------------------------------------------------------------- R5 breadth within patients
t1 = q.now()
loc = fu.locus_ids(LU.loc[DEC, ["chrom", "pos"]]); lead = set(fu.lead_sites(LU.loc[DEC].assign(locus=loc), "locus", "disc_p", "disc_effect"))
flag = FLAG.reindex(DEC).to_numpy(); islead = np.array([s in lead for s in DEC]); locv = loc.to_numpy()
rows = []; brng = np.random.default_rng(q.SEED)
for S, setname in (("discovery", "discovery"), ("validation", "validation")):
    c = fu.Cohort(S, "LUAD", sites=list(DEC))
    for thr in (20, 30, 50):
        ok = (c.ct >= thr) & (c.cn >= thr); d = np.where(ok, fu.logit(c.lt) - fu.logit(c.ln), np.nan)
        for sub, m in (("all 591", np.ones(len(DEC), bool)), ("no technical or mapping flag", ~flag), ("one lead site per 1-kb locus", islead)):
            if thr != 20 and sub != "all 591": continue
            dd = d[m]; lv = locv[m]; ul = np.unique(lv); grp = [np.where(lv == u)[0] for u in ul]
            for j in range(dd.shape[1]):
                v = dd[:, j]; fin = np.isfinite(v)
                if fin.sum() == 0: continue
                fr = float((v[fin] < 0).mean()); nz = v[fin & (v != 0)]
                bs = []
                for _ in range(1000):
                    pick = np.concatenate([grp[i] for i in brng.integers(0, len(grp), len(grp))]); w = v[pick]; w = w[np.isfinite(w)]
                    if w.size: bs.append((w < 0).mean())
                rows.append({"set": setname, "min_reads": thr, "site_subset": sub, "patient": c.patients[j], "finite": int(fin.sum()), "frac_lower": fr,
                             "frac_lower_nonzero": float((nz < 0).mean()) if nz.size else np.nan, "ci_low": float(np.percentile(bs, 2.5)), "ci_high": float(np.percentile(bs, 97.5)),
                             "mean_dlogit": float(v[fin].mean())})
R5 = pd.DataFrame(rows); R5.to_csv(OUT / "q01_R5_breadth_per_patient.tsv", sep="\t", index=False)
R5s = R5.groupby(["set", "min_reads", "site_subset"], sort=False).agg(patients=("patient", "size"), median_finite=("finite", "median"), min_finite=("finite", "min"),
        median_frac=("frac_lower", "median"), majority=("frac_lower", lambda x: int((x > 0.5).sum())), lower_ci_above_half=("ci_low", lambda x: int((x > 0.5).sum())),
        majority_nonzero=("frac_lower_nonzero", lambda x: int((x > 0.5).sum())), mean_negative=("mean_dlogit", lambda x: int((x < 0).sum()))).reset_index()
R5s.to_csv(OUT / "q01_R5_breadth_summary.tsv", sep="\t", index=False); log("R5", R5s.to_dict("records"))
v20 = R5s[(R5s.set == "validation") & (R5s.min_reads == 20) & (R5s.site_subset == "all 591")].iloc[0]
v50 = R5s[(R5s.set == "validation") & (R5s.min_reads == 50)].iloc[0]
q.ledger("R5", "S", "q01_replication.py", "done", f"validation: majority lower {v20.majority}/27 at >=20 reads (locus-bootstrap lower bound >0.5 in {v20.lower_ci_above_half}); at >=50 reads {v50.majority}/27 ({v50.lower_ci_above_half})",
         "q01_R5_*.tsv", started=t1)

# ---------------------------------------------------------------- R6 technical tumour-normal differences
t1 = q.now(); rows = []; corr = []
for S, setname in (("discovery", "discovery"), ("validation", "validation")):
    cv = pd.read_csv(q.D / f"processed/{S}/expression/covariates.tsv", sep="\t").set_index("sample")
    ms = pd.read_csv(q.MAT[S] / "matrix_summary.tsv", sep="\t").set_index("sample")
    P = pd.read_csv(q.R49 / f"r03_pairs_{S}.tsv", sep="\t"); P = P[P.cancer == "LUAD"]
    met = {"log10 usable read pairs": cv.log10_pairs, "duplicate fraction": cv.dup_fraction, "AEI signal-to-noise": cv.AEI_SNR, "measurable union sites (>=20 reads)": np.log10(ms.measurable)}
    pr = []
    for k, ser in met.items():
        d = ser.loc[P.tumour].to_numpy() - ser.loc[P.normal].to_numpy()
        pr.append({"set": setname, "metric": k, "pairs": len(d), "median_tumour_minus_normal": float(np.median(d)), "tumour_higher": int((d > 0).sum()), "p_wilcoxon": float(stats.wilcoxon(d).pvalue)})
    pr = pd.DataFrame(pr); pr["bh_within_set"] = q.bh(pr.p_wilcoxon); rows.append(pr)
    c = fu.Cohort(S, "LUAD", sites=list(DEC)); y = np.nanmean(c.dy(), 0)
    for k in ("log10 usable read pairs", "measurable union sites (>=20 reads)"):
        d = met[k].loc[P.tumour].to_numpy() - met[k].loc[P.normal].to_numpy(); rho, p = stats.spearmanr(y, d)
        corr.append({"set": setname, "outcome": "patient mean Δlogit (591)", "variable": "Δ" + k, "rho": rho, "p": p, "n": len(y)})
R6 = pd.concat(rows); R6.to_csv(OUT / "q01_R6_technical_pairs.tsv", sep="\t", index=False)
R6c = pd.DataFrame(corr); R6c.to_csv(OUT / "q01_R6_technical_correlations.tsv", sep="\t", index=False)
log("R6", R6.round(4).to_dict("records")); log("R6_corr", R6c.round(3).to_dict("records"))
vv = R6[R6.set == "validation"]
q.ledger("R6", "S", "q01_replication.py", "done", "validation T-N: " + "; ".join(f"{r.metric} median {r.median_tumour_minus_normal:+.3f} (BH {r.bh_within_set:.2g})" for r in vv.itertuples()) +
         " | " + "; ".join(f"{r.set} rho(mean Δlogit,{r.variable})={r.rho:.2f}" for r in R6c.itertuples()), "q01_R6_*.tsv", started=t1)
log.save()
