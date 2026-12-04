#!/usr/bin/env python3
"""D-061 V1-V7, T1-T5, C1 for one cohort (plan §4-§5). Usage: v01_validation.py <cohort> [--null-signflip] [--tag TAG]
<cohort> = GSE140343 (the analysis) or GSE87340 (dry run: V1 must reproduce 196/318).
--null-signflip: synthetic null dry run (each patient's tumour/normal labels swapped with probability 1/2, seed fixed);
                 replicated counts must collapse. Dry-run outputs carry the tag and are never used as results."""
import sys, argparse, warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats as ss
import vlib as v
from vlib import fu, CAND, DECM, DEC, DISC

warnings.simplefilter("ignore", RuntimeWarning)
ap = argparse.ArgumentParser(); ap.add_argument("cohort"); ap.add_argument("--null-signflip", action="store_true"); ap.add_argument("--tag", default="")
ap.add_argument("--boot", type=int, default=2000)
a = ap.parse_args(); TAG = a.tag or (a.cohort + ("_nullflip" if a.null_signflip else ""))
log = v.Log(f"v01_{TAG}"); OUT = v.OUT / TAG; OUT.mkdir(exist_ok=True); t0 = v.now()
rng = np.random.default_rng(v.SEED)


def flip(co, seed=v.SEED):
    """Synthetic null: swap tumour/normal of a random half of the patients (labels only)."""
    f = np.random.default_rng(seed).random(len(co.pairs)) < 0.5
    for x, y in (("lt", "ln"), ("ct", "cn"), ("mt", "mn"), ("yt", "yn")):
        A, B = getattr(co, x).copy(), getattr(co, y).copy(); A[:, f], B[:, f] = getattr(co, y)[:, f], getattr(co, x)[:, f]; setattr(co, x, A); setattr(co, y, B)
    ct, cn = co.cov_t.copy(), co.cov_n.copy(); ct.iloc[f], cn.iloc[f] = co.cov_n.iloc[f].to_numpy(), co.cov_t.iloc[f].to_numpy(); co.cov_t, co.cov_n = ct, cn
    return co


co = v.CohortData(a.cohort, sites=list(CAND.index))
if a.null_signflip: co = flip(co)
P = len(co.pairs)
log("cohort", {"name": a.cohort, "pairs": P, "excluded": co.excluded, "tumours": len(co.group["tumor"]), "normals": len(co.group["normal"]),
               "universe_sites": len(co.universe), "candidates_in_universe": int(co.in_univ.sum()), "decreases_in_universe": int((co.in_univ & DECM).sum())})

# ------------------------------------------------------------------------------------------------ V1 primary
s0 = v.stats(co, "M0"); r0 = v.rep({"LUAD": s0}); S0 = v.summarise(r0); Si = v.summarise(r0, ~DECM)
tst = (r0.val_cohorts_testable > 0).to_numpy()
reason = np.where(~co.in_univ, "outside cohort universe", np.where(~tst, "fewer than 10 pairs with >=20 reads", "testable"))
k, n = S0["replicated"], S0["testable"]
ci = ss.binomtest(k, n).proportion_ci(method="exact") if n else None
eff = r0.val_LUAD_effect.to_numpy(); dis = DISC.to_numpy()
m = tst & DECM
V1 = {"decreases": int(DECM.sum()), "testable": n, "replicated": k, "fraction": k / n if n else np.nan,
      "fraction_exact_ci": [ci.low, ci.high] if ci else None, "same_direction": S0["same_direction"],
      "untestable_outside_universe": int(((reason == "outside cohort universe") & DECM).sum()),
      "untestable_low_pairs": int(((reason == "fewer than 10 pairs with >=20 reads") & DECM).sum()),
      "median_effect_testable": float(np.nanmedian(eff[m])), "median_effect_replicated": float(np.nanmedian(eff[r0.replicated.to_numpy() & DECM])),
      "median_ratio_to_discovery": float(np.nanmedian(eff[m] / dis[m])), "slope_origin_vs_discovery": float(np.nansum(eff[m] * dis[m]) / np.nansum(dis[m] ** 2)),
      "median_pairs_testable": float(np.nanmedian(r0.val_LUAD_n.to_numpy()[m])),
      "increases": {"testable": Si["testable"], "replicated": Si["replicated"], "same_direction": Si["same_direction"]}}
log("V1", V1)
site = r0.copy(); site.insert(0, "candidate", np.where(DECM, "decrease", "increase")); site["testability"] = reason; site["discovery_effect"] = dis
site.to_csv(OUT / "V1_site_results.tsv.gz", sep="\t", compression="gzip")

# ------------------------------------------------------------------------------------------------ V2 bootstrap
def rep_count(c, model="M0", mask=DECM):
    r = v.rep({"LUAD": v.stats(c, model)}); return v.summarise(r, mask)
bs = []
for b in range(a.boot):
    i = rng.integers(0, P, P); x = rep_count(co.keep(i)); bs.append([x["replicated"], x["testable"], x["same_direction"]])
bs = np.array(bs, float); frac = bs[:, 0] / np.maximum(bs[:, 1], 1)
V2 = {"B": a.boot, "replicated_ci": np.percentile(bs[:, 0], [2.5, 97.5]).tolist(), "fraction_ci": np.percentile(frac, [2.5, 97.5]).tolist(),
      "same_direction_fraction_ci": np.percentile(bs[:, 2] / np.maximum(bs[:, 1], 1), [2.5, 97.5]).tolist(), "median_replicated": float(np.median(bs[:, 0]))}
log("V2", V2); pd.DataFrame(bs, columns=["replicated", "testable", "same_direction"]).to_csv(OUT / "V2_bootstrap.tsv.gz", sep="\t", index=False, compression="gzip")

# pre-stated reading (plan §4)
reading = ("supports generalisation" if V1["fraction"] >= 0.5 and V2["fraction_ci"][0] > 0.25 else
           "indicates cohort dependence" if V1["fraction"] < 0.25 else "partial")
log("READING", reading)

# ------------------------------------------------------------------------------------------------ V3 LOPO
lopo = [rep_count(co.keep(np.delete(np.arange(P), j)))["replicated"] for j in range(P)]
V3 = {"min": int(min(lopo)), "max": int(max(lopo)), "median": float(np.median(lopo))}; log("V3", V3)
pd.DataFrame({"left_out": co.patients, "replicated_decreases": lopo}).to_csv(OUT / "V3_lopo.tsv", sep="\t", index=False)

# ------------------------------------------------------------------------------------------------ V4 per-patient breadth
d = co.dy()[m]
pp = fu.patient_direction_summary(d, co.ct[m], co.cn[m]); pp.insert(0, "patient", co.patients)
gt = int((pp.frac_decreasing > 0.5).sum()); npat = int(pp.frac_decreasing.notna().sum())
V4 = {"patients_frac_gt_0.5": gt, "patients": npat, "sign_test_p_one_sided": float(ss.binomtest(gt, npat, 0.5, alternative="greater").pvalue),
      "median_frac_decreasing": float(pp.frac_decreasing.median()), "median_sites_per_patient": float(pp.n_finite.median())}
log("V4", V4); pp.to_csv(OUT / "V4_per_patient.tsv", sep="\t", index=False)

# ------------------------------------------------------------------------------------------------ V5 activity adjustment
V5 = {}
for mdl in ("PD1", "M1"):
    s = v.stats(co, mdl); r = v.rep({"LUAD": s}); x = v.summarise(r)
    ret = s.effect.to_numpy() / s0.effect.to_numpy()
    V5[mdl] = {**x, "median_effect_retention_testable_decreases": float(np.nanmedian(ret[m])),
               "replicated_increases": v.summarise(r, ~DECM)["replicated"]}
    r.to_csv(OUT / f"V5_{mdl}_site_results.tsv.gz", sep="\t", compression="gzip")
log("V5", V5)

# ------------------------------------------------------------------------------------------------ V6 concordance
PV = pd.read_csv(fu.A / "per_cancer_effects_validation.tsv.gz", sep="\t", index_col=0)
T87 = fu.table_stats(PV, "M0", "LUAD").reindex(CAND.index)
T87.loc[~fu.table_stats(PV, "M0", "LUAD").reindex(CAND.index).n.notna(), "effect"] = np.nan
r87 = v.rep({"LUAD": T87}); e87 = r87.val_LUAD_effect.to_numpy(); t87 = (r87.val_cohorts_testable > 0).to_numpy()
def conc(x, y, mask):
    ok = mask & np.isfinite(x) & np.isfinite(y)
    return {"n": int(ok.sum()), "spearman": float(ss.spearmanr(x[ok], y[ok])[0]) if ok.sum() > 2 else np.nan,
            "slope_origin": float((x[ok] * y[ok]).sum() / (y[ok] ** 2).sum()) if ok.sum() else np.nan}
V6 = {"vs_discovery_decreases": conc(eff, dis, m), "vs_discovery_all_candidates": conc(eff, dis, tst),
      "vs_GSE87340_decreases": conc(eff, e87, m & t87), "vs_GSE87340_all_candidates": conc(eff, e87, tst & t87)}
log("V6", V6)

# ------------------------------------------------------------------------------------------------ V7 two-cohort pooled (only meaningful for the new cohort)
if a.cohort != "GSE87340":
    r7 = v.rep({"GSE87340": T87, a.cohort: s0}); x7 = v.summarise(r7)
    rep87 = r87.replicated.to_numpy() & DECM; repn = r0.replicated.to_numpy() & DECM
    V7 = {**x7, "replicated_in_both_individually": int((rep87 & repn).sum()), "replicated_GSE87340_only": int((rep87 & ~repn).sum()),
          "replicated_new_only": int((~rep87 & repn).sum()), "testable_in_both": int((m & t87).sum()),
          "both_same_direction_among_testable_in_both": int((m & t87 & (np.sign(eff) < 0) & (np.sign(e87) < 0)).sum())}
    log("V7", V7); r7.to_csv(OUT / "V7_two_cohort_site_results.tsv.gz", sep="\t", compression="gzip")

# ------------------------------------------------------------------------------------------------ T1 background / global shift
bg_sites = [s for s in co.universe if s not in set(CAND.index)]
bg = v.CohortData(a.cohort, sites=bg_sites)
if a.null_signflip: bg = flip(bg)
sb = fu.stats_m0(bg.dy()); sb.index = bg.sites; sb = sb[sb.n >= fu.N_MIN]
inc_t = tst & ~DECM
T1 = {"background_sites": len(sb), "median_effect_background": float(sb.effect.median()), "frac_background_negative": float((sb.effect < 0).mean()),
      "median_effect_decreases": float(np.nanmedian(eff[m])), "median_effect_increases": float(np.nanmedian(eff[inc_t])),
      "mw_decreases_lt_background_p": float(ss.mannwhitneyu(eff[m], sb.effect, alternative="less").pvalue),
      "mw_increases_gt_background_p": float(ss.mannwhitneyu(eff[inc_t], sb.effect, alternative="greater").pvalue),
      "background_effect_quantiles": sb.effect.quantile([0.05, 0.25, 0.5, 0.75, 0.95]).round(4).tolist()}
log("T1", T1); sb.to_csv(OUT / "T1_background_effects.tsv.gz", sep="\t", compression="gzip")

# ------------------------------------------------------------------------------------------------ T2 library technical differences
cv = co.cov; tt, nn = co.pairs.tumour, co.pairs.normal
meas_t = (bg.ct >= fu.MIN_READS).sum(0); meas_n = (bg.cn >= fu.MIN_READS).sum(0)
tech = {"usable_read_pairs": (cv.loc[tt, "usable_read_pairs"].to_numpy(float), cv.loc[nn, "usable_read_pairs"].to_numpy(float)),
        "dup_fraction": (cv.loc[tt, "dup_fraction"].to_numpy(float), cv.loc[nn, "dup_fraction"].to_numpy(float)),
        "AEI_SNR": (cv.loc[tt, "AEI_SNR"].to_numpy(float), cv.loc[nn, "AEI_SNR"].to_numpy(float)),
        "measurable_universe_sites": (meas_t.astype(float), meas_n.astype(float))}
if a.null_signflip: tech = {k: (x, y) for k, (x, y) in tech.items()}     # covariates follow the flipped labels only via cov_t/cov_n below
rows = []
for k2, (x, y) in tech.items():
    if k2 != "measurable_universe_sites":
        x = co.cov_t[k2].to_numpy(float); y = co.cov_n[k2].to_numpy(float)
    w = ss.wilcoxon(x - y); rows.append({"variable": k2, "median_T": float(np.median(x)), "median_N": float(np.median(y)), "median_T_minus_N": float(np.median(x - y)), "wilcoxon_p": float(w.pvalue)})
T2t = pd.DataFrame(rows); T2t["bh"] = fu.bh(T2t.wilcoxon_p.to_numpy())
pm = np.nanmean(d, 0)
T2 = {"tests": T2t.round(5).to_dict("records"),
      "rho_mean_dlogit_vs_dlog10depth": float(ss.spearmanr(pm, co.cov_t.log10_pairs.to_numpy() - co.cov_n.log10_pairs.to_numpy(), nan_policy="omit")[0]),
      "rho_mean_dlogit_vs_dmeasurable": float(ss.spearmanr(pm, meas_t - meas_n, nan_policy="omit")[0])}
log("T2", T2); T2t.to_csv(OUT / "T2_technical.tsv", sep="\t", index=False)

# ------------------------------------------------------------------------------------------------ T3 coverage 30
c30 = v.CohortData(a.cohort, sites=list(CAND.index), min_reads=30)
if a.null_signflip: c30 = flip(c30)
T3 = rep_count(c30); log("T3_min_reads_30", T3)

# ------------------------------------------------------------------------------------------------ T4 flagged sites
sys.path.insert(0, str(v.ROOT / "revision_analyses/luad_robustness")); import qlib  # noqa: E402
FLAG = qlib.FLAG.reindex(CAND.index).fillna(False).to_numpy(bool)
r4 = v.rep({"LUAD": s0}, family=pd.Series(~FLAG, index=CAND.index))
T4 = {"flagged_candidates": int(FLAG.sum()), "replicated_unflagged_from_primary": int((r0.replicated.to_numpy() & DECM & ~FLAG).sum()),
      "testable_unflagged": int((m & ~FLAG).sum()), "replicated_unflagged_family_restricted": v.summarise(r4, DECM & ~FLAG)}
log("T4", T4)

# ------------------------------------------------------------------------------------------------ T5 pairing check (amendment A1 marker set)
# A1: genotype-like markers selected within the cohort, blind to tissue labels and to every candidate site: matrix sites outside
# the 1,058 candidates measurable (>=20 reads) in >=80% of paired libraries, with level >=0.9 in 10-90% of measurable libraries.
gm = v.CohortData(a.cohort, sites=None)
if a.null_signflip: gm = flip(gm)
Lall = np.hstack([gm.lt, gm.ln]); Mall = np.hstack([gm.mt, gm.mn])
fm = Mall.mean(1); fh = np.where(Mall, Lall >= 0.9, False).sum(1) / np.maximum(Mall.sum(1), 1)
okm = (fm >= 0.8) & (fh >= 0.1) & (fh <= 0.9) & ~np.isin(gm.sites, CAND.index)
LT = np.where(gm.mt, gm.lt, np.nan)[okm]; LN = np.where(gm.mn, gm.ln, np.nan)[okm]; del Lall, Mall
C = np.full((P, P), np.nan)
for i in range(P):
    for j in range(P):
        o = np.isfinite(LT[:, i]) & np.isfinite(LN[:, j])
        if o.sum() >= 5: C[i, j] = np.corrcoef(LT[o, i], LN[o, j])[0, 1]
within = np.diag(C); between = np.nanmedian(np.where(np.eye(P, dtype=bool), np.nan, C), 1)
rank = np.array([(C[i] >= C[i, i]).sum() for i in range(P)])                    # 1 = own normal is the best match
flagged = list(co.patients[(within <= between) | ~np.isfinite(within)])
T5 = {"marker_sites": int(okm.sum()), "median_within": float(np.nanmedian(within)), "median_between": float(np.nanmedian(between)),
      "own_normal_best_match": int((rank == 1).sum()), "patients": P, "flagged_pairs": flagged}
log("T5", T5); pd.DataFrame({"patient": co.patients, "within_r": within, "median_between_r": between, "rank_of_own_normal": rank}).to_csv(OUT / "T5_pairing.tsv", sep="\t", index=False)
if flagged:
    keep = np.where(~np.isin(co.patients, flagged))[0]; T5s = rep_count(co.keep(keep)); log("T5_without_flagged", T5s)

# ------------------------------------------------------------------------------------------------ C1 ADARB1 / composition (exploratory, expression only)
SIG = {"endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN", "capillary endothelial": "CA4 HPGD", "AT1": "AGER RTKN2 CLIC5 EMP2", "AT2": "SFTPC SFTPA1 SFTPA2 SFTPD LAMP3",
       "fibroblast": "COL1A1 COL1A2 DCN LUM PDGFRA", "smooth muscle/pericyte": "ACTA2 MYH11 DES CNN1 RGS5", "macrophage": "CD68 CD163 MARCO C1QA C1QB",
       "lymphocyte": "PTPRC CD3E MS4A1 CD79A NKG7 GZMB", "lymphatic": "PROX1 LYVE1 CCL21", "ciliated/club": "FOXJ1 CAPS TPPP3 SCGB1A1 SCGB3A2",
       "proliferation": "MKI67 TOP2A CCNB1 BIRC5 CDK1"}                       # identical to q03_composition_adar.SIG
SIG = {k2: s.split() for k2, s in SIG.items()}
E = v.COHORTS[a.cohort][1]
cpm = pd.read_parquet(E / "log2cpm.parquet"); gn = pd.read_csv(E / "genes.tsv", sep="\t").drop_duplicates("gene_name").set_index("gene_name").gene_id
smp = list(co.pairs.tumour) + list(co.pairs.normal); sc = {}
for k2, gl in SIG.items():
    X = cpm.loc[[gn[g] for g in gl if g in gn.index], smp]; sc[k2] = X.sub(X.mean(1), axis=0).div(X.std(1).replace(0, np.nan), axis=0).mean(0)
sc = pd.DataFrame(sc); sc["ADARB1"] = co.cov.loc[smp, "ADARB1_log2cpm"]; sc["ADAR1"] = co.cov.loc[smp, "ADAR_log2cpm"]; sc["AEI"] = co.cov.loc[smp, "AEI_pct"]
tumL, norL = (list(co.cov_t.index), list(co.cov_n.index))                       # follow (possibly flipped) labels
dd = pd.DataFrame({k2: sc.loc[tumL, k2].to_numpy() - sc.loc[norL, k2].to_numpy() for k2 in sc.columns}); dd.insert(0, "patient", co.patients)
dd["mean_dlogit_decreases"] = pm
lower = {k2: int((dd[k2] < 0).sum()) for k2 in ["ADARB1", "endothelial", "capillary endothelial", "AT1", "AT2", "ADAR1", "AEI"]}
Z = dd[list(SIG)].to_numpy(); Zs = (Z - Z.mean(0)) / Z.std(0, ddof=1); U, Sv, Vt = np.linalg.svd(Zs, full_matrices=False)
V_ = Vt[:2].T; V_ = V_ * np.sign(V_[list(SIG).index("endothelial")])          # D-057 A4: UNCENTRED scores (0 = no change), oriented to endothelial
_pcs = (Z / Z.std(0, ddof=1)) @ V_; dd["compPC1"] = _pcs[:, 0]; dd["compPC2"] = _pcs[:, 1]
import statsmodels.api as sm
vif = 1 / (1 - sm.OLS(dd.ADARB1.to_numpy(), sm.add_constant(dd[list(SIG)].to_numpy())).fit().rsquared)
prim = co.cov_t[fu.COVCOLS].to_numpy(float) - co.cov_n[fu.COVCOLS].to_numpy(float)
SPEC = {"(a) dADARB1": dd[["ADARB1"]].to_numpy(), "(b) dendothelial + dAT1 + dAT2": dd[["endothelial", "AT1", "AT2"]].to_numpy(),
        "(c) composition PC1 + PC2 (uncentred)": dd[["compPC1", "compPC2"]].to_numpy(), "(e) primary + dADARB1": np.column_stack([prim, dd.ADARB1])}
c5 = []
for nm, dX in SPEC.items():
    s = v.stats(co, "PDX", extra_dX=dX); rr = v.rep({"LUAD": s}); x = v.summarise(rr)
    c5.append({"model": nm, "testable_decreases": x["testable"], "replicated_decreases": x["replicated"],
               "median_retention_decreases": float(np.nanmedian((s.effect.to_numpy() / s0.effect.to_numpy())[m]))})
C1 = {"patients_lower_in_tumour": lower, "patients": P, "VIF_dADARB1_on_11_signatures": float(vif),
      "rho_dADARB1_dendothelial": float(ss.spearmanr(dd.ADARB1, dd.endothelial)[0]),
      "rho_mean_dlogit_vs_dADARB1": float(ss.spearmanr(pm, dd.ADARB1, nan_policy="omit")[0]),
      "rho_mean_dlogit_vs_dendothelial": float(ss.spearmanr(pm, dd.endothelial, nan_policy="omit")[0]),
      "median_dADARB1_log2": float(dd.ADARB1.median()), "adjusted_models": c5}
log("C1", C1); dd.to_csv(OUT / "C1_per_patient.tsv", sep="\t", index=False); pd.DataFrame(c5).to_csv(OUT / "C1_adjusted_models.tsv", sep="\t", index=False)

log.save()
dry = a.cohort == "GSE87340" or a.null_signflip
v.ledger("V1-C1" + (f" [{TAG}]" if dry else ""), "dry run (not a result)" if dry else "P/S/X", "v01_validation.py", "done",
         f"{a.cohort}{' null-flip' if a.null_signflip else ''}: {k}/{n} testable decreases replicated ({V1['fraction']:.3f}; boot {V2['fraction_ci'][0]:.3f}-{V2['fraction_ci'][1]:.3f}); "
         f"reading={reading}; PD1 {V5['PD1']['replicated']}, M1 {V5['M1']['replicated']}; LOPO {V3['min']}-{V3['max']}; patients >0.5 {gt}/{npat}; "
         f"background median {T1['median_effect_background']:.3f} vs decreases {T1['median_effect_decreases']:.3f}",
         f"{TAG}/; v01_{TAG}_log.json", started=t0)
