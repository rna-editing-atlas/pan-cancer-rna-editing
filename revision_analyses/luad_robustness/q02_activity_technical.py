#!/usr/bin/env python3
"""D-057 Family 2 (G1-G5): global editing activity and technical explanations of the LUAD decreases. Plan §Family 2."""
import copy, warnings
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy import stats
import qlib as q
from qlib import fu, CAND, DEC, INC, DECM, LU, OUT, TS, UNIV, PC, rep, cstats, summarise
warnings.simplefilter("ignore", RuntimeWarning)
log = q.Log("q02"); rng = np.random.default_rng(q.SEED)
co = fu.Cohort("validation", "LUAD", sites=list(CAND.index)); NP = co.yt.shape[1]
cod = fu.Cohort("discovery", "LUAD", sites=list(CAND.index))
SITES = {S: pd.read_csv(q.MAT[S] / "sites.tsv", sep="\t", usecols=["site_id", "chrom"]) for S in ("discovery", "validation")}
ANN = pd.read_csv(q.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "repeat_class", "rediportal_known"]).set_index("site_id")
ALLCAND = set(pd.read_parquet(q.D / "processed/reassessment_2026-11-18/gate3b_level.parquet", columns=[]).index)


def load_full(S, samples):
    lv = pq.read_table(q.MAT[S] / "level_wide.parquet", columns=samples).to_pandas().to_numpy(np.float32)
    er = pq.read_table(q.MAT[S] / "er_wide.parquet", columns=samples).to_pandas().to_numpy(np.float32)
    ed = pq.read_table(q.MAT[S] / "edited_wide.parquet", columns=samples).to_pandas().to_numpy(np.float32)
    # -1 = not covered (build_matrix.py); clipped to 0 so that pooled indices are not biased (amendment A3)
    return lv, np.clip(np.nan_to_num(er), 0, None), np.clip(np.nan_to_num(ed), 0, None)


def stats_from(dy, univ_mask=None, index=CAND.index):
    s = fu.stats_m0(dy); s.index = index
    if univ_mask is not None: s.loc[~univ_mask, ["effect", "se", "n"]] = np.nan
    return s


def pd_stats(c, dX, univ="PD1"):
    s = fu.stats_pd(c.dy(), dX); s.index = c.sites; s.loc[~UNIV[univ], ["effect", "se", "n"]] = np.nan
    return s


def pr_stats(c, Xt, Xn, univ="M1"):
    s = fu.stats_pr(c.yt, c.yn, Xt, Xn); s.index = c.sites; s.loc[~UNIV[univ], ["effect", "se", "n"]] = np.nan
    return s


def lc_boot_median(x, loci, B=2000, seed=q.SEED):
    r = np.random.default_rng(seed); ul = np.unique(loci); g = [np.where(loci == u)[0] for u in ul]; v = []
    for _ in range(B):
        pick = np.concatenate([g[i] for i in r.integers(0, len(g), len(g))]); w = x[pick]; w = w[np.isfinite(w)]
        if w.size: v.append(np.median(w))
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


LOC = fu.locus_ids(LU.loc[CAND.index, ["chrom", "pos"]]).to_numpy()

# ======================================================================= per-library global covariates for G2
GLOB = {}
for S in ("discovery", "validation"):
    cv = pd.read_csv(q.D / f"processed/{S}/expression/covariates.tsv", sep="\t").set_index("sample")
    P = pd.read_csv(q.R49 / f"r03_pairs_{S}.tsv", sep="\t"); P = P[P.cancer == "LUAD"]; smp = list(P.tumour) + list(P.normal)
    lv, er, ed = load_full(S, smp); st = SITES[S]
    alu = (ANN.repeat_class.reindex(st.site_id).to_numpy() == "Alu"); chrom = st.chrom.to_numpy(); uch = pd.unique(chrom)
    se_ = {c: ed[alu & (chrom == c)].sum(0) for c in uch}; sc_ = {c: er[alu & (chrom == c)].sum(0) for c in uch}
    te = sum(se_.values()); tc = sum(sc_.values())
    loco = pd.DataFrame({c: 100 * (te - se_[c]) / np.maximum(tc - sc_[c], 1) for c in uch}, index=smp)
    nonc = ~st.site_id.isin(ALLCAND).to_numpy(); meas = er >= 20
    lco = pd.Series(100 * (np.where(meas & nonc[:, None], ed, 0).sum(0)) / np.maximum(np.where(meas & nonc[:, None], er, 0).sum(0), 1), index=smp)
    ms = pd.read_csv(q.MAT[S] / "matrix_summary.tsv", sep="\t").set_index("sample").measurable
    g = cv.loc[smp, ["AEI_pct", "ADAR_log2cpm", "log10_pairs", "dup_fraction", "ADARB1_log2cpm"]].copy()
    g["leave_candidates_out_index"] = lco; g["log10_measurable_sites"] = np.log10(ms.loc[smp]); GLOB[S] = (g, loco)
    log(f"{S}_global_cov_spearman", g.corr("spearman").round(3).to_dict())
    del lv, er, ed

# ======================================================================= G1 retention and significance (discovery + validation)
t1 = q.now(); g1 = []; retd = {}
for setname, src, c in (("discovery", "table", cod), ("validation", "table", co)):
    tab = PC if setname == "discovery" else q.PV
    e0 = tab[f"{fu.M0}__LUAD__effect"].reindex(CAND.index).to_numpy(); s0 = tab[f"{fu.M0}__LUAD__se"].reindex(CAND.index).to_numpy()
    for m in ("M1", "PD1"):
        e1 = tab[f"{fu.MODEL[m]}__LUAD__effect"].reindex(CAND.index).to_numpy(); s1 = tab[f"{fu.MODEL[m]}__LUAD__se"].reindex(CAND.index).to_numpy()
        r = e1 / e0; k = s1 / s0; retd[(setname, m)] = r
        for nm, msk in (("591 decreases", DECM), ("467 increases", ~DECM)):
            ok = msk & np.isfinite(r) & np.isfinite(k)
            row = {"set": setname, "model": "PR" if m == "M1" else "PD", "sites": nm, "evaluable": int(ok.sum()), "median_retention": float(np.median(r[ok])),
                   "ci95_locus_bootstrap": lc_boot_median(np.where(ok, r, np.nan), LOC), "median_se_ratio": float(np.median(k[ok])),
                   "frac_retention_ge_0.5": float((r[ok] >= 0.5).mean()), "frac_sign_kept": float((r[ok] > 0).mean())}
            if setname == "validation":
                rr0 = rep(cstats(co, "M0")); rr1 = rep(cstats(co, m)); lost = rr0.replicated.to_numpy() & ~rr1.replicated.to_numpy() & msk & ok
                att = np.log(1 / np.clip(r, 1e-9, None)) >= np.log(k)
                row.update({"replicated_unadjusted": int((rr0.replicated.to_numpy() & msk).sum()), "replicated_adjusted": int((rr1.replicated.to_numpy() & msk).sum()),
                            "replicated_both": int((rr0.replicated.to_numpy() & rr1.replicated.to_numpy() & msk).sum()),
                            "lost": int(lost.sum()), "lost_attenuation_dominant": int((lost & att).sum()), "lost_uncertainty_dominant": int((lost & ~att).sum()),
                            "gained": int((~rr0.replicated.to_numpy() & rr1.replicated.to_numpy() & msk).sum())})
            else:
                p0 = 2 * stats.t.sf(np.abs(e0 / s0), tab[f"{fu.M0}__LUAD__n"].reindex(CAND.index).to_numpy() - 1)
                df1 = tab[f"{fu.MODEL[m]}__LUAD__n"].reindex(CAND.index).to_numpy() - (4 if m == "PD1" else 1)
                p1 = 2 * stats.t.sf(np.abs(e1 / s1), df1)
                row.update({"nominal_p05_unadjusted": int(((p0 < 0.05) & msk).sum()), "nominal_p05_adjusted_same_sign": int(((p1 < 0.05) & (np.sign(e1) == np.sign(e0)) & msk).sum())})
            g1.append(row)
G1 = pd.DataFrame(g1); G1.to_csv(OUT / "q02_G1_retention.tsv", sep="\t", index=False); log("G1", G1.to_dict("records"))
pd.DataFrame({f"{a}_{b}_retention": v for (a, b), v in retd.items()}, index=CAND.index).assign(direction=CAND.direction).to_csv(OUT / "q02_G1_retention_sites.tsv.gz", sep="\t", compression="gzip")
gv = G1[(G1.set == "validation") & (G1.sites == "591 decreases")]
q.ledger("G1", "P", "q02_activity_technical.py", "done", "; ".join(f"validation {r.model}: median retention {r.median_retention:.2f} (CI {r.ci95_locus_bootstrap[0]:.2f}-{r.ci95_locus_bootstrap[1]:.2f}), SE ratio {r.median_se_ratio:.2f}, replicated {r.replicated_adjusted} (lost {r.lost}: {r.lost_attenuation_dominant} attenuation, {r.lost_uncertainty_dominant} uncertainty; gained {r.gained})" for r in gv.itertuples()),
         "q02_G1_*.tsv", started=t1)

# ======================================================================= G2 alternative activity covariates (validation PD and PR; discovery retention)
t1 = q.now(); g2 = []


def covmat(S, c, cols):
    g, loco = GLOB[S]; return g.loc[c.pairs.tumour, cols].to_numpy(float), g.loc[c.pairs.normal, cols].to_numpy(float)


SETS2 = {"(a) AEI only": ["AEI_pct"], "(b) ADAR1 only": ["ADAR_log2cpm"], "(c) depth only": ["log10_pairs"],
         "(e) leave-candidates-out global index + ADAR1 + depth": ["leave_candidates_out_index", "ADAR_log2cpm", "log10_pairs"],
         "(f) primary + log measurable sites + duplicate fraction": ["AEI_pct", "ADAR_log2cpm", "log10_pairs", "log10_measurable_sites", "dup_fraction"],
         "primary (reference)": ["AEI_pct", "ADAR_log2cpm", "log10_pairs"]}


def loco_stats(S, c, est):
    """(d): LOCO-chromosome Alu index replaces AEI; per chromosome of the tested site."""
    g, loco = GLOB[S]; chrom = LU.chrom.reindex(c.sites).to_numpy(); out = []
    for ch in pd.unique(chrom):
        m = chrom == ch; cc = copy.copy(c)
        for k in ("lt", "ln", "ct", "cn", "mt", "mn", "yt", "yn"): setattr(cc, k, getattr(c, k)[m])
        cc.sites = c.sites[m]
        lt_ = loco.loc[c.pairs.tumour, ch].to_numpy(); ln_ = loco.loc[c.pairs.normal, ch].to_numpy()
        Xt = np.column_stack([lt_, g.loc[c.pairs.tumour, ["ADAR_log2cpm", "log10_pairs"]].to_numpy(float)]); Xn = np.column_stack([ln_, g.loc[c.pairs.normal, ["ADAR_log2cpm", "log10_pairs"]].to_numpy(float)])
        s = fu.stats_pd(cc.dy(), Xt - Xn) if est == "PD" else fu.stats_pr(cc.yt, cc.yn, Xt, Xn); s.index = cc.sites; out.append(s)
    return pd.concat(out).reindex(c.sites)


for S, setname, c in (("validation", "validation", co), ("discovery", "discovery", cod)):
    e0 = cstats(c, "M0") if S == "validation" else fu.cohort_stats(c, "M0")
    for est in ("PD", "PR"):
        for nm, cols in list(SETS2.items()) + [("(d) LOCO-chromosome Alu index + ADAR1 + depth", None)]:
            if cols is None: s = loco_stats(S, c, est)
            else:
                Xt, Xn = covmat(S, c, cols); s = fu.stats_pd(c.dy(), Xt - Xn) if est == "PD" else fu.stats_pr(c.yt, c.yn, Xt, Xn); s.index = c.sites
            if S == "validation":
                s.loc[~UNIV["PD1" if est == "PD" else "M1"], ["effect", "se", "n"]] = np.nan
            r = (s.effect / e0.effect).to_numpy(); okd = DECM & np.isfinite(r); oki = ~DECM & np.isfinite(r)
            row = {"set": setname, "estimator": est, "covariates": nm, "median_retention_decreases": float(np.median(r[okd])), "median_retention_increases": float(np.median(r[oki])),
                   "ci95_retention_decreases": lc_boot_median(np.where(okd, r, np.nan), LOC, B=500)}
            if S == "validation":
                rr = rep(s); row.update({"testable_decreases": summarise(rr)["testable"], "replicated_decreases": summarise(rr)["replicated"],
                                         "replicated_increases": summarise(rr, ~DECM)["replicated"]})
            g2.append(row)
G2 = pd.DataFrame(g2); G2.to_csv(OUT / "q02_G2_covariate_sets.tsv", sep="\t", index=False); log("G2", G2.to_dict("records"))
gv = G2[G2.set == "validation"]
q.ledger("G2", "S", "q02_activity_technical.py", "done", "validation replicated decreases: " + "; ".join(f"{r.estimator} {r.covariates.split(')')[0]})={r.replicated_decreases} (ret {r.median_retention_decreases:.2f})" for r in gv.itertuples()),
         "q02_G2_covariate_sets.tsv", started=t1)

# ======================================================================= G3 coverage, measurability, transform, test
t1 = q.now(); g3 = []
fam_all = None
def g3row(nm, rr, fam_note):
    s = summarise(rr); g3.append({"specification": nm, "testable_decreases": s["testable"], "replicated_decreases": s["replicated"], "same_direction": s["same_direction"],
                                  "replicated_increases": summarise(rr, ~DECM)["replicated"], "family_size": int(rr.val_pooled_fdr1.notna().sum()), "family": fam_note})
g3row("reference: D-056 primary (>=20 reads, logit, t)", rep(cstats(co, "M0")), "all testable LUAD candidates")
c50 = copy.copy(co); c50.mt = co.ct >= 50; c50.mn = co.cn >= 50; c50.yt = np.where(c50.mt, fu.logit(co.lt), np.nan); c50.yn = np.where(c50.mn, fu.logit(co.ln), np.nan)
g3row("(a) >=50 reads in both samples", rep(cstats(c50, "M0")), "all testable LUAD candidates")
dlc = np.log10(np.maximum(co.ct, 1)) - np.log10(np.maximum(co.cn, 1)); dy = co.dy(); eff = np.full(len(CAND), np.nan); se = eff.copy(); n = np.isfinite(dy).sum(1)
for j in range(len(CAND)):
    m = np.isfinite(dy[j])
    if m.sum() < 5: continue
    X = np.column_stack([np.ones(m.sum()), dlc[j, m]]); b, *_ = np.linalg.lstsq(X, dy[j, m], rcond=None); rs = dy[j, m] - X @ b
    eff[j] = b[0]; se[j] = np.sqrt(rs @ rs / (m.sum() - 2) * np.linalg.inv(X.T @ X)[0, 0])
sb = pd.DataFrame({"effect": eff, "se": se, "n": n, "df": n - 2.0}, index=CAND.index); sb.loc[~UNIV["M0"], ["effect", "se", "n"]] = np.nan
g3row("(b) paired regression on the site's own Δlog10 coverage", rep(sb), "all testable LUAD candidates")
imb = np.abs(co.mt.mean(1) - co.mn.mean(1)); keep = pd.Series(imb < 0.25, index=CAND.index)
g3row("(c) excluding sites with tumour-normal measurability imbalance >=0.25", rep(cstats(co, "M0"), family=keep), f"testable candidates with imbalance <0.25 ({int(keep.sum())} of 1,058 sites)")
g3row("(d) Δ editing level instead of logit", rep(stats_from(co.dfrac(), UNIV["M0"])), "all testable LUAD candidates")
# (e) Wilcoxon signed-rank, one-sided in discovery direction
pw = np.full(len(CAND), np.nan); nn = np.isfinite(dy).sum(1); d0 = CAND.direction.to_numpy()
for j in range(len(CAND)):
    v = dy[j][np.isfinite(dy[j])]
    if nn[j] >= 10 and UNIV["M0"][j] and np.any(v != 0): pw[j] = stats.wilcoxon(v, alternative="less" if d0[j] < 0 else "greater").pvalue
qw = q.bh(pw); repw = (qw < 0.05)
g3.append({"specification": "(e) one-sided Wilcoxon signed-rank", "testable_decreases": int((np.isfinite(pw) & DECM).sum()), "replicated_decreases": int((repw & DECM).sum()),
           "same_direction": int((np.isfinite(pw) & DECM & (np.nanmedian(np.where(np.isfinite(dy), dy, np.nan), 1) < 0)).sum()), "replicated_increases": int((repw & ~DECM).sum()),
           "family_size": int(np.isfinite(pw).sum()), "family": "all testable LUAD candidates"})
rk = LU.rediportal_known.reindex(CAND.index).fillna(False).astype(bool)
g3row("(f) REDIportal-known sites only", rep(cstats(co, "M0"), family=rk), f"testable REDIportal-known candidates ({int(rk.sum())} sites)")
al = (LU.repeat_class.reindex(CAND.index) == "Alu")
g3row("(g) Alu sites only", rep(cstats(co, "M0"), family=al), f"testable Alu candidates ({int(al.sum())} sites)")
G3 = pd.DataFrame(g3); G3.to_csv(OUT / "q02_G3_technical.tsv", sep="\t", index=False); log("G3", G3.to_dict("records"))
q.ledger("G3", "S", "q02_activity_technical.py", "done", "; ".join(f"{r.specification.split(')')[0]})={r.replicated_decreases}/{r.testable_decreases}" for r in G3.itertuples()), "q02_G3_technical.tsv", started=t1)

# ======================================================================= G4 spike-ins on background sites (validation)
t1 = q.now()
P = co.pairs; smp = list(P.tumour) + list(P.normal); lv, er, ed = load_full("validation", smp); st = SITES["validation"]
lt, ln = lv[:, :NP], lv[:, NP:]; ctt, cnn = er[:, :NP], er[:, NP:]
both = (ctt >= 20) & (cnn >= 20); testable = both.sum(1) >= 10
PCT = pd.read_csv(q.R49 / "r01_per_cancer_tests.tsv.gz", sep="\t"); dl = PCT[PCT.cancer == "LUAD"].set_index("site_id").effect
de_ = dl.reindex(st.site_id).to_numpy(); bgmask = testable & ~st.site_id.isin(CAND.index).to_numpy() & (np.isnan(de_) | (np.abs(de_) < 0.1))
bgidx = np.where(bgmask)[0]; log("G4_background_pool", int(bgmask.sum()))
g, _ = GLOB["validation"]; covt = g.loc[P.tumour, fu.COVCOLS].to_numpy(float); covn = g.loc[P.normal, fu.COVCOLS].to_numpy(float)
dA = covt[:, 0] - covn[:, 0]; log("G4_dAEI", {"mean": float(dA.mean()), "sd": float(dA.std(ddof=1)), "median": float(np.median(dA)), "patients_positive": int((dA > 0).sum())})
g4 = []
for delta in (0.2, 0.35, 0.5):
    pick = rng.choice(bgidx, 1000, replace=False)
    yt = np.where(ctt[pick] >= 20, fu.logit(lt[pick]), np.nan); yn = np.where(cnn[pick] >= 20, fu.logit(ln[pick]), np.nan)
    base = {"M0": fu.stats_m0(yt - yn), "PD": fu.stats_pd(yt - yn, covt - covn), "PR": fu.stats_pr(yt, yn, covt, covn)}
    beta = -delta / dA.mean() if abs(dA.mean()) > 1e-9 else np.nan
    for kind, shift in (("site-specific", np.full(NP, -delta)), ("activity-coupled (shift = beta x ΔAEI, mean -δ)", beta * dA)):
        ys = yt + shift[None, :]
        sp = {"M0": fu.stats_m0(ys - yn), "PD": fu.stats_pd(ys - yn, covt - covn), "PR": fu.stats_pr(ys, yn, covt, covn)}
        for m in ("M0", "PD", "PR"):
            ret = (sp[m].effect - base[m].effect).to_numpy() / -delta; dfc = sp[m].n - (4 if m == "PD" else 1)
            p1 = stats.t.sf(-(sp[m].effect / sp[m].se), dfc); p0 = stats.t.sf(-(base[m].effect / base[m].se), base[m].n - (4 if m == "PD" else 1))
            g4.append({"delta": delta, "spike": kind, "model": m, "sites": 1000, "median_retention": float(np.nanmedian(ret)), "iqr_retention": "%.2f-%.2f" % tuple(np.nanpercentile(ret, [25, 75])),
                       "detected_one_sided_p05": float(np.nanmean(p1 < 0.05)), "baseline_one_sided_p05": float(np.nanmean(p0 < 0.05)), "beta": float(beta) if kind != "site-specific" else np.nan,
                       "shift_sd_over_patients": float(np.std(shift, ddof=1))})
G4 = pd.DataFrame(g4); G4.to_csv(OUT / "q02_G4_spikein.tsv", sep="\t", index=False); log("G4", G4.round(3).to_dict("records"))
q.ledger("G4", "P", "q02_activity_technical.py", "done", "; ".join(f"δ={r.delta} {r.spike.split(' ')[0]} {r.model}: retention {r.median_retention:.2f}, detected {r.detected_one_sided_p05:.2f}" for r in G4[G4.delta == 0.35].itertuples()),
         "q02_G4_spikein.tsv", started=t1)
del lv, er, ed

# ======================================================================= G5 sign-flip nulls
t1 = q.now(); dyv = co.dy(); nulls = []
for b in range(1000):
    f = rng.choice([-1.0, 1.0], NP); rr = rep(stats_from(dyv * f[None, :], UNIV["M0"])); nulls.append({"replicate": b, **summarise(rr)})
NV = pd.DataFrame(nulls); NV.to_csv(OUT / "q02_G5_signflip_validation.tsv", sep="\t", index=False)
G5v = {"observed": 196, "null_mean": float(NV.replicated.mean()), "null_q95": float(np.percentile(NV.replicated, 95)), "null_max": int(NV.replicated.max()),
       "replicates_ge_observed": int((NV.replicated >= 196).sum()), "B": 1000}
log("G5_validation", G5v)
# discovery: per-cancer LUAD test over all LUAD-eligible sites
Pd = cod.pairs; smp = list(Pd.tumour) + list(Pd.normal); lv, er, ed = load_full("discovery", smp); st = SITES["discovery"]; npd = len(Pd)
el = PCT[PCT.cancer == "LUAD"].set_index("site_id"); rows_ = st.site_id.isin(el.index).to_numpy(); ids = st.site_id.to_numpy()[rows_]
lt, ln = lv[rows_, :npd], lv[rows_, npd:]; ctt, cnn = er[rows_, :npd], er[rows_, npd:]; del lv, er, ed
dyd = np.where((ctt >= 20) & (cnn >= 20), fu.logit(lt) - fu.logit(ln), np.nan)
def disc_count(d):
    s = fu.stats_m0(d); ok = (s.n >= 10).to_numpy() & (s.se > 0).to_numpy(); p = np.full(len(s), np.nan); p[ok] = 2 * stats.t.sf(np.abs(s.effect[ok] / s.se[ok]), s.n[ok] - 1)
    qq = q.bh(p); return int(((qq < 0.05) & (s.effect.to_numpy() < 0)).sum()), int((qq < 0.05).sum()), s
nd0, ns0, s0 = disc_count(dyd)
chk = pd.DataFrame({"e": s0.effect.to_numpy()}, index=ids).join(el.effect)
log("G5_discovery_gate", {"recomputed_decreases": nd0, "recomputed_significant": ns0, "table_decreases": int(((el.fdr_within_cancer < 0.05) & (el.effect < 0)).sum()),
                          "table_significant": int((el.fdr_within_cancer < 0.05).sum()), "max_abs_effect_diff": float(np.nanmax(np.abs(chk.e - chk.effect)))})
dn = []
for b in range(100):
    f = rng.choice([-1.0, 1.0], npd); a, t_, _ = disc_count(dyd * f[None, :]); dn.append({"replicate": b, "decreases": a, "significant": t_})
ND = pd.DataFrame(dn); ND.to_csv(OUT / "q02_G5_signflip_discovery.tsv", sep="\t", index=False)
G5d = {"observed_decreases": nd0, "null_mean": float(ND.decreases.mean()), "null_q95": float(np.percentile(ND.decreases, 95)), "null_max": int(ND.decreases.max()), "B": 100,
       "eligible_sites": int(len(ids))}
log("G5_discovery", G5d)
q.ledger("G5", "P", "q02_activity_technical.py", "done", f"validation: observed 196 vs sign-flip null mean {G5v['null_mean']:.1f}, 95th pct {G5v['null_q95']:.0f}, max {G5v['null_max']} (1,000); "
         f"discovery: observed {nd0} decreases vs null mean {G5d['null_mean']:.1f}, 95th pct {G5d['null_q95']:.0f}, max {G5d['null_max']} (100)", "q02_G5_*.tsv", started=t1)
log.save()
