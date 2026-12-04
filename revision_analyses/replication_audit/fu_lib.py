#!/usr/bin/env python3
"""Follow-up revision 2026-11-18: shared, tested functions.

One replication function serves the primary tables AND every leave-one-out analysis, so a robustness run on the full
sample is by construction the primary analysis (checked in tests/test_fu.py and a01/a02 invariance checks).
Specification: docs/manuscript/revision_2026-11-18_followup/analysis_specification_2026-11-18.md
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
A = ROOT / "results/tables/audit"
R49 = ROOT / "results/adjustment_reassessment"
R50 = ROOT / "results/reproducible_editing_revision"
OUT = ROOT / "results/replication_audit"
NL = D / "processed/reassessment_2026-11-18"
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
MODEL = {"M0": M0, "M1": M1, "PD1": PD1}
COVCOLS = ["AEI_pct", "ADAR_log2cpm", "log10_pairs"]          # PR / PD1 covariates (estimator_sensitivity.py)
VC = ["HNSC", "KIRC", "LIHC", "LUAD"]
MIN_READS, N_MIN = 20, 10
SEED = 20260929
REP = ["strong", "fdr"]


def logit(L):
    L = np.asarray(L, float)
    return np.log((L + 0.01) / 1.02 / (1 - (L + 0.01) / 1.02))


def bh(p):
    """Benjamini-Hochberg Q values; NaN entries stay NaN and are outside the family."""
    p = np.asarray(p, float); q = np.full(p.shape, np.nan); ok = ~np.isnan(p)
    if ok.any(): q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


# ----------------------------------------------------------------------------------------------- per-patient summaries
def patient_direction_summary(d, cov_t=None, cov_n=None, dfrac=None):
    """Per-patient summary of within-patient changes over a site set.

    d: sites x patients array of changes (NaN = site not measurable in that pair).
    Fraction decreasing = n_neg / n_finite (finite, measurable values only; zero changes stay in the denominator and
    are reported). frac_decreasing_nonzero = n_neg / (n_neg + n_pos). With no finite value both fractions are NaN.
    """
    d = np.asarray(d, float); fin = np.isfinite(d)
    n_fin = fin.sum(0); n_neg = (fin & (d < 0)).sum(0); n_pos = (fin & (d > 0)).sum(0); n_zero = (fin & (d == 0)).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(n_fin > 0, n_neg / np.where(n_fin > 0, n_fin, 1), np.nan)
        nz = n_neg + n_pos
        frac_nz = np.where(nz > 0, n_neg / np.where(nz > 0, nz, 1), np.nan)
    out = pd.DataFrame({"n_sites_in_set": d.shape[0], "n_finite": n_fin, "n_missing": d.shape[0] - n_fin, "n_decreasing": n_neg,
                        "n_zero": n_zero, "n_increasing": n_pos, "frac_decreasing": frac, "frac_decreasing_nonzero": frac_nz})
    def col(fn, x):
        x = np.asarray(x, float); r = np.full(x.shape[1], np.nan)
        for j in range(x.shape[1]):
            v = x[:, j][np.isfinite(x[:, j])]
            if v.size: r[j] = fn(v)
        return r
    out["mean_change"] = col(np.mean, d); out["median_change"] = col(np.median, d)
    if dfrac is not None:
        f = np.where(fin, np.asarray(dfrac, float), np.nan); out["mean_dfrac"] = col(np.mean, f); out["median_dfrac"] = col(np.median, f)
    if cov_t is not None and cov_n is not None:
        ct = np.where(fin, np.asarray(cov_t, float), np.nan); cn = np.where(fin, np.asarray(cov_n, float), np.nan)
        out["median_cov_tumour"] = col(np.median, ct); out["median_cov_normal"] = col(np.median, cn)
    return out


# ------------------------------------------------------------------------------------------------------- cohort data
class Cohort:
    """Library-level data of one cohort (cancer in a set) at the candidate sites, on the pairs used by the audit models."""
    def __init__(self, SET, cancer, sites=None):
        P = pd.read_csv(R49 / f"r03_pairs_{SET}.tsv", sep="\t"); P = P[P.cancer == cancer].reset_index(drop=True)
        L = pd.read_parquet(NL / f"{SET}_level.parquet"); R = pd.read_parquet(NL / f"{SET}_cov.parquet")
        sites = list(L.index) if sites is None else [s for s in sites if s in L.index]
        cov = pd.read_csv(D / f"processed/{SET}/expression/covariates.tsv", sep="\t").set_index("sample")
        self.SET, self.cancer, self.sites, self.pairs = SET, cancer, np.array(sites), P
        self.patients = P.patient.to_numpy()
        self.lt = L.loc[sites, P.tumour].to_numpy(float); self.ln = L.loc[sites, P.normal].to_numpy(float)
        self.ct = R.loc[sites, P.tumour].to_numpy(float); self.cn = R.loc[sites, P.normal].to_numpy(float)
        self.mt = self.ct >= MIN_READS; self.mn = self.cn >= MIN_READS
        self.yt = np.where(self.mt, logit(self.lt), np.nan); self.yn = np.where(self.mn, logit(self.ln), np.nan)
        self.cov_t = cov.loc[P.tumour]; self.cov_n = cov.loc[P.normal]; self.cov = cov
        self.multi_cohort = pd.concat([self.cov_t, self.cov_n]).cohort.nunique() > 1

    def keep(self, idx):
        """Patient subset (integer positions) -> shallow copy; used by leave-one-patient-out."""
        import copy
        idx = np.asarray(idx, int); c = copy.copy(self)
        for k in ("lt", "ln", "ct", "cn", "mt", "mn", "yt", "yn"): setattr(c, k, getattr(self, k)[:, idx])
        c.patients = self.patients[idx]; c.pairs = self.pairs.iloc[idx]; c.cov_t = self.cov_t.iloc[idx]; c.cov_n = self.cov_n.iloc[idx]
        return c

    def dy(self):
        return self.yt - self.yn

    def dfrac(self):
        both = self.mt & self.mn
        return np.where(both, self.lt - self.ln, np.nan)


def stats_m0(dy):
    """Unadjusted: mean within-patient difference, SE = sd/sqrt(n), df = n - 1."""
    dy = np.asarray(dy, float); n = np.isfinite(dy).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            e = np.nanmean(dy, 1); sd = np.nanstd(dy, 1, ddof=1)
        se = sd / np.sqrt(np.maximum(n, 1))
    return pd.DataFrame({"effect": e, "se": se, "n": n, "df": n - 1.0, "df_conservative": n - 1.0})


def stats_pd(dy, dX):
    """Paired-difference regression: OLS intercept, its SE, n; df = n - p (p columns incl. intercept)."""
    dy = np.asarray(dy, float); X = np.column_stack([np.ones(dy.shape[1]), dX]); p = X.shape[1]
    eff = np.full(dy.shape[0], np.nan); se = eff.copy(); n = np.isfinite(dy).sum(1)
    for j in range(dy.shape[0]):
        m = np.isfinite(dy[j])
        if m.sum() < p + 3: continue
        Xm = X[m]; b, *_ = np.linalg.lstsq(Xm, dy[j, m], rcond=None); r = dy[j, m] - Xm @ b
        try:
            eff[j] = b[0]; se[j] = np.sqrt((r @ r) / (m.sum() - p) * np.linalg.inv(Xm.T @ Xm)[0, 0])
        except np.linalg.LinAlgError:
            pass
    return pd.DataFrame({"effect": eff, "se": se, "n": n, "df": n - float(p), "df_conservative": n - float(p)})


def stats_pr(yt, yn, Xt, Xn):
    """Pooled-residual: per-site OLS of y on covariates over tumour+normal libraries, paired difference of residuals.
    No exact df: df = n - 1 (legacy approximation); df_conservative = n - 1 - q (q covariates without intercept)."""
    Y = np.column_stack([yt, yn]); X = np.vstack([Xt, Xn]); X = np.column_stack([np.ones(len(X)), X]); P = yt.shape[1]
    Rr = np.full_like(Y, np.nan)
    for j in range(Y.shape[0]):
        m = np.isfinite(Y[j])
        if m.sum() < X.shape[1] + 3: continue
        b, *_ = np.linalg.lstsq(X[m], Y[j, m], rcond=None); Rr[j, m] = Y[j, m] - X[m] @ b
    s = stats_m0(Rr[:, :P] - Rr[:, P:]); s["df_conservative"] = s.n - 1.0 - (X.shape[1] - 1)
    return s


def cohort_stats(co, model):
    """effect/se/n/df per candidate site of a Cohort under M0, PD1 or M1 (PR). Index = site_id."""
    if model == "M0":
        s = stats_m0(co.dy())
    elif model == "PD1":
        dX = co.cov_t[COVCOLS].to_numpy(float) - co.cov_n[COVCOLS].to_numpy(float); s = stats_pd(co.dy(), dX)
    elif model == "M1":
        Xt, Xn = co.cov_t[COVCOLS].to_numpy(float), co.cov_n[COVCOLS].to_numpy(float)
        if co.multi_cohort:
            dm = pd.get_dummies(pd.concat([co.cov_t.cohort, co.cov_n.cohort]), drop_first=True).to_numpy(float)
            Xt = np.column_stack([Xt, dm[:len(Xt)]]); Xn = np.column_stack([Xn, dm[len(Xt):]])
        s = stats_pr(co.yt, co.yn, Xt, Xn)
    else:
        raise ValueError(model)
    s.index = co.sites
    return s


def table_stats(PV, model, cohort, p_cols=None):
    """effect/se/n/df from the frozen per-cancer effect table. df per the specification (PD: n - p)."""
    m = MODEL[model]
    if f"{m}__{cohort}__n" not in PV.columns: return None
    s = pd.DataFrame({"effect": PV[f"{m}__{cohort}__effect"], "se": PV[f"{m}__{cohort}__se"], "n": PV[f"{m}__{cohort}__n"]})
    p = 1 + len(COVCOLS)
    s["df"] = s.n - (p if model == "PD1" else 1.0); s["df_conservative"] = s.n - (p if model == "PD1" else (p if model == "M1" else 1.0))
    return s


# ------------------------------------------------------------------------------------------------- replication table
def replication_table(cand, cohort_stats_by_name, procedure="F", weights="invvar", df_col="df", family=None):
    """Validation outcome for discovery candidates.

    cand: DataFrame indexed by site_id with column `direction` (+1/-1, discovery-defined). Fixed; never filtered here.
    cohort_stats_by_name: {cohort: DataFrame(effect, se, n, df[, df_conservative]) indexed by site_id}.
    procedure: "L" legacy (cohort t with df = n - 1; pooled fixed-effect z referred to N(0,1), also for k = 1);
               "P" PRIMARY (Amendment A): cohort t with model-appropriate df_col; pooled = conventional fixed-effect
                   inverse-variance Wald z referred to N(0,1) when k >= 2, and the cohort t test when k = 1;
               "F" sensitivity (P-value combination): cohort t with df_col; pooled = inverse-normal combination of
                   cohort t-test P values with weights 1/SE ("invvar") or sqrt(n) ("sqrtn"); cohort t test when k = 1.
               The pooled ESTIMATE is the fixed-effect inverse-variance mean under all three procedures.
    family: optional boolean Series (index site_id) restricting the BH family (sites outside keep NaN Q and class
            'outside_family'); default = all testable candidates.
    Returns one row per candidate: per-cohort effect/se/n/df/p1, pooled effect/se/p/fdr, counts and class.
    """
    assert procedure in ("L", "P", "F") and weights in ("invvar", "sqrtn")
    idx = cand.index; d0 = np.sign(cand.direction.to_numpy(float)); names = list(cohort_stats_by_name)
    K = len(names); sh = (len(idx), K)
    E = np.full(sh, np.nan); S = E.copy(); N = E.copy(); DF = E.copy()
    for k, c in enumerate(names):
        s = cohort_stats_by_name[c].reindex(idx)
        E[:, k], S[:, k], N[:, k] = s.effect, s.se, s.n
        DF[:, k] = (s.n - 1.0) if procedure == "L" else s[df_col]
    ok = (N >= N_MIN) & (S > 0) & np.isfinite(E) & (DF >= 1)
    E, S, N, DF = (np.where(ok, x, np.nan) for x in (E, S, N, DF))
    with np.errstate(invalid="ignore", divide="ignore"):
        T = d0[:, None] * E / S
        P1 = stats.t.sf(T, DF)
        k = ok.sum(1); W = np.where(ok, 1 / S ** 2, 0.0)
        pe = (W * np.nan_to_num(E)).sum(1) / np.where(k > 0, W.sum(1), np.nan); pse = np.sqrt(1 / np.where(k > 0, W.sum(1), np.nan))
        if procedure in ("L", "P"):
            pp = stats.norm.sf(d0 * pe / pse)
            if procedure == "P":
                one = k == 1
                pp[one] = np.nansum(np.where(ok, P1, 0.0), 1)[one]      # one-cohort meta-analysis = that cohort's t test
        else:
            Zc = stats.norm.isf(np.clip(P1, 1e-300, 1 - 1e-16))
            wz = np.where(ok, (1 / S) if weights == "invvar" else np.sqrt(N), 0.0)
            Z = (wz * np.nan_to_num(Zc)).sum(1) / np.sqrt(np.where(k > 0, (wz ** 2).sum(1), np.nan)); pp = stats.norm.sf(Z)
            one = k == 1
            pp[one] = np.nansum(np.where(ok, P1, 0.0), 1)[one]          # exact cohort t-test when a single cohort is testable
    pp = np.where(k > 0, pp, np.nan)
    out = pd.DataFrame(index=idx)
    for j, c in enumerate(names):
        out[f"val_{c}_effect"] = E[:, j]; out[f"val_{c}_se"] = S[:, j]; out[f"val_{c}_n"] = N[:, j]; out[f"val_{c}_df"] = DF[:, j]; out[f"val_{c}_p1"] = P1[:, j]
    out["direction"] = d0; out["val_cohorts_testable"] = k
    out["val_pooled_effect"] = pe; out["val_pooled_se"] = pse; out["val_pooled_p1"] = pp
    same = np.sign(E) == d0[:, None]
    out["val_cohorts_nominal"] = (ok & same & (P1 < 0.05)).sum(1)
    out["val_cohorts_same_sign"] = (ok & same).sum(1)
    out["val_same_direction"] = np.sign(pe) == d0
    out["val_pairs_total"] = np.nansum(N, 1)
    fam = (k > 0) if family is None else ((k > 0) & family.reindex(idx).fillna(False).to_numpy(bool))
    q = np.full(len(idx), np.nan); q[fam] = bh(pp[fam]); out["val_pooled_fdr1"] = q
    cls = np.where(k == 0, "not_testable", np.where(~fam, "outside_family",
          np.where((q < 0.05) & (out.val_cohorts_nominal.to_numpy() >= 2), "strong", np.where(q < 0.05, "fdr",
          np.where(pp < 0.05, "nominal", np.where(out.val_same_direction.to_numpy(), "direction", "opposite"))))))
    out["val_class"] = cls; out["replicated"] = np.isin(cls, REP)
    return out


def dl_pool(E, S):
    """DerSimonian-Laird random-effects pooled estimate (project estimator). Row-wise over sites x cohorts with NaN.
    k = 1: tau2 = 0 and the cohort result is returned. Returns re, se_re, tau2, I2, fe, se_fe, k."""
    E = np.asarray(E, float); S = np.asarray(S, float); ok = np.isfinite(E) & np.isfinite(S) & (S > 0)
    W = np.where(ok, 1 / np.where(ok, S, 1) ** 2, 0.0); k = ok.sum(1); Ez = np.where(ok, E, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        sw = np.where(k > 0, W.sum(1), np.nan); fe = (W * Ez).sum(1) / sw
        Q = (W * np.where(ok, (E - fe[:, None]) ** 2, 0.0)).sum(1); C = sw - (W ** 2).sum(1) / sw
        t2 = np.where((k > 1) & (C > 0), np.maximum(0, (Q - (k - 1)) / C), 0.0)
        Wr = np.where(ok, 1 / (np.where(ok, S, 1) ** 2 + t2[:, None]), 0.0); swr = np.where(k > 0, Wr.sum(1), np.nan)
        re = (Wr * Ez).sum(1) / swr; se = np.sqrt(1 / swr); I2 = np.where(Q > 0, np.maximum(0, (Q - (k - 1)) / Q) * 100, 0.0)
    return re, se, t2, I2, fe, np.sqrt(1 / sw), k


def locus_ids(df, gap=1000):
    """Chain candidate sites with gaps <= gap into loci (D-050 definition). df needs chrom, pos. Returns Series."""
    d = df.sort_values(["chrom", "pos"]); lid, prev, k = [], None, 0
    for r in d[["chrom", "pos"]].itertuples(index=False):
        if prev is None or r[0] != prev[0] or r[1] - prev[1] > gap: k += 1
        lid.append(k); prev = r
    return pd.Series(lid, index=d.index).reindex(df.index)


def lead_sites(df, group, pcol, ecol):
    """Discovery-defined lead site per group: smallest discovery P, ties by larger |discovery effect| then site id."""
    d = df.assign(_ae=-df[ecol].abs(), _id=df.index.astype(str)).sort_values([pcol, "_ae", "_id"])
    return d.drop_duplicates(group).index


def boot_ci(fn, n, B=2000, seed=SEED):
    """Percentile bootstrap over patients for a statistic fn(index array)."""
    rng = np.random.default_rng(seed); v = []
    for _ in range(B):
        i = rng.integers(0, n, n)
        try: v.append(fn(i))
        except Exception: pass
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) if v.size else (np.nan, np.nan)
