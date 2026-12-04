#!/usr/bin/env python3
"""D-061 shared library: frozen LUAD validation outcome computed directly from a cohort's editing matrix.

The per-site statistics re-use the tested D-051 functions unchanged (fu_lib.stats_m0 / stats_pd / stats_pr and
fu_lib.replication_table, procedure "P"). The new parts are only data access, done independently of the D-049
reassessment parquets:
  * the sa3_networks v0.4 site-universe rule within the cohort (per group: >=20 reads in >=10 non-excluded libraries
    and level >=0.01 in >=10 measurable libraries; intersection of tumour and normal);
  * the audit pairing (estimator_sensitivity.py: every tumour x normal library of a patient, patients sorted).
Gate V0 (v00_gate.py) proves that this path reproduces GSE87340 exactly before GSE140343 is analysed.
Plan: docs/plans/second_cohort_validation_plan.md
"""
import sys, json, time
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "revision_analyses/replication_audit"))
import fu_lib as fu                                                        # noqa: E402

D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
OUT = ROOT / "results/second_cohort_validation"; OUT.mkdir(parents=True, exist_ok=True)
DOC = ROOT / "provenance"; LEDGER = DOC / "run_ledger.tsv"
SEED = 20261123
MIN_READS, N_MIN, MIN_LEVEL = 20, 10, 0.01
COHORTS = {  # name: (matrix dir, expression dir, exclusions file, cohort label in covariates)
    "GSE87340": (D / "intermediate/validation_cohort/matrix", D / "processed/validation/expression", ROOT / "results/qc/validation/exclusions.tsv", "GSE87340"),
    "GSE140343": (D / "intermediate/gse140343_cohort/matrix", D / "processed/gse140343/expression", ROOT / "results/qc/gse140343/exclusions.tsv", "GSE140343"),
}

# frozen candidate family (identical construction to luad_robustness qlib.CAND)
C2 = pd.read_csv(ROOT / "results/adjustment_reassessment/r01_C2_site_cancer.tsv", sep="\t")
_sub = C2[C2.cancer == "LUAD"]
CAND = pd.DataFrame({"direction": np.sign(_sub.effect.to_numpy())}, index=pd.Index(_sub.site_id, name="site_id"))
DECM = (CAND.direction < 0).to_numpy(); DEC = CAND.index[DECM]; INC = CAND.index[~DECM]
DISC = _sub.set_index("site_id").effect.reindex(CAND.index)                   # discovery effect (Δlogit)


class CohortData:
    """Library-level LUAD data for one cohort, read from its editing matrix."""
    def __init__(self, name, sites=None, min_reads=MIN_READS):
        M, E, X, lab = COHORTS[name]
        self.name = name
        cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
        excl = set(pd.read_csv(X, sep="\t")["sample"]) if X.exists() else set()
        cols = set(pq.ParquetFile(M / "level_wide.parquet").schema.names)
        cv = cov[(cov.cohort == lab) & (cov.cancer_type == "LUAD") & cov.tumor_normal.isin(["tumor", "normal"]) & cov.index.isin(cols)]
        self.excluded = sorted(set(cv.index) & excl); cv = cv[~cv.index.isin(excl)]
        self.cov = cov
        self.group = {g: list(cv.index[cv.tumor_normal == g]) for g in ("tumor", "normal")}
        pt = cv[cv.tumor_normal == "tumor"].patient_id; pn = cv[cv.tumor_normal == "normal"].patient_id
        self.pairs = pd.DataFrame([(p, t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]],
                                  columns=["patient", "tumour", "normal"])
        allsites = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"]).site_id
        smp = sorted(set(self.group["tumor"]) | set(self.group["normal"]))
        L = pq.read_table(M / "level_wide.parquet", columns=smp).to_pandas(); R = pq.read_table(M / "er_wide.parquet", columns=smp).to_pandas()
        L.index = allsites.values; R.index = allsites.values
        # universe rule (sa3_networks v0.4), always at the frozen 20-read threshold
        keep = np.ones(len(allsites), bool)
        for g in ("tumor", "normal"):
            r = R[self.group[g]].to_numpy(); l = L[self.group[g]].to_numpy(np.float32); meas = r >= MIN_READS
            keep &= (meas.sum(1) >= N_MIN) & ((meas & (l >= MIN_LEVEL)).sum(1) >= N_MIN)
        self.universe = pd.Index(allsites.values[keep])
        sites = allsites.values if sites is None else np.asarray(sites)
        sites = np.array([s for s in sites if s in L.index]); self.sites = sites
        self.lt = L.loc[sites, self.pairs.tumour].to_numpy(float); self.ln = L.loc[sites, self.pairs.normal].to_numpy(float)
        self.ct = R.loc[sites, self.pairs.tumour].to_numpy(float); self.cn = R.loc[sites, self.pairs.normal].to_numpy(float)
        self.mt = self.ct >= min_reads; self.mn = self.cn >= min_reads
        self.yt = np.where(self.mt, fu.logit(self.lt), np.nan); self.yn = np.where(self.mn, fu.logit(self.ln), np.nan)
        self.cov_t = cov.loc[self.pairs.tumour]; self.cov_n = cov.loc[self.pairs.normal]
        self.patients = self.pairs.patient.to_numpy(); self.multi_cohort = False
        self.in_univ = np.isin(sites, self.universe)
        del L, R

    def keep(self, idx):
        import copy
        idx = np.asarray(idx, int); c = copy.copy(self)
        for k in ("lt", "ln", "ct", "cn", "mt", "mn", "yt", "yn"): setattr(c, k, getattr(self, k)[:, idx])
        c.patients = self.patients[idx]; c.pairs = self.pairs.iloc[idx].reset_index(drop=True)
        c.cov_t = self.cov_t.iloc[idx]; c.cov_n = self.cov_n.iloc[idx]
        return c

    def dy(self): return self.yt - self.yn


def stats(co, model, extra_dX=None):
    """Per-site effect/se/n/df under M0, PD1 or M1 (fu_lib, unchanged), masked to the cohort's frozen universe."""
    if model == "M0":
        s = fu.stats_m0(co.dy())
    elif model == "PD1":
        dX = co.cov_t[fu.COVCOLS].to_numpy(float) - co.cov_n[fu.COVCOLS].to_numpy(float)
        if extra_dX is not None: dX = np.column_stack([dX, extra_dX])
        s = fu.stats_pd(co.dy(), dX)
    elif model == "PDX":                                                   # custom PD covariates only (D-057 C5 style)
        s = fu.stats_pd(co.dy(), extra_dX)
    elif model == "M1":
        s = fu.stats_pr(co.yt, co.yn, co.cov_t[fu.COVCOLS].to_numpy(float), co.cov_n[fu.COVCOLS].to_numpy(float))
    else:
        raise ValueError(model)
    s.index = co.sites; s.loc[~co.in_univ, ["effect", "se", "n"]] = np.nan
    return s


def rep(stats_by_cohort, family=None):
    return fu.replication_table(CAND, stats_by_cohort, "P", family=family)


def summarise(r, mask=DECM):
    t = (r.val_cohorts_testable > 0).to_numpy() & mask
    return {"testable": int(t.sum()), "replicated": int((r.replicated.to_numpy() & mask).sum()),
            "same_direction": int((t & r.val_same_direction.to_numpy()).sum())}


def ledger(aid, label, script, status, result, outputs="", deviation="", started=None):
    row = {"id": aid, "label": label, "started_kst": started or "", "finished_kst": time.strftime("%Y-%m-%d %H:%M:%S"),
           "script": script, "status": status, "result": result, "outputs": outputs, "deviation": deviation}
    pd.DataFrame([row]).to_csv(LEDGER, sep="\t", index=False, header=not LEDGER.exists(), mode="a")


class Log:
    def __init__(self, name): self.name = name; self.d = {}
    def __call__(self, k, v):
        self.d[k] = v; print(k, "=", json.dumps(v, default=str)[:800], flush=True)
    def save(self): json.dump(self.d, open(OUT / f"{self.name}_log.json", "w"), indent=1, default=str)


def now(): return time.strftime("%Y-%m-%d %H:%M:%S")
