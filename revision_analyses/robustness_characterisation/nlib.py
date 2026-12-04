#!/usr/bin/env python3
"""D-062 shared helpers. Reuses the D-061 library (vlib) and the D-051 statistics (fu_lib) unchanged.
Plan: docs/plans/robustness_characterisation_plan.md"""
import sys, json, time
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "revision_analyses/second_cohort_validation"))
import vlib as v                                                            # noqa: E402
from vlib import fu, CAND, DECM, DEC, DISC                                 # noqa: E402,F401

OUT = ROOT / "results/robustness_characterisation"; OUT.mkdir(parents=True, exist_ok=True)
DOC = ROOT / "provenance"; LEDGER = DOC / "run_ledger.tsv"
V61 = ROOT / "results/second_cohort_validation/GSE140343"
D = v.D
SEED = 20261126
ANNOT = ROOT / "results/adjustment_reassessment/candidate_assessment_C2_cancer_specific.tsv.gz"


def gse87340_stats():
    """GSE87340 M0 per-site stats exactly as v01 V6/V7 (D-057 per-cancer table)."""
    PV = pd.read_csv(fu.A / "per_cancer_effects_validation.tsv.gz", sep="\t", index_col=0)
    T = fu.table_stats(PV, "M0", "LUAD").reindex(CAND.index)
    T.loc[~T.n.notna(), "effect"] = np.nan
    return T


def frozen_sets():
    """Return dict of site-id Index for D591, R420, R172 and the per-cohort replicated flags (gate: 172/420/395/196)."""
    r140 = pd.read_csv(V61 / "V1_site_results.tsv.gz", sep="\t", index_col=0).reindex(CAND.index)
    r87 = v.rep({"LUAD": gse87340_stats()})
    r7 = pd.read_csv(V61 / "V7_two_cohort_site_results.tsv.gz", sep="\t", index_col=0).reindex(CAND.index)
    rep140 = r140.replicated.astype(bool).to_numpy() & DECM
    rep87 = r87.replicated.to_numpy() & DECM
    rep7 = r7.replicated.astype(bool).to_numpy() & DECM
    S = {"D591": CAND.index[DECM], "R420": CAND.index[rep7], "R172": CAND.index[rep87 & rep140],
         "R395_GSE140343": CAND.index[rep140], "R196_GSE87340": CAND.index[rep87]}
    n = {k: len(x) for k, x in S.items()}
    assert n == {"D591": 591, "R420": 420, "R172": 172, "R395_GSE140343": 395, "R196_GSE87340": 196}, n
    return S, r140, r87, r7


def ledger(aid, label, script, status, result, outputs="", deviation="", started=None):
    row = {"id": aid, "label": label, "started_kst": started or "", "finished_kst": time.strftime("%Y-%m-%d %H:%M:%S"),
           "script": script, "status": status, "result": result, "outputs": outputs, "deviation": deviation}
    pd.DataFrame([row]).to_csv(LEDGER, sep="\t", index=False, header=not LEDGER.exists(), mode="a")


class Log:
    def __init__(self, name): self.name = name; self.d = {}
    def __call__(self, k, val):
        self.d[k] = val; print(k, "=", json.dumps(val, default=str)[:1000], flush=True)
    def save(self): json.dump(self.d, open(OUT / f"{self.name}_log.json", "w"), indent=1, default=str)


def now(): return time.strftime("%Y-%m-%d %H:%M:%S")
