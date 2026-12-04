#!/usr/bin/env python3
"""D-057 shared helpers. Reuses the D-051 tested library (fu_lib) unchanged so that every full-sample recomputation is the
D-056 primary analysis by construction. Plan: docs/manuscript/luad_robustness_2026-11-20/analysis/analysis_plan_2026-11-20.md"""
import sys, json, time, hashlib
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src/revision_2026-11-18_followup"))
import fu_lib as fu                                   # noqa: E402
from fu_lib import bh, logit, D, R49, R50, A          # noqa: E402,F401

OUT = ROOT / "results/luad_robustness_2026-11-20"; OUT.mkdir(parents=True, exist_ok=True)
DOC = ROOT / "docs/manuscript/luad_robustness_2026-11-20"
LEDGER = DOC / "run_ledger.tsv"
SEED = 20261120
MAT = {S: D / f"intermediate/sa1_{S}_cohort/matrix" for S in ("gate3", "gate3b")}

PV = pd.read_csv(A / "per_cancer_effects_gate3b.tsv.gz", sep="\t", index_col=0)
PC = pd.read_csv(A / "per_cancer_effects_gate3.tsv.gz", sep="\t", index_col=0)
C2 = pd.read_csv(R49 / "r01_C2_site_cancer.tsv", sep="\t")
T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
LU = T2[T2.cancer == "LUAD"].set_index("site_id")
_sub = C2[C2.cancer == "LUAD"]
CAND = pd.DataFrame({"direction": np.sign(_sub.effect.to_numpy())}, index=pd.Index(_sub.site_id, name="site_id"))
DECM = (CAND.direction < 0).to_numpy(); DEC = CAND.index[DECM]; INC = CAND.index[~DECM]
TS = {m: fu.table_stats(PV, m, "LUAD") for m in ("M0", "M1", "PD1")}
UNIV = {m: TS[m].n.reindex(CAND.index).notna().to_numpy() for m in TS}
MAP = pd.read_csv(R50 / "v03_mapping_ambiguity.tsv", sep="\t").set_index("site_id")
FLAG = (MAP.mapping_ambiguous.reindex(CAND.index).fillna(False).astype(bool) |
        LU.technical_concern.reindex(CAND.index).fillna(False).astype(bool))


def cstats(co, m, univ=None):
    """fu.cohort_stats restricted to the frozen per-model site universe (as D-051 a02)."""
    s = fu.cohort_stats(co, m); u = UNIV[m] if univ is None else univ
    s.loc[~u, ["effect", "se", "n"]] = np.nan
    return s


def rep(stats_, family=None, cand=CAND):
    """D-056 primary procedure P; returns the replication table."""
    return fu.replication_table(cand, {"LUAD": stats_}, "P", family=family)


def summarise(r, mask=DECM):
    t = (r.val_cohorts_testable > 0).to_numpy() & mask
    return {"testable": int(t.sum()), "replicated": int((r.replicated.to_numpy() & mask).sum()),
            "same_direction": int((t & r.val_same_direction.to_numpy()).sum())}


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def ledger(aid, label, script, status, result, outputs="", deviation="", started=None):
    """Append one row to the run ledger (never rewrites earlier rows)."""
    LEDGER.parent.mkdir(parents=True, exist_ok=True)
    new = not LEDGER.exists()
    row = {"id": aid, "label": label, "started_kst": started or "", "finished_kst": time.strftime("%Y-%m-%d %H:%M:%S"),
           "script": script, "status": status, "result": result, "outputs": outputs, "deviation": deviation}
    pd.DataFrame([row]).to_csv(LEDGER, sep="\t", index=False, header=new, mode="a")


class Log:
    def __init__(self, name): self.name = name; self.d = {}
    def __call__(self, k, v):
        self.d[k] = v; print(k, "=", json.dumps(v, default=str)[:600], flush=True)
    def save(self): json.dump(self.d, open(OUT / f"{self.name}_log.json", "w"), indent=1, default=str)


def now(): return time.strftime("%Y-%m-%d %H:%M:%S")
