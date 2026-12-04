#!/usr/bin/env python3
"""D-063 shared helpers. Frozen sets come from D-062 nlib.frozen_sets() (asserting 591/420/172/395/196).
Plan: docs/plans/functional_characterisation_plan.md"""
import sys, json, time
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "revision_analyses/robustness_characterisation"))
import nlib as n                                                            # noqa: E402
from nlib import v, fu, CAND, DECM                                          # noqa: E402,F401

# discovery cohort access through the unchanged D-061 CohortData (adds GSE40419 = discovery matrix)
v.COHORTS.setdefault("GSE40419", (v.D / "intermediate/discovery_cohort/matrix", v.D / "processed/discovery/expression",
                                  ROOT / "results/qc/discovery/exclusions.tsv", "GSE40419"))
COHORTS = ["GSE40419", "GSE87340", "GSE140343"]
OUT = ROOT / "results/functional_characterisation"; OUT.mkdir(parents=True, exist_ok=True)
DOC = ROOT / "provenance"; LEDGER = DOC / "run_ledger.tsv"
EXT = v.D / "external/functional_d063_2026-11-26"
REF = v.D / "reference"
FA = REF / "genome/GRCh38.gencode_v50.primary.fa"
SA2 = v.D / "processed/annotation/discovery_sites.annot.tsv.gz"
D62 = ROOT / "results/robustness_characterisation"
SEED = 20261126
NDRAW = 20


def ledger(aid, label, script, status, result, outputs="", deviation="", started=None):
    row = {"id": aid, "label": label, "started_kst": started or "", "finished_kst": time.strftime("%Y-%m-%d %H:%M:%S"),
           "script": script, "status": status, "result": result, "outputs": outputs, "deviation": deviation}
    pd.DataFrame([row]).to_csv(LEDGER, sep="\t", index=False, header=not LEDGER.exists(), mode="a")


class Log(n.Log):
    def save(self): json.dump(self.d, open(OUT / f"{self.name}_log.json", "w"), indent=1, default=str)


def now(): return time.strftime("%Y-%m-%d %H:%M:%S")


def site_table():
    """Set + background site table with strata (written by a00)."""
    return pd.read_csv(OUT / "a00_sites.tsv.gz", sep="\t", index_col=0)


def matched_draws(T, set_col, ndraw=NDRAW, seed=SEED):
    """For each set site, draw ndraw background sites from its stratum (without replacement within the site).
    Returns DataFrame (set_site, draw, bg_site). Stratum fallback is precomputed in a00 (column 'stratum')."""
    rng = np.random.default_rng(seed)
    bg = T[T.role == "background"]; pool = {s: g.index.to_numpy() for s, g in bg.groupby("stratum")}
    rows = []
    for s, r in T[T[set_col]].iterrows():
        p = pool.get(r.stratum, np.array([]))
        if len(p) == 0: continue
        pick = rng.choice(p, size=ndraw, replace=len(p) < ndraw)
        rows += [(s, k, b) for k, b in enumerate(pick)]
    return pd.DataFrame(rows, columns=["set_site", "draw", "bg_site"])


def set_test(values, T, set_col, M, B=10000, seed=SEED, stat="mean"):
    """Observed stat over set sites vs B resamples taking one matched background site per set site.
    values: Series indexed by site (NaN = ineligible; such set sites and their draws are dropped)."""
    rng = np.random.default_rng(seed)
    obs_sites = [s for s in T.index[T[set_col]] if s in values.index and np.isfinite(values.get(s, np.nan))]
    W = M[M.set_site.isin(obs_sites)].copy(); W["val"] = values.reindex(W.bg_site).to_numpy()
    W = W[np.isfinite(W.val)]
    grp = {s: g.val.to_numpy() for s, g in W.groupby("set_site")}
    obs_sites = [s for s in obs_sites if s in grp]
    f = np.nanmean if stat == "mean" else np.nanmedian
    obs = float(f(values.reindex(obs_sites).to_numpy()))
    mats = np.column_stack([rng.choice(grp[s], size=B) for s in obs_sites]) if obs_sites else np.empty((B, 0))
    null = f(mats, axis=1) if obs_sites else np.full(B, np.nan)
    p = float((1 + min((null >= obs).sum(), (null <= obs).sum()) * 2) / (B + 1)); p = min(p, 1.0)
    return {"n_set": len(obs_sites), "observed": obs, "null_mean": float(np.mean(null)),
            "null_ci95": [float(np.quantile(null, 0.025)), float(np.quantile(null, 0.975))], "p_two_sided": p}


_fa = None
def fetch(chrom, start0, end0):
    """Genomic sequence [start0, end0) on + strand (pyfaidx-free: samtools faidx through pysam if present)."""
    global _fa
    if _fa is None:
        import pysam
        _fa = pysam.FastaFile(str(FA))
    return _fa.fetch(chrom, max(0, start0), end0).upper()


def revcomp(s): return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def oriented_window(site_id, flank):
    """Transcript-oriented DNA window centred on the site (length 2*flank+1); returns (seq, centre_index)."""
    chrom, pos, strand, _ = site_id.split(":"); pos = int(pos)
    s = fetch(chrom, pos - 1 - flank, pos + flank)
    if strand == "-": s = revcomp(s)
    return s, flank


def set_test_weighted(values, T, set_col, M, B=10000, seed=SEED):
    """Amendment A1: gene-weighted version of set_test (weight 1/number of eligible set sites in the same gene)."""
    rng = np.random.default_rng(seed)
    obs_sites = [s for s in T.index[T[set_col]] if s in values.index and np.isfinite(values.get(s, np.nan))]
    W = M[M.set_site.isin(obs_sites)].copy(); W["val"] = values.reindex(W.bg_site).to_numpy(); W = W[np.isfinite(W.val)]
    grp = {s: g.val.to_numpy() for s, g in W.groupby("set_site")}
    obs_sites = [s for s in obs_sites if s in grp]
    genes = T.loc[obs_sites, "gene"]; w = 1.0 / genes.map(genes.value_counts()).to_numpy(); w = w / w.sum()
    obs = float(np.sum(w * values.reindex(obs_sites).to_numpy()))
    mats = np.column_stack([rng.choice(grp[s], size=B) for s in obs_sites]); null = mats @ w
    p = min(1.0, float((1 + 2 * min((null >= obs).sum(), (null <= obs).sum())) / (B + 1)))
    return {"n_set": len(obs_sites), "n_genes": int(genes.nunique()), "observed": obs, "null_mean": float(null.mean()),
            "null_ci95": [float(np.quantile(null, 0.025)), float(np.quantile(null, 0.975))], "p_two_sided": p}
