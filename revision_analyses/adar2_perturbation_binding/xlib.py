"""Shared paths and helpers for the 2026-11-19 external ADAR2 evidence study (spec: docs/adar2_external_2026-11-19/)."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
R49 = ROOT / "results/adjustment_reassessment"
FU = ROOT / "results/replication_audit"
OUT = ROOT / "results/adar2_perturbation_binding"
EXT = D / "external"
WORK = D / "intermediate/adar2_external_2026-11-19"          # node-local BAM-derived quantifications (regenerable)
SCR = Path("scratch/a549_adar2_2026-11-19")

import numpy as np
import pandas as pd
from scipy import special

def overlaps(a, b, pad=0):
    """Boolean per row of a: overlaps any interval of b on same chrom+strand (closed intervals, padded)."""
    res = np.zeros(len(a), bool)
    for (c, s), g in a.groupby(["chrom", "strand"]):
        h = b[(b.chrom == c) & (b.strand == s)].sort_values("start")
        if h.empty: continue
        hs, he = h.start.to_numpy() - pad, h.end.to_numpy() + pad
        emax = np.maximum.accumulate(he)
        i = np.searchsorted(hs, g.end.to_numpy() + pad, side="right") - 1
        ok = (i >= 0) & (emax[np.clip(i, 0, None)] >= g.start.to_numpy() - pad)
        res[g.index.to_numpy()] = ok
    return res

def merge(df):
    out = []
    for (c, s), g in df.sort_values("start").groupby(["chrom", "strand"]):
        cs = ce = None
        for st_, en in zip(g.start, g.end):
            if cs is None: cs, ce = st_, en
            elif st_ <= ce + 1: ce = max(ce, en)
            else: out.append((c, cs, ce, s)); cs, ce = st_, en
        out.append((c, cs, ce, s))
    return pd.DataFrame(out, columns=["chrom", "start", "end", "strand"])

def dist_to(sites, ivl):
    """Distance (nt) from each site to nearest interval on the same strand (0 if inside); inf if none."""
    d = np.full(len(sites), np.inf)
    for (c, s), g in sites.groupby(["chrom", "strand"]):
        h = ivl[(ivl.chrom == c) & (ivl.strand == s)].sort_values("start")
        if h.empty: continue
        hs, he = h.start.to_numpy(), h.end.to_numpy(); p = g.pos.to_numpy()
        i = np.searchsorted(hs, p, side="right") - 1
        emax = np.maximum.accumulate(he)
        inside = (i >= 0) & (emax[np.clip(i, 0, None)] >= p)
        left = np.where(i >= 0, p - emax[np.clip(i, 0, None)], np.inf)
        right = np.where(i + 1 < len(hs), hs[np.clip(i + 1, None, len(hs) - 1)] - p, np.inf)
        d[g.index.to_numpy()] = np.where(inside, 0, np.minimum(np.where(left > 0, left, np.inf), np.where(right > 0, right, np.inf)))
    return d

def fit_fdist(x, d):
    """limma::fitFDist (moment estimation on log scale) for variances x with df d."""
    ok = np.isfinite(x) & (d > 0) & (x > 0); x, d = x[ok], d[ok]
    zz = np.log(x) - special.digamma(d / 2) + np.log(d / 2); em = zz.mean()
    ev = np.mean((zz - em) ** 2) * len(zz) / (len(zz) - 1) - np.mean(special.polygamma(1, d / 2))
    if ev <= 0: return np.inf, np.exp(em)
    # trigamma inverse (Newton, limma's trigammaInverse)
    yv = 0.5 + 1 / ev
    for _ in range(50):
        tri = special.polygamma(1, yv); dif = tri * (1 - tri / ev) / special.polygamma(2, yv); yv += dif
        if np.max(-dif / yv) < 1e-8: break
    d0 = 2 * yv; s0 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2)); return d0, s0
