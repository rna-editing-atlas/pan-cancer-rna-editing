"""Shared paths and helpers for the 2026-11-20 ADAR1 integration study (spec: docs/adar1_integration_2026-11-20/).
Interval helpers are copied unchanged from revision_analyses/adar2_perturbation_binding/xlib.py (validated there by tests/test_x.py);
they are copied rather than imported so that the ADAR2 study directory stays frozen."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import special

ROOT = Path(__file__).resolve().parents[2]
D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
R49 = ROOT / "results/adjustment_reassessment"
FU = ROOT / "results/replication_audit"
X2 = ROOT / "results/adar2_perturbation_binding"                 # read-only (ADAR2 study, frozen)
OUT = ROOT / "results/adar1_perturbation_binding"
EXT = D / "external/adar1_binding_2026-11-20"
WORK = D / "intermediate/adar1_integration_2026-11-20"          # node-local regenerable quantifications
A2W = D / "intermediate/adar2_external_2026-11-19"               # existing A549 BAMs (read-only)
CHAIN = D / "reference/ucsc_liftover/hg19ToHg38.over.chain.gz"
SEED = 20261120
PY = "python"
SIF = __import__("os").environ.get("EDITING_CONTAINER", "rna-editing.sif")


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
    """Distance (nt) from each site (column pos) to nearest interval on the same strand (0 if inside); inf if none.
    `sites` must have a RangeIndex (positional)."""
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
    yv = 0.5 + 1 / ev
    for _ in range(50):
        tri = special.polygamma(1, yv); dif = tri * (1 - tri / ev) / special.polygamma(2, yv); yv += dif
        if np.max(-dif / yv) < 1e-8: break
    d0 = 2 * yv; s0 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2)); return d0, s0


_LO = None
def lift_intervals(df, label, audit):
    """Lift closed 1-based intervals [start, end] hg19->hg38 with UCSC chain. Keep only unique, same-chromosome,
    same-orientation conversions whose length changes by <=10% (min 1 nt). Strand is flipped if the chain inverts.
    Appends a provenance row to `audit` and returns the lifted frame with column hg19_start/hg19_end kept."""
    global _LO
    if _LO is None:
        from pyliftover import LiftOver
        _LO = LiftOver(str(CHAIN))
    out = []; st = {"mapped": 0, "unmapped": 0, "multi": 0, "chrom_or_orientation_change": 0, "length_change": 0}
    for r in df.itertuples(index=False):
        a = _LO.convert_coordinate(r.chrom, int(r.start) - 1); b = _LO.convert_coordinate(r.chrom, int(r.end) - 1)
        if not a or not b: st["unmapped"] += 1; continue
        if len(a) > 1 or len(b) > 1: st["multi"] += 1; continue
        (ca, pa, sa, _), (cb, pb, sb, _) = a[0], b[0]
        if not (ca == cb == r.chrom) or sa != sb: st["chrom_or_orientation_change"] += 1; continue
        lo_, hi = sorted((pa + 1, pb + 1)); L0 = int(r.end) - int(r.start); L1 = hi - lo_
        if abs(L1 - L0) > max(1, 0.1 * L0): st["length_change"] += 1; continue
        strand = r.strand if sa == "+" else {"+": "-", "-": "+"}.get(r.strand, r.strand)
        d = r._asdict(); d.update(chrom=ca, start=lo_, end=hi, strand=strand, hg19_start=int(r.start), hg19_end=int(r.end))
        out.append(d); st["mapped"] += 1
    audit.append({"layer": label, "input": len(df), **st})
    return pd.DataFrame(out)


def gene_ids(series):
    """Split ';'-joined versioned GENCODE gene ids into sets of unversioned ids."""
    return series.fillna("").astype(str).str.split(";").apply(lambda gs: {g.split(".")[0] for g in gs if g})
