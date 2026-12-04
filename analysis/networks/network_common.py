"""Shared SA3 machinery for rewiring.py and hub_stability.py (protocol v0.1 §3–§4, amendment v0.2).

Paired data for one cancer: tumour/normal residual matrices (sites) and expression residuals (genes) from
sa3_networks, restricted to patient pairs (t, n). Outcome-independent edge universe (v0.2): L1 cis = all cis
pairs tested in both groups; L1 trans = k_trans seeded random expressed genes per site; L2 = k_l2 seeded
random partner sites per site.

Correlations for many re-weightings at once: for an edge (A, B) with mask m = A observed (B complete), the
per-row quantities Q = (m, mA, mB, mAA, mBB, mAB) are computed once per edge chunk; any group defined by row
weights w (permutation indicator 0/1, bootstrap counts) has sums S = w @ Q, from which Pearson r and n follow
exactly (identical to the masked pairwise-complete correlation of the selected/duplicated rows). This turns
1,000 permutations x 10^7 edges into a handful of matrix products per chunk.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

SEED = 20260929


def load_cancer(net, cancer, expr):
    N = Path(net) / cancer
    if not (N / "tumor/residuals.parquet").exists() or not (N / "normal/residuals.parquet").exists():
        return None
    cov = pd.read_csv(Path(expr) / "covariates.tsv", sep="\t").set_index("sample")
    RT = pd.read_parquet(N / "tumor/residuals.parquet"); RN = pd.read_parquet(N / "normal/residuals.parquet")
    ET = pd.read_parquet(N / "tumor/expr_residuals.parquet"); EN = pd.read_parquet(N / "normal/expr_residuals.parquet")
    cs = RT.columns.intersection(RN.columns); genes = ET.columns.intersection(EN.columns)
    pt = cov.loc[RT.index, "patient_id"]; pn = cov.loc[RN.index, "patient_id"]
    pairs = [(t, n) for p in sorted(set(pt) & set(pn)) for t in pt.index[pt == p] for n in pn.index[pn == p]]
    T_s = [t for t, n in pairs]; N_s = [n for t, n in pairs]
    import json
    q = json.load(open(N / "tumor/summary.json")).get("design_cols", 4)
    return dict(N=N, cov=cov, q=q, sid=cs.to_numpy(), genes=genes.to_numpy(), pairs=pairs, T_s=T_s, N_s=N_s,
                X_T=RT.loc[T_s, cs].to_numpy(np.float32), X_N=RN.loc[N_s, cs].to_numpy(np.float32),
                G_T=ET.loc[T_s, genes].to_numpy(np.float32), G_N=EN.loc[N_s, genes].to_numpy(np.float32), RT=RT, RN=RN)


def build_universe(D, k_trans=200, k_l2=100, seed=SEED):
    """Returns {layer: (site_idx, partner_idx, kind)}; kind 'gene' (partner indexes D['genes']) or 'site'."""
    N = D["N"]; sid = D["sid"]; sidx = pd.Index(sid); gidx = pd.Index(D["genes"])
    U = {}
    t = pd.read_csv(N / "tumor/l1_cis.tsv.gz", sep="\t", usecols=["site_id", "gene_id"])
    n = pd.read_csv(N / "normal/l1_cis.tsv.gz", sep="\t", usecols=["site_id", "gene_id"])
    cis = t.merge(n).drop_duplicates(); cis = cis[cis.site_id.isin(sidx) & cis.gene_id.isin(gidx)]
    if len(cis):
        U["L1cis"] = (sidx.get_indexer(cis.site_id), gidx.get_indexer(cis.gene_id), "gene")
    if len(gidx):
        rs = np.random.default_rng(seed); k = min(k_trans, len(gidx))
        gj = np.concatenate([rs.choice(len(gidx), k, replace=False) for _ in sid])
        tr = pd.DataFrame({"s": np.repeat(np.arange(len(sid)), k), "g": gj}).drop_duplicates()
        U["L1trans"] = (tr.s.to_numpy(), tr.g.to_numpy(), "gene")
    if len(sid) > 1:
        rs = np.random.default_rng(seed); k = min(k_l2, len(sid) - 1)
        part = np.concatenate([rs.choice(np.delete(np.arange(len(sid)), i), k, replace=False) for i in range(len(sid))])
        ab = np.sort(np.column_stack([np.repeat(np.arange(len(sid)), k), part]), axis=1)
        l2 = pd.DataFrame(ab, columns=["a", "b"]).drop_duplicates()
        U["L2"] = (l2.a.to_numpy(), l2.b.to_numpy(), "site")
    return U


def edge_q(A, B):
    """A, B: (P, E) float32 (A may contain NaN; B NaN treated as missing too). Returns Q (6, P, E) float32."""
    m = ~np.isnan(A) & ~np.isnan(B)
    A0 = np.where(m, A, 0).astype(np.float32); B0 = np.where(m, B, 0).astype(np.float32)
    return np.stack([m.astype(np.float32), A0, B0, A0 * A0, B0 * B0, A0 * B0])


def corr_from_sums(S, n_min):
    """S: (6, W, E) sums. Returns r (W, E) with NaN where n < n_min or zero variance, and n (W, E)."""
    n, sA, sB, sAA, sBB, sAB = [S[i].astype(np.float64) for i in range(6)]
    with np.errstate(invalid="ignore", divide="ignore"):
        num = sAB - sA * sB / n
        den = np.sqrt((sAA - sA * sA / n) * (sBB - sB * sB / n))
        r = num / den
    r[(n < n_min) | ~np.isfinite(r)] = np.nan
    return r, n


def weighted_group_corr(QT, QN, wT_T, wT_N, wN_T, wN_N, n_min):
    """Weights (W, P) applied to the tumour-row quantities QT and normal-row quantities QN for the T group
    (wT_T, wT_N) and the N group (wN_T, wN_N); None = zero weight. Returns r_T, n_T, r_N, n_N each (W, E)."""
    def sums(wa, wb):
        out = None
        for w, Q in ((wa, QT), (wb, QN)):
            if w is None:
                continue
            s = np.stack([w @ Q[k] for k in range(6)])
            out = s if out is None else out + s
        return out
    rT, nT = corr_from_sums(sums(wT_T, wT_N), n_min); rN, nN = corr_from_sums(sums(wN_T, wN_N), n_min)
    return rT, nT, rN, nN


def center_pooled(BT, BN):
    """Shift partner values by their pooled per-edge mean (correlation-invariant; limits float32 cancellation)."""
    mu = np.nanmean(np.concatenate([BT, BN], 0), 0)
    return BT - mu, BN - mu


def chunk_edges(D, U, layer, c0, c1):
    """Edge chunk arrays for a layer: A_T, B_T, A_N, B_N (P, E_chunk)."""
    si, pj, kind = U[layer]; si = si[c0:c1]; pj = pj[c0:c1]
    A_T = D["X_T"][:, si]; A_N = D["X_N"][:, si]
    if kind == "gene":
        B_T = D["G_T"][:, pj]; B_N = D["G_N"][:, pj]
    else:
        B_T = D["X_T"][:, pj]; B_N = D["X_N"][:, pj]
    B_T, B_N = center_pooled(B_T, B_N)
    return A_T, B_T, A_N, B_N


def incidence(U, layer, c0, c1, n_sites):
    """Sparse (E_chunk, n_sites) edge→site incidence (both endpoints for L2)."""
    si, pj, kind = U[layer]; e = c1 - c0; rows = np.arange(e)
    if kind == "site":
        return sparse.csr_matrix((np.ones(2 * e, np.float32), (np.concatenate([rows, rows]), np.concatenate([si[c0:c1], pj[c0:c1]]))), shape=(e, n_sites))
    return sparse.csr_matrix((np.ones(e, np.float32), (rows, si[c0:c1])), shape=(e, n_sites))


def bh_threshold(p_sorted, m, q):
    """Largest p among sorted p-values with p_(i) <= i*q/m (m = total tests); -1 if none."""
    if len(p_sorted) == 0:
        return -1.0
    i = np.arange(1, len(p_sorted) + 1)
    ok = p_sorted <= i * q / m
    return p_sorted[np.max(np.where(ok)[0])] if ok.any() else -1.0


def t_p(r, n, q=4):
    """Correlation t-test between residual vectors: df = n - q - 1 (q design columns; protocol v0.4)."""
    from scipy import stats
    df = n - q - 1
    with np.errstate(invalid="ignore", divide="ignore"):
        t = r * np.sqrt(df / (1 - r ** 2))
    p = 2 * stats.t.sf(np.abs(t), np.maximum(df, 1))
    return np.where(df >= 1, p, np.nan)
