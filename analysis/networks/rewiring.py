#!/usr/bin/env python3
"""SA3 step 3–4 (protocol v0.1 §3–§4, amendment v0.2): tumour-vs-normal rewiring within a cancer and
editing-hub dimensions.

Universe (v0.2, outcome-independent): L1 cis = all cis pairs tested in both groups; L1 trans = 200 seeded
random expressed genes per site; L2 = 100 seeded random partner sites per site. For every universe edge:
z = atanh(r) in tumour and in matched normal (masked Pearson on the residuals of sa3_networks; expression
uses the same covariate residuals as the L1 layer), Δ = z_T − z_N. Null: 1,000 permutations swapping the
T/N labels within patient (paired design); edge p = two-sided permutation p; BH across edges with both
groups measurable (n >= n_min). Edge classes (§3): gain / loss / sign_reversal / magnitude_change /
ambiguous among edges with FDR < 0.05, using the L1/L2 layer FDRs of sa3_networks; else 'stable'.
Site rewiring score D_s = mean |Δ| over universe edges tested with s; z vs the same permutations
(per-site mean |Δ_perm|); permutation p. Hub dimensions (tumour): prevalence, variability (sites_used),
L1 degree (cis+trans edges of the full network), L2 degree, rewiring z; hub_primary = top-10 % degree
(among sites with degree > 0) AND rewiring z >= 3 (bootstrap support: sa3_hub_stability).
Usage: rewiring.py --net DIR --cancer C --expr DIR --out DIR [--n_perm 1000] [--k_trans 200] [--k_l2 100]
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, str(Path(__file__).resolve().parent))
from network_common import SEED, load_cancer, build_universe, edge_q, weighted_group_corr, chunk_edges, incidence

ap = argparse.ArgumentParser()
ap.add_argument("--net", required=True); ap.add_argument("--cancer", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--expr", required=True); ap.add_argument("--n_perm", type=int, default=1000); ap.add_argument("--n_min", type=int, default=10)
ap.add_argument("--k_trans", type=int, default=200); ap.add_argument("--k_l2", type=int, default=100); ap.add_argument("--chunk", type=int, default=100_000)
a = ap.parse_args(); rng = np.random.default_rng(SEED); t0 = time.time()
D = load_cancer(a.net, a.cancer, a.expr)
if D is None:
    (Path(a.out) / a.cancer).mkdir(parents=True, exist_ok=True); json.dump({"cancer": a.cancer, "skipped": "missing tumour or normal group"}, open(Path(a.out) / a.cancer / "summary.json", "w")); sys.exit(0)
N = D["N"]; sid = D["sid"]; P = len(D["pairs"]); S = len(sid)
out = Path(a.out) / a.cancer; out.mkdir(parents=True, exist_ok=True)
if P < a.n_min:
    json.dump({"cancer": a.cancer, "n_pairs": P, "skipped": "fewer than n_min pairs"}, open(out / "summary.json", "w")); sys.exit(0)
U = build_universe(D, a.k_trans, a.k_l2)
# permutation design: row 0 = observed labels, rows 1..n_perm = within-patient swaps
sw = np.concatenate([np.zeros((1, P), np.float32), (rng.random((a.n_perm, P)) < 0.5).astype(np.float32)])
W = 1 - sw
LAYER_FILE = {"L1cis": ("l1_cis.tsv.gz", 0.05, ["site_id", "gene_id"]), "L1trans": ("l1_trans.tsv.gz", 0.01, ["site_id", "gene_id"]),
              "L2": ("l2_coediting.tsv.gz", 0.05, ["site_a", "site_b"])}
results = {}; psum_all = np.zeros((a.n_perm + 1, S)); pn_all = np.zeros((a.n_perm + 1, S))
for lname in U:
    si, pj, kind = U[lname]; E = len(si)
    d_obs = np.full(E, np.nan); rT = np.full(E, np.nan); rN = np.full(E, np.nan); nT = np.zeros(E); nN = np.zeros(E); cnt = np.zeros(E); nvalid = np.zeros(E)
    for c0 in range(0, E, a.chunk):
        c1 = min(E, c0 + a.chunk)
        A_T, B_T, A_N, B_N = chunk_edges(D, U, lname, c0, c1)
        QT = edge_q(A_T, B_T); QN = edge_q(A_N, B_N)
        r1, n1, r2, n2 = weighted_group_corr(QT, QN, W, sw, sw, W, a.n_min)        # (n_perm+1, E_chunk)
        dz = np.arctanh(np.clip(r1, -0.999, 0.999)) - np.arctanh(np.clip(r2, -0.999, 0.999))
        d0 = dz[0]; d_obs[c0:c1] = d0; rT[c0:c1] = r1[0]; rN[c0:c1] = r2[0]; nT[c0:c1] = n1[0]; nN[c0:c1] = n2[0]
        okm = ~np.isnan(dz)                                                           # testable (both groups n >= n_min) per row
        ad = np.abs(np.nan_to_num(dz))
        # edge p: among permutations where the edge is testable, fraction with |Δ_perm| >= |Δ_obs| (only edges testable in row 0 are kept)
        cnt[c0:c1] = ((ad[1:] >= ad[0][None, :]) & okm[1:]).sum(0); nvalid[c0:c1] = okm[1:].sum(0)
        inc = incidence(U, lname, c0, c1, S)
        psum_all += (inc.T @ ad.T).T                                                  # per-site sum |Δ| per row (untestable edges contribute 0 …)
        pn_all += (inc.T @ okm.astype(np.float64).T).T                                # … and are not counted in that row's denominator
        print(lname, "chunk", c0, "/", E, f"{time.time() - t0:.0f}s", flush=True)
    ok = ~np.isnan(d_obs)
    fname, thr, key = LAYER_FILE[lname]
    df = pd.DataFrame({key[0]: sid[si], key[1]: (D["genes"][pj] if kind == "gene" else sid[pj]),
                       "r_T": rT, "r_N": rN, "n_T": nT.astype(int), "n_N": nN.astype(int), "delta_z": d_obs, "n_perm_valid": nvalid.astype(int), "p_perm": (cnt + 1) / (nvalid + 1)})[ok]
    df["fdr"] = multipletests(df.p_perm, method="fdr_bh")[1] if len(df) else []
    t = pd.read_csv(N / f"tumor/{fname}", sep="\t").set_index(key).fdr; n = pd.read_csv(N / f"normal/{fname}", sep="\t").set_index(key).fdr
    idx = pd.MultiIndex.from_frame(df[key])
    fT = np.nan_to_num(t.reindex(idx).to_numpy(), nan=1.0); fN = np.nan_to_num(n.reindex(idx).to_numpy(), nan=1.0)
    df["fdr_T"] = fT; df["fdr_N"] = fN
    both = (fT < thr) & (fN < thr)
    cls = np.where((fT < thr) & (fN >= 0.2), "gain", np.where((fN < thr) & (fT >= 0.2), "loss",
          np.where(both & (np.sign(df.r_T) != np.sign(df.r_N)), "sign_reversal", np.where(both, "magnitude_change", "ambiguous"))))
    df["class"] = np.where(df.fdr < 0.05, cls, "stable")
    df.to_csv(out / f"rewiring_{lname}.tsv.gz", sep="\t", index=False, compression="gzip")
    results[lname] = {"edges_universe": int(E), "edges_tested": int(len(df)), "rewired_fdr05": int((df.fdr < 0.05).sum()),
                      **{c: int((df["class"] == c).sum()) for c in ["gain", "loss", "sign_reversal", "magnitude_change", "ambiguous"]}}
    print(lname, results[lname], flush=True)

# site rewiring score D_s (observed = row 0) and its permutation null (rows 1..n_perm)
with np.errstate(invalid="ignore", divide="ignore"):
    Dmat = psum_all / pn_all                                                          # NaN where a site has no testable edge in that row
Dobs = Dmat[0]; Dperm = Dmat[1:]
with np.errstate(invalid="ignore"):
    mu = np.nanmean(Dperm, 0); sdv = np.nanstd(Dperm, 0); nval = np.sum(~np.isnan(Dperm), 0)
hub = pd.DataFrame({"site_id": sid, "D_s": Dobs, "n_edges_tested": pn_all[0].astype(int), "n_perm_valid": nval})
hub["rewiring_z"] = (Dobs - mu) / (sdv + 1e-9); hub["D_null_mu"] = mu; hub["D_null_sd"] = sdv
hub["rewiring_p_perm"] = (np.nansum(Dperm >= Dobs[None, :], 0) + 1) / (nval + 1)
hub.loc[(pn_all[0] == 0) | (nval < a.n_perm // 2), ["rewiring_z", "rewiring_p_perm"]] = np.nan
# global component: real T vs N groups differ more than label-mixed groups for most sites (D-032); the centred
# score is reported for sensitivity only — the hub call keeps the protocol definition (z >= 3).
hub["rewiring_z_centered"] = hub.rewiring_z - np.nanmedian(hub.rewiring_z)
# degrees from the full L1/L2 layers (tumour)
degT = {}
for lname, (fname, thr, key) in LAYER_FILE.items():
    t = pd.read_csv(N / f"tumor/{fname}", sep="\t")
    rcol = "r" if "r" in t.columns else "rho"
    t = t[(t.fdr < thr) & (t[rcol].abs() >= (0.2 if lname == "L1trans" else 0.3 if lname == "L2" else 0.0))]
    degT[lname] = t.groupby(key[0]).size() if lname != "L2" else pd.concat([t.site_a, t.site_b]).value_counts()
hub["deg_L1"] = hub.site_id.map(degT["L1cis"].add(degT["L1trans"], fill_value=0)).fillna(0).astype(int)
hub["deg_L2"] = hub.site_id.map(degT["L2"]).fillna(0).astype(int)
su = pd.read_csv(N / "tumor/sites_used.tsv", sep="\t").set_index("site_id").reindex(sid)
hub["prevalence_T"] = su.prevalence.to_numpy(); hub["variability_T"] = su.variability.to_numpy(); hub["mean_level_T"] = su.mean_level.to_numpy()
deg = hub.deg_L1 + hub.deg_L2
hub["hub_primary"] = ((deg >= np.nanpercentile(deg[deg > 0], 90)) if (deg > 0).any() else False) & (hub.rewiring_z >= 3)
hub.to_csv(out / "hub_dimensions.tsv", sep="\t", index=False)
summ = {"cancer": a.cancer, "n_pairs": P, "common_sites": int(S), "n_perm": a.n_perm, "k_trans": a.k_trans, "k_l2": a.k_l2, **results,
        "hubs_primary": int(hub.hub_primary.sum()), "rewiring_z_median": float(np.nanmedian(hub.rewiring_z)),
        "sites_rewiring_z_ge3": int((hub.rewiring_z >= 3).sum()), "runtime_s": int(time.time() - t0)}
json.dump(summ, open(out / "summary.json", "w"), indent=1); print(summ, flush=True)
