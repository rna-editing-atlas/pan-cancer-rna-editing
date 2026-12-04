#!/usr/bin/env python3
"""SA3 hub bootstrap stability (protocol v0.1 §4 / v0.2; approximation recorded in D-030).
200 resamples (with replacement) of patient pairs. In each resample, on the SAME outcome-independent universe
as sa3_rewiring (cis: all tested pairs; trans: k_trans seeded genes/site; L2: k_l2 seeded partners/site):
  degree   = universe edges significant in the resampled tumour group (t-test on r, BH within layer over the
             universe, layer thresholds cis FDR<0.05 / trans FDR<0.01 & |r|>=0.2 / L2 FDR<0.05 & |r|>=0.3);
  D_s      = mean |Δz| over universe edges measurable in both resampled groups;
  z        = (D_s − μ_null) / σ_null with the per-site permutation null (μ, σ) estimated once on the observed
             data by sa3_rewiring (1,000 within-patient swaps) — D-030 approximation.
Hub-primary in a resample = top-10 % degree (among degree > 0) AND z >= 3. Outputs per site: bootstrap
frequency of hub_primary (top 5/10/20 %), of top-10 % degree, of z >= 3; hub_final = observed hub_primary
AND freq(top-10 %) >= 0.70.
Usage: hub_stability.py --net DIR --rew DIR --cancer C --expr DIR --out DIR [--n_boot 200]
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from network_common import SEED, load_cancer, build_universe, edge_q, weighted_group_corr, chunk_edges, incidence, bh_threshold, t_p

ap = argparse.ArgumentParser()
ap.add_argument("--net", required=True); ap.add_argument("--rew", required=True); ap.add_argument("--cancer", required=True)
ap.add_argument("--expr", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--n_boot", type=int, default=200); ap.add_argument("--n_min", type=int, default=10)
ap.add_argument("--k_trans", type=int, default=200); ap.add_argument("--k_l2", type=int, default=100); ap.add_argument("--chunk", type=int, default=100_000)
a = ap.parse_args(); rng = np.random.default_rng(SEED); t0 = time.time()
D = load_cancer(a.net, a.cancer, a.expr)
if D is None:
    (Path(a.out) / a.cancer).mkdir(parents=True, exist_ok=True); json.dump({"cancer": a.cancer, "skipped": "missing tumour or normal group"}, open(Path(a.out) / a.cancer / "summary.json", "w")); sys.exit(0)
sid = D["sid"]; P = len(D["pairs"]); S = len(sid)
out = Path(a.out) / a.cancer; out.mkdir(parents=True, exist_ok=True)
hub_obs = pd.read_csv(Path(a.rew) / a.cancer / "hub_dimensions.tsv", sep="\t").set_index("site_id").reindex(sid)
if P < a.n_min or "D_null_mu" not in hub_obs.columns:
    json.dump({"cancer": a.cancer, "n_pairs": P, "skipped": "fewer than n_min pairs or no rewiring output"}, open(out / "summary.json", "w")); sys.exit(0)
null_mu = hub_obs.D_null_mu.to_numpy(); null_sd = hub_obs.D_null_sd.to_numpy()
U = build_universe(D, a.k_trans, a.k_l2)
# bootstrap design: row 0 = observed (all ones), rows 1..n_boot = multiplicity counts of each pair
C = np.concatenate([np.ones((1, P), np.float32), np.stack([np.bincount(rng.integers(0, P, P), minlength=P) for _ in range(a.n_boot)]).astype(np.float32)])
B = a.n_boot + 1
THR = {"L1cis": (0.05, 0.0), "L1trans": (0.01, 0.2), "L2": (0.05, 0.3)}
deg = np.zeros((B, S)); dsum = np.zeros((B, S)); dn = np.zeros((B, S))
for lname in U:
    si, pj, kind = U[lname]; E = len(si); q, rmin = THR[lname]
    # candidate p-values (p < 0.05 can only ever be BH-significant at q <= 0.05) kept per resample for the BH cut
    cand_p = [[] for _ in range(B)]; cand_e = [[] for _ in range(B)]
    for c0 in range(0, E, a.chunk):
        c1 = min(E, c0 + a.chunk)
        A_T, B_T, A_N, B_N = chunk_edges(D, U, lname, c0, c1)
        QT = edge_q(A_T, B_T); QN = edge_q(A_N, B_N)
        rT, nT, rN, nN = weighted_group_corr(QT, QN, C, None, None, C, a.n_min)           # (B, E_chunk)
        dz = np.arctanh(np.clip(rT, -0.999, 0.999)) - np.arctanh(np.clip(rN, -0.999, 0.999))
        okc = ~np.isnan(dz); inc = incidence(U, lname, c0, c1, S)
        dsum += (inc.T @ (np.abs(np.nan_to_num(dz))).T).T; dn += (inc.T @ okc.astype(np.float64).T).T
        p = t_p(rT, nT, D["q"]); p = np.where(np.isnan(rT) | np.isnan(p) | (np.abs(rT) < rmin), 1.0, p)
        bi, ei = np.where(p < 0.05)
        for b in np.unique(bi):
            m = bi == b; cand_p[b].append(p[b, ei[m]].astype(np.float32)); cand_e[b].append((ei[m] + c0).astype(np.int64))
        print(lname, "chunk", c0, "/", E, f"{time.time() - t0:.0f}s", flush=True)
    for b in range(B):
        if not cand_p[b]:
            continue
        pb = np.concatenate(cand_p[b]); eb = np.concatenate(cand_e[b])
        cut = bh_threshold(np.sort(pb), E, q)
        sig = eb[pb <= cut] if cut >= 0 else np.array([], dtype=int)
        deg[b] += np.bincount(si[sig], minlength=S)
        if kind == "site":
            deg[b] += np.bincount(pj[sig], minlength=S)
    print(lname, "done", f"{time.time() - t0:.0f}s", flush=True)
with np.errstate(invalid="ignore", divide="ignore"):
    Dm = dsum / dn
z = (Dm - null_mu[None, :]) / (null_sd[None, :] + 1e-9)
freq = {}; freq_deg = {}
for qq in (5, 10, 20):
    top = np.zeros((B, S), bool)
    for b in range(B):
        d = deg[b]
        if (d > 0).any():
            top[b] = d >= np.nanpercentile(d[d > 0], 100 - qq)
    freq_deg[qq] = top[1:].mean(0); freq[qq] = (top[1:] & (z[1:] >= 3)).mean(0)
res = pd.DataFrame({"site_id": sid, "hub_primary_obs": hub_obs.hub_primary.to_numpy(),
                    "deg_universe_obs": deg[0], "rewiring_z_universe_obs": z[0],
                    "boot_freq_hub_top10": freq[10], "boot_freq_hub_top5": freq[5], "boot_freq_hub_top20": freq[20],
                    "boot_freq_top10_degree": freq_deg[10], "boot_freq_rewiring_z_ge3": (z[1:] >= 3).mean(0)})
res["hub_final"] = res.hub_primary_obs.fillna(False).astype(bool) & (res.boot_freq_hub_top10 >= 0.70)
res.to_csv(out / "hub_stability.tsv", sep="\t", index=False)
summ = {"cancer": a.cancer, "n_pairs": P, "n_boot": a.n_boot, "k_trans": a.k_trans, "k_l2": a.k_l2,
        "hubs_primary_obs": int(res.hub_primary_obs.fillna(False).sum()), "hubs_final_stable": int(res.hub_final.sum()),
        "stable_top5": int((res.boot_freq_hub_top5 >= 0.7).sum()), "stable_top20": int((res.boot_freq_hub_top20 >= 0.7).sum()),
        "runtime_s": int(time.time() - t0)}
json.dump(summ, open(out / "summary.json", "w"), indent=1); print(summ, flush=True)
