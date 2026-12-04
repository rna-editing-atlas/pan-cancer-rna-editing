#!/usr/bin/env python3
"""Rewiring statistical audit (2026-11-17, D-046). Reads the existing sa3_rewiring edge tables; no network is recomputed.

1. Resolution: smallest attainable permutation p (1/(B+1)), number of distinct within-patient label configurations
   (2^(pairs-1) distinct |Δ| values), minimum attainable BH-FDR per (cancer, layer) family.
2. Calibration of the parametric Fisher-z Δ test (SE = sqrt(1/(n_T-3)+1/(n_N-3)); exploratory per protocol v0.6):
   fraction of edges with parametric p < α among edges whose permutation p > 0.5 (a conservative null-enriched subset),
   for α = 0.01 and 0.001, against the nominal α.
3. Edge-level replication of discovery edges at parametric BH-FDR < 0.05 (within cancer–layer) in the independent
   validation cohort of the same cancer (HNSC, LIHC, LUAD; KIRC reported separately): same direction of Δz, one-sided
   parametric P < 0.05 in the discovery direction; baseline = the same quantities for 2,000 random discovery edges.
Outputs: results/tables/audit/rewiring_resolution_audit.tsv, rewiring_parametric_replication.tsv
"""
import math
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]; D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data"))) / "processed"
OUT = ROOT / "results/tables/audit"; rng = np.random.default_rng(20261117)
PAIRS = {"BRCA": 14, "HNSC": 58, "KIRC": 11, "LIHC": 50, "LUAD": 58, "STAD": 59, "THCA": 55}
KEY = {"L1cis": ["site_id", "gene_id"], "L1trans": ["site_id", "gene_id"], "L2": ["site_a", "site_b"]}
def par(e):
    se = np.sqrt(1 / (e.n_T - 3) + 1 / (e.n_N - 3)); z = e.delta_z / se
    return z, 2 * stats.norm.sf(np.abs(z))
res, rep = [], []
for c, npairs in PAIRS.items():
    for l in ("L1cis", "L1trans", "L2"):
        f = D / f"discovery/rewiring/{c}/rewiring_{l}.tsv.gz"
        e = pd.read_csv(f, sep="\t"); E = len(e); B = int(e.n_perm_valid.max())
        z, pz = par(e); fp = multipletests(pz, method="fdr_bh")[1]
        nul = e.p_perm > 0.5
        distinct = 2 ** (npairs - 1)
        pmin = max(1 / (B + 1), 1 / distinct)
        res.append({"cancer": c, "layer": l, "pairs": npairs, "edges": E, "permutations": B, "distinct_label_configs_|delta|": distinct,
                    "min_perm_p": round(pmin, 6), "min_attainable_bh_fdr_one_edge": round(min(1.0, pmin * E), 1),
                    "edges_needed_at_floor_for_fdr05": math.ceil(pmin * E / 0.05), "edges_at_floor": int((e.p_perm <= 1 / (B + 0.5)).sum()),
                    "perm_fdr05": int((e.fdr < 0.05).sum()), "min_perm_fdr": round(float(e.fdr.min()), 3),
                    "param_fdr05": int((fp < 0.05).sum()),
                    "param_p01_in_null_subset": round(float((pz[nul] < 0.01).mean()), 5), "param_p001_in_null_subset": round(float((pz[nul] < 0.001).mean()), 6),
                    "spearman_param_vs_perm_p": round(float(stats.spearmanr(pz, e.p_perm)[0]), 3)})
        vf = D / f"validation/rewiring/{c}/rewiring_{l}.tsv.gz"
        if not vf.exists():
            continue
        v = pd.read_csv(vf, sep="\t").set_index(KEY[l])
        sel = e[fp < 0.05].set_index(KEY[l]); rnd = e.sample(min(2000, E), random_state=1).set_index(KEY[l])
        for lab, d in (("discovery_param_fdr05", sel), ("random_discovery_edges", rnd)):
            j = d[["delta_z"]].join(v[["delta_z", "n_T", "n_N", "p_perm"]], rsuffix="_val", how="inner")
            if not len(j):
                rep.append({"cancer": c, "layer": l, "set": lab, "discovery_edges": len(d), "tested_in_validation": 0}); continue
            se = np.sqrt(1 / (j.n_T - 3) + 1 / (j.n_N - 3)); zv = j.delta_z_val / se * np.sign(j.delta_z)
            same = (np.sign(j.delta_z_val) == np.sign(j.delta_z))
            rep.append({"cancer": c, "layer": l, "set": lab, "discovery_edges": len(d), "tested_in_validation": len(j),
                        "same_direction": int(same.sum()), "same_direction_frac": round(float(same.mean()), 3),
                        "binom_p_direction": float(stats.binomtest(int(same.sum()), len(j), 0.5, alternative="greater").pvalue),
                        "one_sided_param_p05": int((stats.norm.sf(zv) < 0.05).sum()), "validation_perm_p05_same_dir": int(((j.p_perm < 0.05) & same).sum())})
        print(c, l, "done", flush=True)
R = pd.DataFrame(res); P = pd.DataFrame(rep)
R.to_csv(OUT / "rewiring_resolution_audit.tsv", sep="\t", index=False); P.to_csv(OUT / "rewiring_parametric_replication.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(R.to_string(index=False)); print(P.to_string(index=False))
ok = R.cancer != "KIRC"
print(f"\nparametric FDR<0.05 edges excluding KIRC: {int(R[ok].param_fdr05.sum())} of {int(R[ok].edges.sum()):,}; all cancers tested edges {int(R.edges.sum()):,}")
