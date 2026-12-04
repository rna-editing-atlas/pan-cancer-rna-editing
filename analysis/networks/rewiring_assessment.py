#!/usr/bin/env python3
"""SA3 scientific QC — statistical assessment of edge-level rewiring (D-035).
Per cancer and layer, from the sa3_rewiring edge tables (universe edges, 1,000 within-patient permutations):
  1. Resolution: p floor = 1/(n_perm+1); BH needs >= 2 % of tested edges at the floor for FDR < 0.05; observed floor
     fraction; the BH-FDR *at the floor* equals null_expected/observed = 1/enrichment — i.e. the limit is the tail
     enrichment, not the permutation count (more permutations only help if enrichment grows in the deeper tail).
  2. Parametric sensitivity (exploratory, NOT the pre-specified test): Fisher z-test for Δz with
     SE = sqrt(1/(n_T−3) + 1/(n_N−3)); calibration vs the permutation p (fraction of edges with parametric p < 0.001
     among those at the permutation floor / not at the floor); number of edges at parametric BH-FDR < 0.05.
  3. Effect sizes: |Δz| quantiles; sign reversal fraction among floor edges; valid-permutation counts.
  4. Secondary pre-specified test on a reduced, functionally defined universe F (protocol amendment v0.6, defined before
     the restricted p-values were inspected): host-gene cis edges whose site carries independent SA2 functional evidence
     (3'UTR miRNA-seed gain/loss, recoding, splice region <= 8 nt, pre-miRNA/seed). BH within F per cancer; same
     permutation p-values (no new test statistic).
Usage: rewiring_assessment.py --rew DIR --net DIR --annot annot.tsv.gz --out results/tables/discovery
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--rew", required=True); ap.add_argument("--net", required=True); ap.add_argument("--annot", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); out = Path(a.out)
ann = pd.read_csv(a.annot, sep="\t", usecols=["site_id", "gene_id", "gene_name", "region", "splice_region_le8nt", "miRNA_seed_position", "UTR3_seed_sites_gained", "UTR3_seed_sites_lost", "recoding"], low_memory=False)
ann["functional"] = ann.recoding.astype(str).eq("True") | ann.splice_region_le8nt.astype(str).eq("True") | ann.miRNA_seed_position.fillna("").astype(str).ne("") | ann.UTR3_seed_sites_gained.fillna("").astype(str).ne("") | ann.UTR3_seed_sites_lost.fillna("").astype(str).ne("")
ann["func_type"] = np.select([ann.recoding.astype(str).eq("True"), ann.splice_region_le8nt.astype(str).eq("True"), ann.miRNA_seed_position.fillna("").astype(str).ne(""),
                              ann.UTR3_seed_sites_gained.fillna("").astype(str).ne("") | ann.UTR3_seed_sites_lost.fillna("").astype(str).ne("")], ["recoding", "splice_region", "miRNA_seed", "UTR3_seed_target"], "none")
func = ann[ann.functional].set_index("site_id")
host_genes = {s: set(str(g).split(";")) for s, g in zip(ann.site_id, ann.gene_id)}
rows = []; frows = []; fedges = []
for cdir in sorted(Path(a.rew).iterdir()):
    c = cdir.name
    for l in ("L1cis", "L1trans", "L2"):
        f = cdir / f"rewiring_{l}.tsv.gz"
        if not f.exists():
            continue
        e = pd.read_csv(f, sep="\t")
        nperm = int(e.n_perm_valid.max()) if len(e) else 0
        floor = e.p_perm <= 1 / (nperm + 0.5)
        se = np.sqrt(1 / (e.n_T - 3) + 1 / (e.n_N - 3)); pz = 2 * stats.norm.sf(np.abs(e.delta_z / se))
        fdr_par = multipletests(pz, method="fdr_bh")[1]
        rows.append({"cancer": c, "layer": l, "edges": len(e), "n_perm": nperm, "valid_perm_median": float(e.n_perm_valid.median()), "valid_perm_min": int(e.n_perm_valid.min()),
                     "floor_frac": round(float(floor.mean()), 5), "floor_frac_needed_for_fdr05": 0.02, "enrichment_at_floor": round(float(floor.mean() * (nperm + 1)), 2),
                     "bh_fdr_at_floor": round(float(1 / max(floor.mean() * (nperm + 1), 1e-9)), 3),
                     "param_p_lt_1e3_given_floor": round(float((pz[floor] < 1e-3).mean()), 3) if floor.any() else np.nan,
                     "param_p_lt_1e3_given_nonfloor": round(float((pz[~floor] < 1e-3).mean()), 5),
                     "param_fdr05_edges": int((fdr_par < 0.05).sum()), "param_fdr10_edges": int((fdr_par < 0.10).sum()),
                     "abs_dz_q50": round(float(e.delta_z.abs().quantile(0.5)), 3), "abs_dz_q99": round(float(e.delta_z.abs().quantile(0.99)), 3), "abs_dz_max": round(float(e.delta_z.abs().max()), 3),
                     "floor_sign_reversal_frac": round(float((np.sign(e.r_T[floor]) != np.sign(e.r_N[floor])).mean()), 3) if floor.any() else np.nan,
                     "floor_abs_dz_median": round(float(e.delta_z.abs()[floor].median()), 3) if floor.any() else np.nan})
        if l == "L1cis":
            # secondary universe F: host-gene edges of functionally annotated sites
            e["gene_base"] = e.gene_id.str.replace(r"\.\d+$", "", regex=True)
            e["is_host"] = [g.split(".")[0] in {x.split(".")[0] for x in host_genes.get(s, set())} for s, g in zip(e.site_id, e.gene_id)]
            F = e[e.is_host & e.site_id.isin(func.index)].copy()
            if len(F):
                F["fdr_F"] = multipletests(F.p_perm, method="fdr_bh")[1]
                F["func_type"] = F.site_id.map(func.func_type); F["gene_name"] = F.site_id.map(func.gene_name); F["region"] = F.site_id.map(func.region)
                F["cancer"] = c
                frows.append({"cancer": c, "edges_F": len(F), "sites_F": F.site_id.nunique(), "floor_edges_F": int((F.p_perm <= 1 / (nperm + 0.5)).sum()),
                              "null_expected_F": round(len(F) / (nperm + 1), 1), "fdr05_F": int((F.fdr_F < 0.05).sum()), "fdr10_F": int((F.fdr_F < 0.10).sum()), "min_fdr_F": round(float(F.fdr_F.min()), 3),
                              **{f"n_{k}": int(v) for k, v in F.func_type.value_counts().items()}})
                fedges.append(F[["cancer", "site_id", "gene_name", "gene_id", "region", "func_type", "r_T", "r_N", "n_T", "n_N", "delta_z", "p_perm", "fdr_F", "fdr", "fdr_T", "fdr_N", "class"]])
pd.DataFrame(rows).to_csv(out / "rewiring_statistical_assessment.tsv", sep="\t", index=False)
pd.DataFrame(frows).to_csv(out / "rewiring_functional_universe_summary.tsv", sep="\t", index=False)
if fedges:
    FE = pd.concat(fedges).sort_values("p_perm"); FE.to_csv(out / "rewiring_functional_universe_edges.tsv.gz", sep="\t", index=False, compression="gzip")
    FE[FE.fdr_F < 0.10].to_csv(out / "rewiring_functional_universe_fdr10.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(pd.DataFrame(rows)[["cancer", "layer", "edges", "floor_frac", "enrichment_at_floor", "bh_fdr_at_floor", "param_p_lt_1e3_given_floor", "param_p_lt_1e3_given_nonfloor", "param_fdr05_edges", "param_fdr10_edges", "floor_sign_reversal_frac"]].to_string(index=False))
print(pd.DataFrame(frows).to_string(index=False))
