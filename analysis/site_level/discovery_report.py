#!/usr/bin/env python3
"""SA3 result tables promoted into the repository (results/tables/discovery/), built from the node-local SA3 outputs.
Tables: networks_summary.tsv · rewiring_summary.tsv · rewiring_floor_enrichment.tsv (edges at the permutation floor
p = 1/(n_perm+1) vs null expectation — the edge-level test resolution) · hub_dimensions_all.tsv.gz · stable_hubs.tsv
(hub_final with SA2 annotation) · pancancer_summary.tsv · pancancer_<effect>_shared.tsv (shared/partially_shared/
cancer_* sites with annotation).
Usage: sa3_report.py --sa3 processed --prefix discovery --annot annot.tsv.gz --out results/tables/discovery
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sa3", required=True); ap.add_argument("--prefix", default="discovery"); ap.add_argument("--annot", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); S = Path(a.sa3); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); px = a.prefix
ann = pd.read_csv(a.annot, sep="\t", usecols=["site_id", "gene_name", "region", "repeat_class", "rediportal_known", "recoding", "vep_Amino_acids", "vep_Protein_position"]).set_index("site_id")
net = pd.read_csv(S / f"{px}/networks/summary.tsv", sep="\t"); net.to_csv(out / "networks_summary.tsv", sep="\t", index=False)
rows = []; floor = []; hubs = []
for d in sorted((S / f"{px}/rewiring").iterdir()):
    sj = d / "summary.json"
    if not sj.exists():
        continue
    s = json.load(open(sj)); c = s["cancer"]
    if "skipped" in s:
        rows.append({"cancer": c, "skipped": s["skipped"]}); continue
    st = json.load(open(S / f"{px}/hub_stability" / c / "summary.json"))
    r = {"cancer": c, "n_pairs": s["n_pairs"], "common_sites": s["common_sites"], "n_perm": s["n_perm"], "rewiring_z_median": round(s["rewiring_z_median"], 3),
         "sites_z_ge3": s["sites_rewiring_z_ge3"], "hubs_primary": s["hubs_primary"], "hubs_final_stable": st.get("hubs_final_stable"),
         "stable_top5": st.get("stable_top5"), "stable_top20": st.get("stable_top20")}
    for l in ("L1cis", "L1trans", "L2"):
        if l in s:
            r[f"{l}_edges_tested"] = s[l]["edges_tested"]; r[f"{l}_rewired_fdr05"] = s[l]["rewired_fdr05"]
            e = pd.read_csv(d / f"rewiring_{l}.tsv.gz", sep="\t", usecols=["p_perm", "n_perm_valid", "fdr", "delta_z"])
            nf = int((e.p_perm <= 1 / (s["n_perm"] + 0.5)).sum()); exp = len(e) / (s["n_perm"] + 1)
            floor.append({"cancer": c, "layer": l, "edges_tested": len(e), "edges_at_floor": nf, "null_expected": round(exp, 1),
                          "enrichment": round(nf / exp, 2) if exp else np.nan, "min_fdr": round(float(e.fdr.min()), 3) if len(e) else np.nan, "median_abs_delta_z": round(float(e.delta_z.abs().median()), 3)})
    rows.append(r)
    h = pd.read_csv(d / "hub_dimensions.tsv", sep="\t").set_index("site_id")
    sb = pd.read_csv(S / f"{px}/hub_stability" / c / "hub_stability.tsv", sep="\t").set_index("site_id")
    h = h.join(sb[["boot_freq_hub_top10", "boot_freq_hub_top5", "boot_freq_hub_top20", "boot_freq_top10_degree", "boot_freq_rewiring_z_ge3", "hub_final"]])
    h.insert(0, "cancer", c); hubs.append(h)
pd.DataFrame(rows).to_csv(out / "rewiring_summary.tsv", sep="\t", index=False)
pd.DataFrame(floor).to_csv(out / "rewiring_floor_enrichment.tsv", sep="\t", index=False)
H = pd.concat(hubs); H.reset_index().to_csv(out / "hub_dimensions_all.tsv.gz", sep="\t", index=False, compression="gzip")
cols = ["cancer", "gene_name", "region", "repeat_class", "recoding", "vep_Amino_acids", "vep_Protein_position", "rediportal_known", "deg_L1", "deg_L2", "D_s", "rewiring_z", "rewiring_z_centered",
        "rewiring_p_perm", "prevalence_T", "mean_level_T", "variability_T", "boot_freq_hub_top10", "boot_freq_hub_top5", "boot_freq_hub_top20"]
SH = H[H.hub_final.fillna(False).astype(bool)].join(ann)[cols].sort_values(["cancer", "rewiring_z"], ascending=[True, False])
SH.reset_index().to_csv(out / "stable_hubs.tsv", sep="\t", index=False)
pc = S / f"{px}/pancancer"
if (pc / "summary.json").exists():
    ps = json.load(open(pc / "summary.json")); prow = []
    for name, v in ps.items():
        prow.append({"effect": name, "cancers": ",".join(v["cancers"]), "sites_k_ge2": v["sites_k_ge2"], "meta_fdr05": v["meta_fdr05"], **{f"class_{k}": n for k, n in v["classes"].items()}, "shared_positive": v["shared_same_sign_pos"]})
        r = pd.read_csv(pc / f"pancancer_{name}.tsv.gz", sep="\t").set_index("site_id")
        sel = r[r["class"] != "none"].join(ann).sort_values(["class", "fdr_re"])
        sel.reset_index().to_csv(out / f"pancancer_{name}_nonnull.tsv.gz", sep="\t", index=False, compression="gzip")
        shared = sel[sel["class"] == "shared"]
        shared.reset_index()[["site_id", "gene_name", "region", "repeat_class", "recoding", "effect_re", "se_re", "fdr_re", "I2", "k_cancers", "same_sign_frac", "loco_max_p"]].to_csv(out / f"pancancer_{name}_shared.tsv", sep="\t", index=False)
    pd.DataFrame(prow).to_csv(out / "pancancer_summary.tsv", sep="\t", index=False)
print("stable hubs", len(SH), SH.cancer.value_counts().to_dict())
