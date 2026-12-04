#!/usr/bin/env python3
"""D-058 S01: background site set B0 (plan + amendment B1): 2,000 discovery high-confidence Alu A-to-I sites, region-stratified to the
591 decreases, excluding the 1,058 candidates. Seed 20261120. Also writes the BED of all sites used to slice single-cell BAMs."""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
fz = pd.read_csv(OUT / "s00_frozen_sites.tsv", sep="\t")
u = pd.read_csv("data/processed/annotation/discovery_sites.annot.tsv.gz", sep="\t",
                usecols=["chrom", "pos", "site_id", "strand", "region", "gene_name", "repeat_class"])
u = u[(u.repeat_class == "Alu") & ~u.site_id.isin(fz.site_id) & u.chrom.str.match(r"^chr([0-9]+|X|Y)$")]
dec = fz[fz.set == "decrease"]; share = dec.region.value_counts(normalize=True)
rng = np.random.default_rng(20261120); parts = []
alloc = (share * 2000).round().astype(int); alloc.iloc[0] += 2000 - alloc.sum()
for reg, n in alloc.items():
    pool = u[u.region == reg]; parts.append(pool.iloc[np.sort(rng.choice(len(pool), size=n, replace=False))])
b0 = pd.concat(parts).sort_values(["chrom", "pos"])
b0 = pd.DataFrame({"site_id": b0.site_id, "chrom": b0.chrom, "pos_1based": b0.pos, "strand": b0.strand, "set": "B0",
                   "gene_name": b0.gene_name, "region": b0.region, "repeat_class": "Alu"})
b0.to_csv(OUT / "s01_background_B0.tsv", sep="\t", index=False)
allsites = pd.concat([fz[["site_id", "chrom", "pos_1based", "strand", "set"]], b0[["site_id", "chrom", "pos_1based", "strand", "set"]]])
allsites.to_csv(OUT / "s01_all_sites.tsv", sep="\t", index=False)
bed = allsites.assign(s=lambda d: d.pos_1based - 1, e=lambda d: d.pos_1based)[["chrom", "s", "e", "site_id"]].sort_values(["chrom", "s"])
bed.to_csv(OUT / "s01_all_sites.bed", sep="\t", index=False, header=False)
print(len(b0), b0.region.value_counts().to_dict(), "pool sizes", u.region.value_counts().to_dict(), "all", len(allsites))
