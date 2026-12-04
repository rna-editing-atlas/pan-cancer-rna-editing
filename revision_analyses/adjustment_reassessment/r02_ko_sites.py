#!/usr/bin/env python3
"""Step 2a: candidate site list (C1 ∪ C2 ∪ 39 ∪ 60 ∪ FLNA/AZIN1) and BED for HEK293T ADAR1-KO quantification."""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/adjustment_reassessment"
SCR = Path("scratch/reassessment_2026-11-18/ko"); SCR.mkdir(parents=True, exist_ok=True)
W = pd.read_csv(ROOT / "results/tables/audit/meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
ids = set(pd.read_csv(OUT / "r01_C1_sites.tsv", sep="\t").site_id) | set(pd.read_csv(OUT / "r01_C2_site_cancer.tsv", sep="\t").site_id)
ids |= set(W.index[(W["M1_primary_AEI+ADAR1+depth__fdr_re"] < 0.05) | (W["PD1_dAEI+dADAR1+ddepth__fdr_re"] < 0.05)])
ids |= {"chrX:154351582:-:T>C", "chr8:102829408:-:T>C"}
s = pd.Series(sorted(ids)); p = s.str.split(":", expand=True)
bed = pd.DataFrame({"chrom": p[0], "start": p[1].astype(int) - 1, "pos": p[1].astype(int), "site_id": s}).sort_values(["chrom", "start"])
bed.to_csv(SCR / "sites.bed", sep="\t", index=False, header=False); s.rename("site_id").to_csv(OUT / "r02_all_candidate_sites.tsv", sep="\t", index=False)
print(len(s))
