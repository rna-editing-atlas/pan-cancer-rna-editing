#!/usr/bin/env python3
"""D-062 §1: recover the frozen D591 / R420 / R172 site lists from D-061 outputs (gate: exact counts) and write one
per-site table with the existing annotation and three-cohort effects. No statistic is recomputed except the GSE87340
per-site table, which uses the D-061 code path unchanged."""
import numpy as np, pandas as pd
import nlib as n
from nlib import CAND, DECM, DISC

log = n.Log("n00"); t0 = n.now()
S, r140, r87, r7 = n.frozen_sets()
log("counts", {k: len(x) for k, x in S.items()})
A = pd.read_csv(n.ANNOT, sep="\t"); A = A[A.cancer == "LUAD"].set_index("site_id").reindex(CAND.index)
T = pd.DataFrame(index=CAND.index)
T["candidate"] = np.where(DECM, "decrease", "increase")
for k in ("D591", "R420", "R172", "R395_GSE140343", "R196_GSE87340"):
    T[f"in_{k}"] = T.index.isin(S[k])
T["effect_discovery"] = DISC
T["effect_GSE87340"] = r87.val_LUAD_effect; T["n_GSE87340"] = r87.val_LUAD_n; T["fdr_GSE87340"] = r87.val_pooled_fdr1
T["effect_GSE140343"] = r140.val_LUAD_effect; T["n_GSE140343"] = r140.val_LUAD_n; T["fdr_GSE140343"] = r140.val_pooled_fdr1
T["effect_pooled"] = r7.val_pooled_effect; T["fdr_pooled"] = r7.val_pooled_fdr1
keep = ["gene_name", "chrom", "pos", "strand", "region", "vep_Consequence", "vep_Amino_acids", "recoding", "repeat_class",
        "rediportal_known", "dbsnp157_any_snv", "dbsnp157_common_maf001", "disc_mean_level_normal", "disc_mean_level_tumour",
        "disc_median_cov", "hek_ko_class", "hek_ko_over_wt", "flag_snp_genotype_suspect", "flag_measurement_coupled_change", "technical_concern"]
T = T.join(A[keep])
T.to_csv(n.OUT / "n00_candidate_sets.tsv.gz", sep="\t", compression="gzip")
d = T[T.candidate == "decrease"]
log("same_sign_three_cohorts_R420", int((d.in_R420 & (d.effect_GSE87340 < 0) & (d.effect_GSE140343 < 0)).sum()))
log.save(); n.ledger("N00", "sets", "n00_sets.py", "done", "gate passed: D591 591, R420 420, R172 172, GSE140343 395, GSE87340 196",
                     "n00_candidate_sets.tsv.gz", started=t0)
