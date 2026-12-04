#!/usr/bin/env python3
"""x00: site universe U (LUAD discovery-tested sites), candidate sets, background labels and annotation.
Spec: docs/adar2_external_2026-11-19/analysis_specification_2026-11-19.md §4. Writes BED (0-based start) per strand
and a site annotation table to the results directory. No external-data values are read here."""
import numpy as np, pandas as pd
from xlib import ROOT, OUT, D, R49, FU

OUT.mkdir(parents=True, exist_ok=True)
t = pd.read_csv(R49 / "r01_per_cancer_tests.tsv.gz", sep="\t")
U = t[t.cancer == "LUAD"].copy().rename(columns={"effect": "disc_effect", "se": "disc_se", "n": "disc_pairs", "p": "disc_p", "fdr_within_cancer": "disc_fdr"})
U = U.drop(columns="cancer").set_index("site_id")
c2 = pd.read_csv(R49 / "r01_C2_site_cancer.tsv", sep="\t"); c2 = c2[c2.cancer == "LUAD"]
c1 = set(pd.read_csv(R49 / "r01_C1_sites.tsv", sep="\t").site_id)
dec = set(c2.site_id[c2.effect < 0]); inc = set(c2.site_id[c2.effect > 0])
assert len(dec) == 591 and len(inc) == 467 and dec <= set(U.index)
v = pd.read_csv(FU / "a01_validation_C2_primary.tsv.gz", sep="\t")
v = v[(v.cancer == "LUAD") & (v.model == "M0")].set_index("site_id")
rep = set(v.index[(v.direction < 0) & v.replicated]); assert len(rep) == 196
U["S_dec"] = U.index.isin(dec); U["S_rep"] = U.index.isin(rep); U["C2_LUAD_increase"] = U.index.isin(inc)
U["in_C1"] = U.index.isin(c1)
U["B1"] = (U.disc_fdr >= 0.05) & ~U.in_C1
U["B2"] = ~U.S_dec
vv = v.reindex(U.index)
U["val_effect"] = vv.val_LUAD_effect; U["val_se"] = vv.val_LUAD_se; U["val_n"] = vv.val_LUAD_n; U["val_p1"] = vv.val_pooled_p1
U["val_fdr1"] = vv.val_pooled_fdr1; U["val_class"] = vv.val_class
U["val_status"] = np.where(~U.S_dec, "", np.where(U.S_rep, "replicated", np.where(vv.val_cohorts_testable > 0, "testable_not_replicated", "not_validation_testable")))
# annotation: C2 assessment table carries gene/region/repeat/flags for candidates; for all U use the frozen site table
ann = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "region", "gene_id", "gene_name", "gene_type",
      "vep_Consequence", "vep_Amino_acids", "recoding", "repeat_class", "rediportal_known"]).drop_duplicates("site_id").set_index("site_id")
assert U.index.isin(ann.index).all()
for k in ann.columns:
    U[k] = ann[k].reindex(U.index)
a2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t"); a2 = a2[a2.cancer == "LUAD"].set_index("site_id")
for k in ["dbsnp157_any_snv", "dbsnp157_common_maf001", "hek_ko_class", "hek_ko_over_wt", "flag_snp_genotype_suspect", "technical_concern",
          "disc_mean_level_tumour", "disc_mean_level_normal"]:
    U[k] = a2[k].reindex(U.index)          # available for C2 LUAD rows (candidates) only
p = U.index.str.split(":", expand=True)
U["chrom"] = [a[0] for a in p]; U["pos"] = [int(a[1]) for a in p]; U["strand"] = [a[2] for a in p]
U.to_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t")
# interpretation checks
extra = pd.DataFrame({"site_id": ["chrX:154351582:-:T>C", "chr8:102829408:-:T>C"], "label": ["FLNA_Q2341R", "AZIN1_S367G"]})
allids = list(U.index) + [s for s in extra.site_id if s not in U.index]
bed = pd.DataFrame({"site_id": allids}); q = bed.site_id.str.split(":", expand=True)
bed["chrom"] = q[0]; bed["pos"] = q[1].astype(int); bed["strand"] = q[2]; bed["start"] = bed.pos - 1; bed["score"] = 0
for s, name in (("+", "plus"), ("-", "minus")):
    b = bed[bed.strand == s].sort_values(["chrom", "pos"])
    b[["chrom", "start", "pos", "site_id", "score", "strand"]].to_csv(OUT / f"x00_sites_{name}.bed", sep="\t", header=False, index=False)
bed.sort_values(["chrom", "pos"])[["chrom", "start", "pos", "site_id", "score", "strand"]].to_csv(OUT / "x00_sites_all.bed", sep="\t", header=False, index=False)
extra.to_csv(OUT / "x00_interpretation_sites.tsv", sep="\t", index=False)
print("U", len(U), "S_dec", U.S_dec.sum(), "S_rep", U.S_rep.sum(), "B1", U.B1.sum(), "B2", U.B2.sum(), "inc", U.C2_LUAD_increase.sum(),
      "gene annotated in U", U.gene_name.notna().sum(), "bed", len(bed))
