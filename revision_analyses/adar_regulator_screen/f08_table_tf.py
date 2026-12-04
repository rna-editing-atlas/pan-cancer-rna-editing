#!/usr/bin/env python3
"""D-059 supplementary table: transcriptional-regulator screen (one workbook, README sheet first)."""
import json
import pandas as pd
import flib as f

t0 = f.now()
R = f.OUT
T = pd.read_csv(R / "f05_tf_candidate_table.tsv", sep="\t")
D1 = pd.read_csv(R / "f01_D1_discovery_tcga.tsv.gz", sep="\t")
W = pd.read_csv(R / "f02_validation_bulk.tsv.gz", sep="\t")
V = pd.read_csv(R / "f03_celltype_validation.tsv.gz", sep="\t")
X2 = pd.read_csv(R / "f03_X2_within_type_ADARB1_screen.tsv.gz", sep="\t")
RG = pd.read_csv(R / "f04_regulatory_evidence.tsv.gz", sep="\t")
L = pd.read_csv(R / "f06_regulator_editing.tsv", sep="\t")
L5 = pd.read_csv(R / "f06_L5_maynard_summary.tsv", sep="\t")
log1 = json.load(open(R / "f01_log.json"))
K = pd.DataFrame([{"target": g, **{f"candidates_K{k}": v for k, v in d.items()}} for g, d in log1["X_candidates_by_K"].items()])
keys = set(zip(T.target, T.tf))
readme = pd.DataFrame({"sheet": ["1_candidates", "2_discovery_TCGA", "3_validation_bulk", "4_validation_celltype", "5_X2_exploratory_ADARB1",
                                  "6_regulatory_evidence", "7_regulator_editing", "8_maynard_celltype", "9_hidden_factor_diagnostic"],
                       "content": ["Tiered candidates (Tier 1 supported; Tier 2 reproducible association; Tier 3 exploratory) and the interferon set for ADAR; one row per target-TF pair",
                                   "Discovery: TCGA-LUAD primary tumours (n = 482 complete cases); OLS of target on TF with purity, 11 composition scores, library size, sex, age and K expression PCs (K = 10 primary; K = 0, 5, 20 sensitivity); HC3 SE; BH within target",
                                   "Validation: GSE40419 (57 tumours) and GSE87340 (27 tumours); target ~ TF + 3 composition PCs + K expression PCs (5; 3) + library size; fixed-effect meta; paired-change model",
                                   "Cell-type validation: GSE308103 and GSE131907 per-sample pseudobulk within cell types; partial Spearman given tumour status and library size (prho), sensitivity with 3 expression PCs (prho_ePC3), paired change (rho_paired)",
                                   "Exploratory (amendment C2): within-cell-type screen of all expressed TFs against ADARB1 in GSE308103 fibroblast and endothelial pseudobulk; hits not verifiable in GSE131907",
                                   "R1 CollecTRI/TRRUST edge; R2 ENCODE TF ChIP-seq cluster in a promoter window (-1,000/+500 bp of any protein-coding TSS); R3 JASPAR 2024 motif match P < 1e-4; R4 CollecTRI regulon activity (ULM; ADAR/ADARB1/ADARB2 removed) vs target",
                                   "Phase 3 links: L1 global editing (AEI); L2 increase-site index (1,203 S1 sites); L3 change in index over the 196 replicated decreases; L4 change over GTEx ADARB1-tracking decreases (431 sites). GSE87340 is out-of-sample for L3/L4; GSE40419 is in-sample",
                                   "Maynard Smart-seq2: Spearman rho across cell-type groups between gene expression and decrease-site (dec591), background (B0) or increase-site (inc467) editing index; exploratory, 3 patients",
                                   "Number of discovery candidates by the number of expression PCs (amendment C1 diagnostic, post hoc)"]})
with pd.ExcelWriter(R / "tables/final_tf_screen_tables.xlsx") as xw:
    readme.to_excel(xw, "README", index=False)
    T.to_excel(xw, "1_candidates", index=False)
    D1.to_excel(xw, "2_discovery_TCGA", index=False)
    W[W.disc_candidate.fillna(False) | W.tf.isin(f.IFN_SET)].to_excel(xw, "3_validation_bulk", index=False)
    V.to_excel(xw, "4_validation_celltype", index=False)
    X2.to_excel(xw, "5_X2_exploratory_ADARB1", index=False)
    RG[[k in keys for k in zip(RG.target, RG.tf)]].to_excel(xw, "6_regulatory_evidence", index=False)
    L.to_excel(xw, "7_regulator_editing", index=False)
    L5.to_excel(xw, "8_maynard_celltype", index=False)
    K.to_excel(xw, "9_hidden_factor_diagnostic", index=False)
f.ledger("F08", "TF supplementary table workbook", "f08_table_tf.py", "done", "9 sheets + README", "tables/final_tf_screen_tables.xlsx", started=t0)
print("ok")
