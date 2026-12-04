#!/usr/bin/env python3
"""D-061 supplementary table (Excel): GSE140343 second validation and GSE60217 endothelial ADAR2 knockdown.
Writes results/second_cohort_validation/tables/v2_gse140343_tables.xlsx from committed result files only."""
import json
import pandas as pd
import vlib as v

T = v.OUT / "tables"; T.mkdir(exist_ok=True); X = v.OUT / "GSE140343"; L = json.load(open(v.OUT / "v01_GSE140343_log.json"))
X52 = v.ROOT / "results/adar2_perturbation_binding"
readme = pd.DataFrame({"item": [
    "Analysis", "Plan", "Plan status", "Amendments", "Cohort", "Pairing", "Technical confound", "Treatment status", "Pipeline", "Primary test",
    "Pre-stated reading", "Observed reading", "Endothelial knockdown", "Code", "Run ledger"], "description": [
    "Second independent validation of the frozen 591-site LUAD decrease set (D-061)",
    "docs/plans/second_cohort_validation_plan.md",
    "Committed before any GSE140343 data were downloaded; written with knowledge of all earlier results; not a preregistration",
    "A0 gate tolerance; A1 pairing markers; A2 endothelial ADAR2 knockdown; A3 uncentred composition PCs; A4 empty-contrast guard in x04_sets.py (execution fix; each recorded before the affected outputs were examined)",
    f"GSE140343 / PRJNA589320 (Xu et al., Cell 2020): {L['cohort']['tumours']} tumour and {L['cohort']['normals']} normal libraries after QC; {L['cohort']['pairs']} pairs; excluded: {', '.join(L['cohort']['excluded']) or 'none'}",
    "Sample number in the archive titles; age identical in all 49 archive pairs; genotype-informative check in sheet checks (T5)",
    "All tumour libraries were deposited (Nov 2019, SRR104…) before all normal libraries (Mar 2020, SRR113…): tissue and submission batch are confounded",
    "Not stated in the archive records; the full text could not be read from the analysis host",
    "SA1 pipeline unchanged (workflow/), one-pass STAR, mpileup quantification at the discovery union only",
    "Procedure P (fu_lib.replication_table): one-sided t-test of within-patient Δlogit, >=10 pairs with >=20 reads, BH over the 1,058 LUAD candidates",
    ">=50% of testable decreases replicated with bootstrap 95% interval excluding 25%: supports generalisation; <25%: cohort dependence; otherwise partial",
    L["READING"], "GSE60217 HUVEC siADAR2 (2) / siADAR1 (2) / scrambled (4); D-052 pipeline and test; sheet huvec",
    "revision_analyses/second_cohort_validation/ (vlib, v00-v04); revision_analyses/adar2_perturbation_binding/ (x01-x08, cohort huvec)",
    "provenance/run_ledger.tsv"]})
samp = pd.read_csv(v.DOC / "gse140343_sample_verification.tsv", sep="\t")
qc = v.ROOT / "results/qc/gse140343"
cov = pd.read_csv(v.COHORTS["GSE140343"][1] / "covariates.tsv", sep="\t")
samp = samp.merge(cov[["sample", "usable_read_pairs", "dup_fraction", "AEI_pct", "AEI_SNR", "ADAR_log2cpm", "ADARB1_log2cpm", "qc_excluded"]], left_on="sample_id", right_on="sample", how="left").drop(columns="sample")
sites = pd.read_csv(X / "V1_site_results.tsv.gz", sep="\t", index_col=0)
for m in ("PD1", "M1"):
    s = pd.read_csv(X / f"V5_{m}_site_results.tsv.gz", sep="\t", index_col=0)
    sites[f"{m}_effect"] = s.val_LUAD_effect; sites[f"{m}_p1"] = s.val_LUAD_p1; sites[f"{m}_fdr"] = s.val_pooled_fdr1; sites[f"{m}_replicated"] = s.replicated
two = pd.read_csv(X / "V7_two_cohort_site_results.tsv.gz", sep="\t", index_col=0)
summ = pd.DataFrame([{"analysis": k, "result": json.dumps(L[k], ensure_ascii=False, default=str)} for k in ("cohort", "V1", "V2", "READING", "V3", "V4", "V5", "V6", "V7", "T1", "T2", "T3_min_reads_30", "T4", "T5", "C1") if k in L])
sheets = {"README": readme, "samples": samp, "summary": summ, "site_results": sites.reset_index(), "two_cohort_pooled": two.reset_index(),
          "lopo": pd.read_csv(X / "V3_lopo.tsv", sep="\t"), "per_patient": pd.read_csv(X / "V4_per_patient.tsv", sep="\t"),
          "technical": pd.read_csv(X / "T2_technical.tsv", sep="\t"), "pairing": pd.read_csv(X / "T5_pairing.tsv", sep="\t"),
          "expression_per_patient": pd.read_csv(X / "C1_per_patient.tsv", sep="\t"), "expression_models": pd.read_csv(X / "C1_adjusted_models.tsv", sep="\t")}
if (v.OUT / "v03_targeted_panel.tsv").exists():
    sheets["panel_design"] = pd.read_csv(v.OUT / "v03_targeted_panel.tsv", sep="\t"); sheets["panel_controls"] = pd.read_csv(v.OUT / "v03_panel_controls.tsv", sep="\t")
if (X52 / "x03_huvec_primary_summary.json").exists():
    sheets["huvec_libraries"] = pd.read_csv(X52 / "x01_huvec_library_qc.tsv", sep="\t")
    sheets["huvec_measurability"] = pd.DataFrame([{"item": k, "value": json.dumps(val)} for k, val in json.load(open(X52 / "x03_huvec_primary_summary.json")).items()])
    sheets["huvec_positive_control"] = pd.read_csv(X52 / "x08_huvec_positive_control.tsv", sep="\t")
    sheets["huvec_set_level"] = pd.read_csv(X52 / "x04_huvec_set_level.tsv", sep="\t")
with pd.ExcelWriter(T / "v2_gse140343_tables.xlsx", engine="openpyxl") as w:
    for k, d in sheets.items(): d.to_excel(w, sheet_name=k[:31], index=False)
v.ledger("V9 table", "D", "v04_tables.py", "done", f"{len(sheets)} sheets", "tables/v2_gse140343_tables.xlsx")
print("sheets:", list(sheets))
