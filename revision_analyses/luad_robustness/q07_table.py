#!/usr/bin/env python3
"""D-057: robustness and alternative-explanation table (new supplementary table) assembled from the q01-q09 outputs, plus the input
manifest with sha256. Writes results/luad_robustness/tables/luad_robustness_tables.xlsx and docs/.../input_manifest.tsv."""
import json
import numpy as np, pandas as pd
import qlib as q
R = q.OUT; TD = R / "tables"; TD.mkdir(exist_ok=True)
readme = pd.DataFrame({"item": [
    "Scope", "Plan", "Evidence labels", "Frozen objects", "Multiplicity", "Corrections", "Interpretation", "Code"], "text": [
    "Robustness checks of the LUAD decrease replication, tests of alternative explanations (global activity, technical factors, tissue composition, ADAR expression) and specificity analyses (D-057).",
    "docs/manuscript/luad_robustness_2026-11-20/analysis/analysis_plan_2026-11-20.md, committed (44f56ac) before any computation; amendments A1-A4 are appended with times and reasons. The plan is not a preregistration: the D-056 results were known.",
    "P, pre-specified primary check; S, pre-specified sensitivity; X, exploratory (or post hoc); D, descriptive.",
    "591 LUAD cancer-level decreases; validation cohort GSE87340 (27 pairs); D-056 primary replication procedure (one-cohort one-sided t-test, BH over all testable LUAD cancer-level candidates); frozen per-model site universes.",
    "BH within each analysis family as defined in the plan; counts under sensitivity specifications use the same family construction as the primary procedure unless the sheet states a restricted family.",
    "A3: the -1 'not covered' sentinel of the editing matrices had been summed into pooled Alu indices (LOCO-chromosome index); fixed here and in a corrected copy of the D-040 adjustment audit (sheet D040_LOCO_correction). A4: composition PC scores in C5 were mean-centred, so the paired-difference intercept did not adjust the mean; corrected (sheet C5_ADARB1_composition).",
    "A change in statistical significance alone is not interpreted as a biological change; adjusted models measure statistical separability from measured proxies, not causation.",
    "revision_analyses/luad_robustness/ (q01-q09); run ledger docs/manuscript/luad_robustness_2026-11-20/run_ledger.tsv."]})
log1 = json.load(open(R / "q01_log.json")); log2 = json.load(open(R / "q02_log.json"))
R2 = pd.DataFrame([{k: (", ".join(f"{x:.3f}" for x in v) if isinstance(v, list) else v) for k, v in log1["R2"].items()}])
G5 = pd.DataFrame([{"analysis": "validation, 1,000 within-patient sign flips", **log2["G5_validation"]}, {"analysis": "discovery, 100 within-patient sign flips (per-cancer LUAD test)", **log2["G5_discovery"]}])
sheets = {
    "README": readme,
    "R2_bootstrap": R2, "R3_subsampling": pd.read_csv(R / "q01_R3_summary.tsv", sep="\t"),
    "R4_testability": pd.read_csv(R / "q01_R4_testability.tsv", sep="\t"), "R4_testable_vs_not": pd.read_csv(R / "q01_R4_testable_vs_untestable.tsv", sep="\t"),
    "R5_breadth_summary": pd.read_csv(R / "q01_R5_breadth_summary.tsv", sep="\t"), "R5_breadth_patients": pd.read_csv(R / "q01_R5_breadth_per_patient.tsv", sep="\t"),
    "R6_technical_pairs": pd.read_csv(R / "q01_R6_technical_pairs.tsv", sep="\t"), "R6_depth_correlation": pd.read_csv(R / "q01_R6_technical_correlations.tsv", sep="\t"),
    "G1_retention": pd.read_csv(R / "q02_G1_retention.tsv", sep="\t"), "G2_activity_covariates": pd.read_csv(R / "q02_G2_covariate_sets.tsv", sep="\t"),
    "G2_diagnostic_A1": pd.read_csv(R / "q02b_G2_diagnostic.tsv", sep="\t"), "G3_technical": pd.read_csv(R / "q02_G3_technical.tsv", sep="\t"),
    "G4_spikein": pd.read_csv(R / "q02_G4_spikein.tsv", sep="\t"), "G5_signflip": G5,
    "C1_associations": pd.read_csv(R / "q03_C1_associations.tsv", sep="\t"), "C2_collinearity": pd.read_csv(R / "q03_C2_collinearity.tsv", sep="\t"),
    "C3_partial": pd.read_csv(R / "q03_C3_partial.tsv", sep="\t"), "C4_cross_sectional": pd.read_csv(R / "q03_C4_cross_sectional.tsv", sep="\t"),
    "C5_ADARB1_composition": pd.read_csv(R / "q03b_C5_corrected.tsv", sep="\t"), "C6_site_level": pd.read_csv(R / "q03_C6_site_level_summary.tsv", sep="\t"),
    "C7_GTEx": pd.read_csv(R / "q04_C7_gtex_summary.tsv", sep="\t"), "C8_Gabay_ADAR_OE": pd.read_csv(R / "q04_C8_gabay_adar_overexpression.tsv", sep="\t"),
    "C9_concentration": pd.read_csv(R / "q03_C9_concentration.tsv", sep="\t"), "S1_power_matched": pd.read_csv(R / "q05_S1_summary.tsv", sep="\t"),
    "D040_LOCO_correction": pd.read_csv(R / "q09b_d040_original_vs_fixed.tsv", sep="\t"),
    "run_ledger": pd.read_csv(q.LEDGER, sep="\t"),
}
out = TD / "luad_robustness_tables.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as w:
    for k, v in sheets.items(): v.to_excel(w, sheet_name=k[:31], index=False)
print("wrote", out, len(sheets), "sheets")
# input manifest
inputs = [q.R49 / "r01_C2_site_cancer.tsv", q.R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", q.R49 / "r01_per_cancer_tests.tsv.gz", q.R49 / "r03_pairs_discovery.tsv", q.R49 / "r03_pairs_validation.tsv",
          q.A / "per_cancer_effects_discovery.tsv.gz", q.A / "per_cancer_effects_validation.tsv.gz", q.R50 / "v03_mapping_ambiguity.tsv",
          q.D / "processed/reassessment_2026-11-18/gate3_level.parquet", q.D / "processed/reassessment_2026-11-18/gate3_cov.parquet",
          q.D / "processed/reassessment_2026-11-18/gate3b_level.parquet", q.D / "processed/reassessment_2026-11-18/gate3b_cov.parquet",
          q.D / "processed/discovery/expression/covariates.tsv", q.D / "processed/validation/expression/covariates.tsv",
          q.D / "processed/discovery/expression/log2cpm.parquet", q.D / "processed/validation/expression/log2cpm.parquet",
          q.D / "processed/annotation/discovery_sites.annot.tsv.gz"] + \
         [q.MAT[s] / f for s in ("discovery", "validation") for f in ("level_wide.parquet", "er_wide.parquet", "edited_wide.parquet", "sites.tsv", "matrix_summary.tsv")] + \
         [q.ROOT / "data/processed/tier1/gtex_tan2017_tissue_levels.tsv.gz", q.ROOT / "data/processed/tier1/gtex_tan2017_sample_overall.tsv",
          q.ROOT / "data/external/tier1_published/gabay2022/suppdata.xlsx"]
man = pd.DataFrame([{"path": str(p), "bytes": p.stat().st_size, "sha256": q.sha(p)} for p in inputs])
man.to_csv(q.DOC / "input_manifest.tsv", sep="\t", index=False); print("manifest", len(man))
