#!/usr/bin/env python3
"""D-058: Table S (single-cell analyses) workbook; every sheet is a copy of a result table (no recomputation)."""
from pathlib import Path
import json, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "results/luad_single_cell"; DOC = ROOT / "docs/manuscript/luad_singlecell_2026-11-20"
TAG = "tier1"
S = [("README", None), ("1_datasets", DOC / "editorial/dataset_table.tsv"), ("2_frozen_sites", R / "s00_frozen_sites.tsv"), ("3_background_B0", R / "s01_background_B0.tsv"),
     ("4_maynard_cells", R / f"s06_cells_{TAG}.tsv"), ("5_celltype_vs_TableS1", R / f"s06_crosscheck_vs_TableS1_{TAG}.tsv"),
     ("6_E1_coverage", R / f"e1_coverage_by_group_{TAG}.tsv"), ("7_E1_contrast_sites", R / f"e1_contrast_shared_sites_{TAG}.tsv"),
     ("8_E2_contrasts_dedup", R / f"e2_contrasts_{TAG}_dd.tsv"), ("9_E2_did_dedup", R / f"e2_did_{TAG}_dd.tsv"), ("10_E2_contrasts_raw", R / f"e2_contrasts_{TAG}_raw.tsv"),
     ("11_E2_site_exclusions", R / f"e2_site_exclusions_{TAG}_dd.tsv"), ("12_E2e_decomposition", R / f"e2e_decomposition_{TAG}_dd.tsv"),
     ("13_E3_adar_expression", R / f"e3_adar_expression_{TAG}.tsv"), ("14_E4_celltype_adar", R / "e4_celltype_adar_association.tsv"), ("15_E4_summary", R / "e4_celltype_adar_association_summary.tsv"),
     ("16_X1_expression_paired", R / "x01_expression_paired.tsv"), ("17_X1_composition", R / "x01_composition_paired.tsv"), ("18_X1_baseline", R / "x01_normal_baseline_ADARB1_ranking.tsv"),
     ("19_X1_decomposition", R / "x01_decomposition_pooled.tsv"), ("20_X2_expression_paired", R / "x02_expression_paired.tsv"), ("21_X2_composition", R / "x02_composition_paired.tsv"),
     ("22_X2_baseline", R / "x02_normal_baseline_ADARB1_ranking.tsv"), ("23_X2_decomposition", R / "x02_decomposition_pooled.tsv"), ("24_X2d_specificity", R / "x02d_adarb1_specificity.tsv"),
     ("25_X3_models_131907", R / "x03_gse131907_C5_models.tsv"), ("26_X3_partial_131907", R / "x03_gse131907_C3_partial.tsv"), ("27_X3_models_308103", R / "x03_gse308103_C5_models.tsv"),
     ("28_X3_partial_308103", R / "x03_gse308103_C3_partial.tsv"), ("29_X4_rna_atlas", R / "x04_rna_atlas_pulmonary_adar_tpm.tsv"), ("30_run_ledger", DOC / "run_ledger.tsv")]
desc = {"README": "D-058 single-cell analyses (plan docs/manuscript/luad_singlecell_2026-11-20/analysis/analysis_plan_2026-11-20.md). Evidence types: ED direct editing (Maynard Smart-seq2, sheets 6-15), EX expression, CP composition, DC deconvolution (sheets 16-29). Maynard sheets are Tier 1 (3 patients with tumour-adjacent tissue). X3 failed its pre-specified compatibility checks and is not interpretable. E4 and X2d are post hoc exploratory."}
with pd.ExcelWriter(R / "tables/luad_singlecell_tables.xlsx") as w:
    pd.DataFrame({"sheet": [s for s, _ in S], "source": [str(p.relative_to(ROOT)) if p else "" for _, p in S]}).assign(note=desc["README"]).to_excel(w, "README", index=False)
    for s, p in S[1:]:
        d = pd.read_csv(p, sep="\t", low_memory=False); d.to_excel(w, s[:31], index=False)
    for nm in ("x03_gse131907_checks.json", "x03_gse308103_checks.json", "x03_reference_stability.json", f"e2_verdicts_{TAG}_dd.json", f"e1_summary_{TAG}.json", "x02_summary.json"):
        pd.DataFrame([{"key": k, "value": json.dumps(v)} for k, v in json.load(open(R / nm)).items()]).to_excel(w, nm.replace(".json", "")[:31], index=False)
print("ok", len(S))
