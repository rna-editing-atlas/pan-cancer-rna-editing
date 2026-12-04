# Figure-to-script and table-to-script map

## Figures (`results/figures/`, rendered as PDF, SVG and 600-dpi PNG; panel source data in `results/figures/source_data/`)

| Manuscript figure | Script | Output file stem |
|---|---|---|
| Fig. 1 Study design and data quality | `figures/figure1_design_quality.py` | `Figure1_design_and_quality` |
| Fig. 2 Pan-cancer editing landscape | `figures/figure2_landscape.py` | `Figure2_pan_cancer_landscape` |
| Fig. 3 Site-level differences before/after accounting for global activity | `figures/figure3_global_vs_site_specific.py` | `Figure3_global_vs_site_specific` |
| Fig. 4 Independent replication | `figures/figure4_replication.py` | `Figure4_independent_replication` |
| Fig. 5 Editing–expression coupling | `figures/figure5_cis_coupling.py` | `Figure5_cis_coupling` |
| Fig. 6 Functional annotation and ADAR isoform context | `figures/figure6_function_adar.py` | `Figure6_function_and_adar` |
| Fig. 7 Correlation structure: resolution and replication | `figures/figure7_network_rewiring.py` | `Figure7_network_negative_result` |
| Supplementary figures (all) | `figures/supplementary_figures.py` | `FigureS1`–`FigureS8` (below) |

Supplementary figure files carry the analysis numbering; the manuscript numbers them by order of citation:

| Manuscript | File |
|---|---|
| Fig. S1 | `FigureS1_library_metrics` |
| Fig. S2 | `FigureS2_quantifier_validation` |
| Fig. S3 | `FigureS3_activity_independent_robustness` |
| Fig. S4 | `FigureS7_adjustment_audit` |
| Fig. S5 | `FigureS6_isg_adar_axis` |
| Fig. S6 | `FigureS8_public_data_annotation` |
| Fig. S7 | `FigureS4_hub_audit` |
| Fig. S8 | `FigureS5_power_testability` |

## Result tables

| Directory | Produced by |
|---|---|
| `results/tables/discovery/pancancer_*` | `analysis/site_level/pancancer_meta_analysis.py`, summarised by `analysis/site_level/discovery_report.py` |
| `results/tables/discovery/cis_*` | `analysis/coupling/cis_coupling.py`, `cis_coverage_stratified.py` |
| `results/tables/discovery/hub_*`, `stable_hubs.tsv` | `analysis/networks/hub_audit.py`, `hub_stability.py` |
| `results/tables/discovery/rewiring_*`, `networks_summary.tsv` | `analysis/networks/rewiring.py`, `rewiring_assessment.py`, `discovery_report.py`; `rewiring_variance_diagnostics.tsv` by `rewiring_variance_diagnostics.py` |
| `results/tables/discovery/s_tn_adar_dependence.tsv` | `analysis/site_level/adar_dependence_of_adjusted_sites.py` |
| `results/tables/validation/*` | `analysis/validation/validate.py`, `validation_report.py`; `s_tn_replicated_sites.tsv`, `cis_replicated_sites.tsv` by `replicated_sites.py` |
| `results/tables/signatures/*` | `analysis/signatures/expression_signatures.py` |
| `results/tables/audit/adjustment_sensitivity_*`, `meta_*`, `per_cancer_effects_*`, `collinearity_*`, `null_calibration_*`, `spikein_recovery_*`, `observed_retention_*` | `analysis/audit/estimator_sensitivity.py --set discovery|validation` |
| `results/tables/audit/eclip_*` | `analysis/audit/eclip_overlap.py` |
| `results/tables/audit/adar1ko_*` | `analysis/audit/adar1_knockout_candidates.py` → `adar1_knockout_quantify.sh` → `adar1_knockout_results.py` |
| `results/tables/audit/rewiring_resolution_audit.tsv`, `rewiring_parametric_replication.tsv` | `analysis/audit/rewiring_resolution_audit.py` |
| `results/tables/audit/rewiring_final_*` | `analysis/audit/rewiring_power_and_edge_diagnostics.py` |
| `results/tables/genotype_screen/*` | `analysis/audit/genotype_screen.py`, `estimator_discordance.py` |
| `results/qc/*` | workflow QC (`workflow/bin/qc_report.py`, `gate_verdict.py`, `control_eval.py`, `compare_quant.py`) |
