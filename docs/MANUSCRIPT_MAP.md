# Manuscript map (D-069 Communications Biology candidate)

Numbering follows the D-069 manuscript (2026-12-04): main Figs 1–7, Supplementary Figs 1–13, Supplementary Tables S1–S28
(Supplementary Data 1–28 in the journal package) and Data files S1–S2. All active figures are in `results/figures_d069/`
(PDF/PNG/SVG, per-panel source tables, `FIGURE_MANIFEST.tsv` with checksums, `Source_Data_D069.xlsx`) and are re-rendered
byte-identically by `figures_d069/render_d069.py` (see docs/REPRODUCE.md). Earlier numberings are kept below for provenance.
Figures removed in D-069 (representative increases, transcription-factor screen, network rewiring, single-cell data panels)
are **not** part of the D-069 manuscript; their files remain in `results/` only as analysis records.

## Figures

| D-069 item | File stem (`results/figures_d069/`) | Analysis script(s) |
|---|---|---|
| Fig. 1 | `D063Fig1_design_and_quality` | revision_analyses/manuscript_assets/fig1_design_d063.py |
| Fig. 2 | `RevFig2_global_and_cancer_level` | revision_analyses/reproducible_editing_revision/ |
| Fig. 3 | `FuFig5_luad_decreases` | revision_analyses/replication_audit/ |
| Fig. 4 | `V2Fig4_second_cohort` | revision_analyses/second_cohort_validation/v02_figure.py |
| Fig. 5 | `ReFig4_activity_linked_increases` | revision_analyses/figure_restructuring/ |
| Fig. 6 | `D069Fig6_robustness` | revision_analyses/luad_robustness/q06_figures.py (panels A–C; former G as D) |
| Fig. 7 | `D069Fig7_schematic` | figures_d069/src/revision_d069_2026-12-04/r02_fig7_schematic.py (conceptual schematic) |
| Supplementary Fig. 1 | `FigureS1_library_metrics` | figures/supplementary_figures.py |
| Supplementary Fig. 2 | `RevFigS_catalogue` | revision_analyses/reproducible_editing_revision/ |
| Supplementary Fig. 3 | `FuFigS_luad_checks` | revision_analyses/replication_audit/ |
| Supplementary Fig. 4 | `D062_FigS_technical_robustness` | revision_analyses/robustness_characterisation/n07_figure_robustness.py |
| Supplementary Fig. 5 | `RevFigS_adjustment` | revision_analyses/reproducible_editing_revision/ |
| Supplementary Fig. 6 | `RbFigS_adjustment_audit_corrected` | revision_analyses/luad_robustness/ (q06, q09) |
| Supplementary Fig. 7 | `D069FigS_adar_perturbation_qc` | revision_analyses/figure_restructuring/, revision_analyses/adar1_perturbation_binding/ (panels A, D of the earlier figure) |
| Supplementary Fig. 8 | `FuFig3_reproducible_changes` | revision_analyses/replication_audit/ |
| Supplementary Fig. 9 | `FuFigS_cohort_dependence` | revision_analyses/replication_audit/ |
| Supplementary Fig. 10 | `D069FigS_power_testability` | figures/supplementary_figures.py (A); B from the validation tables (r01_render.py) |
| Supplementary Fig. 11 | `Figure4_independent_replication` | figures/figure4_replication.py |
| Supplementary Fig. 12 | `D069FigS_adarb1_composition` | revision_analyses/luad_robustness/q06_figures.py (former Fig. 6D–F) |
| Supplementary Fig. 13 | `D069FigS_rna_context_rbp` | revision_analyses/functional_characterisation/f03_figure.py (former panels C–E) |

Rendering for all items: `figures_d069/src/` (renderer chain r01_render.py → g01 → i03 → fx01, which executes the analysis
figure scripts with asserted presentation substitutions; no statistic is recomputed).

## Supplementary tables

| D-069 item | Key | Script(s) | Result tables | Public-copy note |
|---|---|---|---|---|
| Table S1 | cohorts | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S2 | qc | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S3 | cancerlevel | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |  |
| Table S4 | luad | revision_analyses/replication_audit/ | results/replication_audit/ |  |
| Table S5 | technical | revision_analyses/replication_audit/ | results/replication_audit/ |  |
| Table S6 | gse140343 | revision_analyses/second_cohort_validation/ (v01–v04) | results/second_cohort_validation/ |  |
| Table S7 | characterisation | revision_analyses/robustness_characterisation/ (n00–n06); revision_analyses/manuscript_assets/m01_tables.py | results/robustness_characterisation/; results/manuscript_assets/tables/d062_characterisation_tables.xlsx | public copy without the Sharpnack 2018 and CAeditome value columns (prior_overlap_per_site) |
| Table S8 | prior | revision_analyses/luad_prior_site_comparison/ | results/luad_prior_site_comparison/ | public copy without the Sharpnack 2018 per-site values (flags kept) |
| Table S9 | candidates | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |  |
| Table S10 | models | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S11 | audit | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S12 | robust | revision_analyses/luad_robustness/ | results/luad_robustness/ |  |
| Table S13 | adar1 | revision_analyses/figure_restructuring/ | results/figure_restructuring/ |  |
| Table S14 | corrected | revision_analyses/replication_audit/ | results/replication_audit/ |  |
| Table S15 | cohortdep | revision_analyses/replication_audit/ | results/replication_audit/ |  |
| Table S16 | replication | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S17 | functional | revision_analyses/functional_characterisation/ (a00–f02); revision_analyses/manuscript_assets/m01_tables.py | results/functional_characterisation/; results/manuscript_assets/tables/d063_functional_tables.xlsx | public copy without the Xu 2020 per-patient clinical variables (F_scores_GSE140343) and the TargetScan class |
| Table S18 | adar2 | revision_analyses/adar2_perturbation_binding/ | results/adar2_perturbation_binding/ |  |
| Table S19 | singlecell | revision_analyses/luad_single_cell/ | results/luad_single_cell/ |  |
| Table S20 | tfscreen | revision_analyses/adar_regulator_screen/ | results/adar_regulator_screen/ | public copy without the source-specific TRRUST/CollecTRI edge columns |
| Table S21 | network | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S22 | protocol | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S23 | software | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S24 | controls | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S25 | quant | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S26 | sites | base repository (`analysis/`, frozen tables) | results/tables/ |  |
| Table S27 | shortlists | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |  |
| Table S28 | signatures | base repository (`analysis/`, frozen tables) | results/tables/ |  |

Data files S1 (discovery) and S2 (validation): base repository sample sheets and site tables (`metadata/`, `results/tables/`).
Data file S3 of the manuscript (AI-use record) is a manuscript document and is not part of this repository.

## Earlier numbering (historical: RNA Biology submission copy, and Communications Biology candidate before D-069)


Numbering follows the RNA Biology submission copy (supplementary items numbered by first citation in the journal order).
The base repository (workflow, discovery and validation analyses, estimator audit, original figures) is unchanged.

| Manuscript item | Source figure / table key | Script(s) | Result tables |
|---|---|---|---|
| Fig. 1 | `Figure1_design_and_quality` | figures/figure1_design_quality.py | results/qc/ |
| Fig. 2 | `RevFig2_global_and_cancer_level` | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Fig. 3 | `FuFig5_luad_decreases` | revision_analyses/replication_audit/ | results/replication_audit/ |
| Fig. 4 | `FuFig3_reproducible_changes` | revision_analyses/replication_audit/ | results/replication_audit/ |
| Fig. 5 | `ReFig4_activity_linked_increases` | revision_analyses/figure_restructuring/, revision_analyses/adar1_perturbation_binding/ | results/figure_restructuring/, results/adar1_perturbation_binding/ |
| Fig. 6 | `RbFig6_robustness` | revision_analyses/luad_robustness/q06_figures.py; presentation corrections revision_analyses/submission_checks/s03_figures.py | results/luad_robustness/, results/submission_checks/figures/ |
| Fig. 7 | `SCFig_singlecell_evidence` | revision_analyses/luad_single_cell/s09_figures.py; presentation corrections revision_analyses/submission_checks/s03_figures.py | results/luad_single_cell/, results/submission_checks/figures/ |
| Fig. S1 | `RevFigS_adjustment` | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Fig. S2 | `RbFigS_adjustment_audit_corrected` | revision_analyses/luad_robustness/ (q06, q09 corrected estimator sensitivity) | results/luad_robustness/ |
| Fig. S3 | `FigureS1_library_metrics` | figures/supplementary_figures.py | results/tables/, results/qc/ |
| Fig. S4 | `RevFigS_catalogue` | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Fig. S5 | `FuFigS_luad_checks` | revision_analyses/replication_audit/ | results/replication_audit/ |
| Fig. S6 | `FuFigS_cohort_dependence` | revision_analyses/replication_audit/ | results/replication_audit/ |
| Fig. S7 | `FigureS5_power_testability` | figures/supplementary_figures.py | results/tables/, results/qc/ |
| Fig. S8 | `Figure4_independent_replication` | figures/ (base repository) | results/tables/ |
| Fig. S9 | `RevFig4_representative_sites` | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Fig. S10 | `ReFigS_adar1_cell_line_evidence` | revision_analyses/figure_restructuring/, revision_analyses/adar1_perturbation_binding/ | results/figure_restructuring/, results/adar1_perturbation_binding/ |
| Fig. S11 | `TFFig_regulator_screen` | revision_analyses/adar_regulator_screen/ (f01-f08, f10) | results/adar_regulator_screen/ |
| Fig. S12 | `Figure7_network_negative_result` | figures/ (base repository) | results/tables/ |
| Table S1 | cohorts | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S2 | protocol | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S3 | corrected | revision_analyses/replication_audit/ | results/replication_audit/ |
| Table S4 | adar1 | revision_analyses/figure_restructuring/ | results/figure_restructuring/ |
| Table S5 | adar2 | revision_analyses/adar2_perturbation_binding/ | results/adar2_perturbation_binding/ |
| Table S6 | prior | revision_analyses/luad_prior_site_comparison/ | results/luad_prior_site_comparison/ |
| Table S7 | robust | revision_analyses/luad_robustness/ | results/luad_robustness/ |
| Table S8 | software | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S9 | qc | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S10 | controls | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S11 | quant | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S12 | candidates | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Table S13 | cancerlevel | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Table S14 | sites | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S15 | luad | revision_analyses/replication_audit/ | results/replication_audit/ |
| Table S16 | replication | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S17 | shortlists | revision_analyses/reproducible_editing_revision/ | results/reproducible_editing_revision/ |
| Table S18 | technical | revision_analyses/replication_audit/ | results/replication_audit/ |
| Table S19 | audit | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S20 | models | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S21 | signatures | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S22 | singlecell | revision_analyses/luad_single_cell/ | results/luad_single_cell/ |
| Table S23 | tfscreen | revision_analyses/adar_regulator_screen/ | results/adar_regulator_screen/ |
| Table S24 | network | base repository (`analysis/`, frozen tables) | results/tables/ |
| Table S25 | cohortdep | revision_analyses/replication_audit/ | results/replication_audit/ |

The chromosome-wise (LOCO) index models in the frozen model and audit tables were computed with a defective index; corrected
counts are in results/luad_robustness/ (q09) and were re-derived independently in revision_analyses/submission_checks/v01_loco_independent_check.py
(results/submission_checks/loco_check/). Dated analysis plans: `docs/plans/`. Paths: scripts run from the repository root;
set EDITING_DATA_ROOT, EDITING_REFERENCE_DIR, EDITING_CONTAINER and, for cluster wrappers, EDITING_BIND and SUBMIT_DIR (docs/REPRODUCE.md).

### Added in the Communications Biology release candidate (before D-069)

Figure and table numbers of the Communications Biology manuscript are not fixed yet; items are listed by source file.

| Source figure / table | Script(s) | Result tables |
|---|---|---|
| `V2Fig4_second_cohort` (second independent LUAD cohort, GSE140343) | revision_analyses/second_cohort_validation/v02_figure.py (inputs from v01) | results/second_cohort_validation/ (`GSE140343/`, `figures/source_data/`) |
| `V2Fig4_second_cohort_dryrun_GSE87340` (pre-specified dry run of the same code on GSE87340) | v01 (`dryrun_GSE87340`), v02 | results/second_cohort_validation/dryrun_GSE87340*/ |
| Workbook `v2_gse140343_tables.xlsx` (cohort, per-site, adjusted-model, HUVEC tables) | revision_analyses/second_cohort_validation/v04_tables.py | results/second_cohort_validation/tables/ |
| Targeted validation panel | v03_targeted_panel.py | results/second_cohort_validation/v03_*.tsv |
| HUVEC ADAR2 knockdown (GSE60217) | revision_analyses/adar2_perturbation_binding/ (x01, x03, x04, x08; cohort `huvec`), run_huvec_analysis.sh | results/adar2_perturbation_binding/x0*_huvec_* |
| `D062_FigS_technical_robustness` (GSE140343 library batch and sensitivity analyses) | revision_analyses/robustness_characterisation/n07_figure_robustness.py (inputs n01, n01b, n02) | results/robustness_characterisation/figures/ |
| Frozen sets D591 / R420 / R172 with annotation | n00_sets.py | results/robustness_characterisation/n00_candidate_sets.tsv.gz |
| Annotation, ADAR evidence, GO enrichment, candidate ranking, prior-site overlap | n03, n04, n05, n06 | results/robustness_characterisation/n03_*–n06_* |
| `D063Fig1_design_and_quality` (study design with both LUAD validation cohorts; QC) | revision_analyses/manuscript_assets/fig1_design_d063.py | results/manuscript_assets/figures/; inputs results/qc/, metadata/, cohort `matrix_summary.tsv` |
| `D063FigS_functional` (functional characterisation) | revision_analyses/functional_characterisation/f03_figure.py | results/functional_characterisation/figures/ (source data per panel); results/manuscript_assets/tables/d063_set_tests.tsv |
| Workbooks `d062_characterisation_tables.xlsx`, `d063_functional_tables.xlsx`, `d063_set_tests.tsv` | revision_analyses/manuscript_assets/m01_tables.py (values copied from result files) | results/manuscript_assets/tables/ |
| Functional analyses A–F | revision_analyses/functional_characterisation/ (a00–f02) | results/functional_characterisation/ |
