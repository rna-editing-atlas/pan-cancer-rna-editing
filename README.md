# Disentangling global and site-specific A-to-I RNA editing changes across cancers identifies reproducible hypoediting in lung adenocarcinoma

Analysis code and derived data (repository formerly titled "Global and site-specific A-to-I RNA editing alterations across cancers").

Analysis code, derived result tables and figure sources for a pan-cancer study of adenosine-to-inosine (A-to-I) RNA
editing in tumour and matched adjacent-normal tissue, built entirely from public RNA-seq data, with site-level
replication of lung adenocarcinoma (LUAD) editing decreases in two independent cohorts.

> **Release 1.0.0-d069** (2026-12-04), aligned with the **D-069** manuscript (Communications Biology candidate; not yet
> submitted, not peer reviewed). Archived at Zenodo: https://doi.org/10.5281/zenodo.24835606. Code: MIT License
> ([LICENSE](LICENSE)); original derived data, figures and documentation: CC BY 4.0 ([LICENSE-DATA.md](LICENSE-DATA.md));
> third-party content keeps its terms ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md), [LICENSING.md](LICENSING.md)).
> Third-party values whose redistribution rights are not established were removed from this copy
> ([provenance/redactions_d069.tsv](provenance/redactions_d069.tsv)).

## D-069 manuscript figures

The active figures of the D-069 manuscript (Figs 1–7, Supplementary Figs 1–13) are in `results/figures_d069/` with per-panel
source tables, `FIGURE_MANIFEST.tsv` (number → file → SHA-256) and `Source_Data_D069.xlsx`. `figures_d069/render_d069.py`
re-renders all 20 from this repository plus the deposited data root and checks them byte for byte (20/20 identical when
the release was assembled). The principal numbers of the manuscript are traced to release tables by
`release_audit/tools/trace_d069_numbers.py` (29/29). Item numbering and scripts: [docs/MANUSCRIPT_MAP.md](docs/MANUSCRIPT_MAP.md).
Figures removed from the manuscript in D-069 (representative increases, transcription-factor screen, network rewiring,
single-cell data panels) remain in `results/` as analysis records only.

## Purpose

Editing rises in tumours together with ADAR activity, so a tumour–normal difference at an individual site can reflect
either that global shift or regulation of the site itself. The repository contains everything needed to trace each
reported number to code and to regenerate figures:

- **Track 1 — observed alterations:** tumour–normal differences in global editing activity (Alu Editing Index) and in
  site-level editing levels (fraction of edited reads per site).
- **Track 2 — activity-adjusted alterations:** site-level differences after accounting for ADAR-associated activity and
  depth, with audits of estimator sensitivity, over-adjustment, power and independent replication.
- **LUAD site-level reproducibility (post-freeze):** the frozen set of 591 LUAD decreases (discovery GSE40419) tested
  without retuning in GSE87340 and in a second independent cohort, GSE140343, followed by technical-robustness and
  biological-characterisation analyses.

## Main results (values are in `results/`)

- Global editing activity was higher in tumours in 7 of 10 cancer types and tracked ADAR1 expression.
- Track 1: 2,656 of 23,241 testable sites differed between tumour and normal (random-effects meta-analysis, FDR < 0.05).
- Track 2: 39 sites remained under the pre-specified pooled-residual estimator; the estimator over-adjusts and adjusted
  tests have limited power (counts are lower bounds). No statistically supported tumour-associated network rewiring.
- **Second LUAD cohort (GSE140343, 49 pairs):** 395 of 481 testable frozen decreases replicated (82%); 457 of 481 in
  the same direction; 420 of 493 replicated in the pooled two-cohort analysis (R420) and 172 in each cohort separately
  (R172) (`results/second_cohort_validation/`). Tissue is confounded with a measured library batch in GSE140343
  (fragment length, submission date); sensitivity analyses are in `results/robustness_characterisation/`.
- Endothelial ADAR2 knockdown (GSE60217) was uninformative by its pre-stated measurability criteria.

## Repository layout

| Path | Content |
|---|---|
| `workflow/` | Nextflow processing workflow (alignment, REDItools3/JACUSA2 discovery, filters, mpileup quantification, Alu Editing Index, QC gates); reference builders |
| `analysis/` | frozen base analyses: annotation, expression, site-level meta-analysis, networks, coupling, validation, signatures, audits |
| `figures/` | base main and supplementary figure scripts (shared style `figstyle.py`) |
| `figures_d069/` | D-069 renderer chain (`src/`), input maps (`inputs_repository.tsv`, `inputs_data_root.tsv`) and `render_d069.py` |
| `results/figures_d069/` | the 20 active D-069 figures, per-panel source tables, figure manifest, Source Data workbook |
| `revision_analyses/<module>/` | post-freeze analyses (see table below); results in `results/<module>/` |
| `results/tables/`, `results/qc/`, `results/figures/` | base derived tables, QC tables (incl. `qc/gse140343/`), rendered figures with per-panel source data |
| `metadata/` | frozen sample sheets (discovery, validation, controls, GSE140343) |
| `config/` | workflow parameters, QC gates, public download manifests (URLs, MD5) |
| `docs/` | methods, reproduction guide, environment, accessions, figure/table maps, glossary (incl. decision IDs), protocol and dated plans (`docs/plans/`) |
| `provenance/` | original-to-published file mappings with SHA-256 (`mapping*.tsv`), excluded files (`excluded*.tsv`) |
| `release_audit/` | scan, redistribution review, smoke test, PI items, assembly tools |
| `deposit/` | proposed data-deposit manifest (local; nothing uploaded) |

Post-freeze modules (`revision_analyses/`): `adjustment_reassessment`, `reproducible_editing_revision`,
`replication_audit` (shared statistics `fu_lib.py`), `adar1_perturbation_binding`, `adar2_perturbation_binding`,
`figure_restructuring`, `adar1_supplementary_table`, `luad_prior_site_comparison`, `luad_robustness`, `luad_single_cell`,
`adar_regulator_screen`, `submission_checks`, **`second_cohort_validation`** (`vlib.py`, v00–v04, GSE140343 and HUVEC
chains), **`robustness_characterisation`** (`nlib.py`, n00–n07), **`functional_characterisation`** (`dlib.py`, a00–f03) and
**`manuscript_assets`** (new Fig. 1 and the supplementary workbooks). Decision IDs in comments (D-0xx) are explained in
[docs/GLOSSARY.md](docs/GLOSSARY.md).

## Installation and environment

Python 3.12 with dependencies declared in `pyproject.toml` and pinned in `uv.lock`:

```bash
uv sync            # creates .venv with the locked versions
```

Versions used for the published results: numpy 2.5.3, pandas 2.3.3, scipy 1.18.1, statsmodels 0.15.0, pyarrow 25.0.1,
matplotlib 3.11.2, openpyxl 3.1.5, scikit-learn 1.9.1, lifelines 0.30.3, pysam 0.24.1, networkx 3.7, pyfaidx 0.9.0.4,
pyliftover 0.4.1, tqdm 4.70.1, pillow 12.3.0 (python-docx 1.2.0 and pypdfium2 5.15.2 are declared but not needed by the
analyses). Figures use the Arial typeface.

External tools (not redistributed; see [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md)): STAR 2.7.11b, samtools/bcftools/
htslib 1.23.1, REDItools3 3.7, JACUSA2 2.1.17, fastp 1.3.7, bedtools 2.31.1 (one apptainer image), Nextflow 26.04.3,
Ensembl VEP 116.2 (GTF mode, GENCODE v50), SRA Toolkit for read download, Slurm for the cluster chains. References:
GRCh38 primary assembly with GENCODE v50, dbSNP b157, REDIportal v3, UCSC RepeatMasker/simpleRepeat, MirGeneDB 3.0.
The functional analysis (`c01`, `c01b`) also needs the ViennaRNA 2.8.0 Python bindings (PyPI `ViennaRNA==2.8.0`, module `RNA`);
install them into the environment or point `VIENNARNA_SITE` at a directory that contains them.

### Environment variables

| Variable | Meaning | Default |
|---|---|---|
| `EDITING_DATA_ROOT` | root of workflow outputs and downloaded resources (`intermediate/`, `processed/`, `external/`, `reference/`) | `<repo>/data` |
| `EDITING_REFERENCE_DIR`, `EDITING_EXTERNAL_DIR` | reference and external resources for annotation | `reference`, `external` |
| `EDITING_SCRATCH` | temporary space | `scratch` |
| `EDITING_CONTAINER`, `VEP_SIF`, `SRA_TOOLS_CONTAINER` | apptainer images (workflow tools, VEP 116.2, SRA Toolkit) | — |
| `EDITING_BIND`, `SUBMIT_DIR`, `REPO`, `PYTHON` | cluster wrappers: bind paths, submit directory, repository root, interpreter | `$PWD`, `.`, `$PWD`, `python` |
| `FIGURE_OUTPUT_DIR` | where base figure scripts write | `results/figures` |
| `VIENNARNA_SITE` | optional extra `sys.path` entry holding the ViennaRNA 2.8.0 bindings | — |

Post-freeze scripts are run from their module directory or the repository root; their shared libraries resolve the
data root from `EDITING_DATA_ROOT`. A few single-cell scripts address `data/...` literally: link `data` to the data root
(`ln -s "$EDITING_DATA_ROOT" data`).

## Input-data requirements

No controlled-access data are used. Inputs are public reads (FASTQ from SRA/ENA, accessions in
[docs/DATA_ACCESSIONS.md](docs/DATA_ACCESSIONS.md) and the `runs` column of each sample sheet), reference files
(`config/downloads/`), and processed public resources and supplementary tables listed in DATA_ACCESSIONS.md. Workflow
outputs are expected under `EDITING_DATA_ROOT` in this layout:

| Path under the data root | Content | Produced by |
|---|---|---|
| `intermediate/persample/{align,discover,jacusa,strand,aei}/` | per-library BAMs and caller outputs (discovery and validation) | `workflow/main.nf` |
| `intermediate/{discovery,validation,controls}_cohort/matrix/` | `sites.tsv`, `level_wide.parquet`, `er_wide.parquet` | `workflow/cohort.nf` |
| `intermediate/gse140343_persample/`, `intermediate/gse140343_cohort/matrix/` | GSE140343 per-library outputs and matrix at the discovery union | `main.nf`; `second_cohort_validation/gse140343_cohort_chain.sh` |
| `processed/{discovery,validation,gse140343}/expression/` | gene expression and `covariates.tsv` | `analysis/expression/build_expression.py` |
| `processed/annotation/discovery_sites.annot.tsv.gz` | site annotation | `analysis/annotation/annotate_sites.py` |
| `processed/reassessment_2026-11-18/` | per-site reassessment parquets | `adjustment_reassessment/r03` |
| `intermediate/adar2_external_2026-11-19/<cohort>/`, `intermediate/adar1_integration_2026-11-20/` | perturbation-series quantifications | module chains |
| `external/`, `reference/` | downloaded resources (GO, prior site lists under `external/prior_sites_2026-11-26/`, liftOver chain, genome FASTA, GENCODE BED, RepeatMasker Alu BED) | `workflow/fetch_urls.sh`, `config/downloads/` |
| `external/functional_d063_2026-11-26/` | `TCGA.LUAD.miRNA_HiSeq_gene.gz`, `mirbase_mature.fa`, `miR_Family_Info.txt` | functional analysis inputs (DATA_ACCESSIONS.md) |
| `external/xu2020_d063/xu2020_cell_mmc1.xlsx` | Xu et al. 2020 Table S1 (GSE140343 clinical annotation; **not redistributed**, obtain from the publisher) | `f02` |
| `external/geo/GSE40419_meta.txt`, `external/geo/GSE87340_meta.txt` | GEO series-matrix sample characteristics | `f01` |
| `external/encode_eclip/`, `external/mirna/mirgenedb_hsa_mature.fa` | ENCODE eCLIP peaks (`config/downloads/encode_eclip_peaks.tsv`); MirGeneDB 3.0 mature sequences | `d01`, `b01` |

Approximate scale: reads ≈ 10 TB transient; per-library alignment 12 CPUs / 56 GB; cohort matrices up to 160 GB RAM.

## Analysis workflow overview

1. **Processing** (`workflow/`): per-library alignment and editing discovery → cohort union of high-confidence A>G
   sites → mpileup re-quantification → matrices; QC gates fixed before results ([docs/protocol](docs/protocol)).
2. **Base analyses** (`analysis/`): annotation → expression → site-level pan-cancer meta-analysis → networks/rewiring →
   coupling → frozen independent validation → audits.
3. **Post-freeze analyses** (`revision_analyses/`): adjustment reassessment and replication audit (procedure "P") →
   LUAD candidate family, robustness, single-cell, perturbation/binding evidence, regulator screen →
   **second-cohort validation** (`v00` gate: the matrix-level code must reproduce GSE87340 exactly; `v01` GSE140343
   outcome; `v02` figure; `v03` targeted panel; `v04` tables) → **robustness and characterisation** (`n00` frozen-set gate;
   `n01`/`n01b` library covariates and fragment length from BAMs; `n02` sensitivity analyses; `n03` annotation/ADAR
   evidence; `n04` GO enrichment; `n05` candidate ranking; `n06` prior-site overlap; `n07` figure).
4. **Functional characterisation** (`revision_analyses/functional_characterisation/`; plan and amendments A1–A5 in
   `docs/plans/functional_characterisation_*.md`): `a00` set/background site table and matched strata (20 matched background
   sites per R172/R420 site) → `a01` editing–host-gene expression coupling in all three LUAD cohorts → `b01` predicted
   microRNA site gains/losses (TargetScan canonical types; miRBase/MirGeneDB seeds; TCGA-LUAD miRNA expression) → `c01`/`c01b`
   RNA structure with ViennaRNA (local folding, ensemble ΔG, inverted Alu partners, clusters) → `d01` ENCODE eCLIP overlap →
   `e00` gene-weighted sensitivity, `e01` integrated candidate table → `f01`/`f02` exploratory clinical associations of a
   tumour hypoediting score → `f03` supplementary figure; `manuscript_assets/m01_tables.py` and `fig1_design_d063.py` build the
   workbooks and Fig. 1.

## Reproduction

Full guide: [docs/REPRODUCE.md](docs/REPRODUCE.md). Levels, lightest first:

```bash
# 0. environment
uv sync; export EDITING_DATA_ROOT=/path/to/data MPLBACKEND=Agg

# 1. from shipped tables only (seconds)
uv run python analysis/audit/estimator_discordance.py
(cd revision_analyses/robustness_characterisation && uv run python n00_sets.py)   # gate: D591=591, R420=420, R172=172

# 2. second-cohort validation from the cohort matrices (minutes; needs EDITING_DATA_ROOT)
cd revision_analyses/second_cohort_validation
uv run python v00_gate.py           # must print GATE_V0 = "PASS" before anything else is run
uv run python v01_validation.py GSE140343
uv run python v02_figure.py GSE140343
uv run python v03_targeted_panel.py --with-gse140343
uv run python v04_tables.py
# pre-specified dry runs on GSE87340: v01_validation.py GSE87340 --tag dryrun_GSE87340 [--null-signflip]
cd ../robustness_characterisation
for s in n01_b2_covariates n01b_fragment_length n02_b3_sensitivity n03_c1c2_annotation_adar n04_c3_enrichment \
         n05_c4_candidates n06_prior_site_overlap n07_figure_robustness; do uv run python $s.py; done
cd ../functional_characterisation                 # functional analysis (VIENNARNA_SITE if the bindings are not installed)
for s in a00_sites a01_editing_expression b01_mirna c01_structure c01b_tests_clusters d01_eclip e00_gene_weighted \
         e01_candidates f01_clinical f02_clinical_gse140343; do uv run python $s.py; done
cd ../manuscript_assets && uv run python m01_tables.py && cd ../functional_characterisation && uv run python f03_figure.py
cd ../.. && uv run python revision_analyses/manuscript_assets/fig1_design_d063.py

# 3. from public reads (cluster scale): workflow/ (docs/REPRODUCE.md §3), then
#    revision_analyses/second_cohort_validation/gse140343_cohort_chain.sh and huvec_adar2_chain.sh + run_huvec_analysis.sh
```

Each script's arguments are given in its header docstring (`n01`, `n01b` take a worker count, `n04` the number of
permutations, default 10,000). Plan: `docs/plans/second_cohort_validation_plan.md`. Scripts append a run ledger to `provenance/run_ledger.tsv`.

## Figure-generation scripts

| Figure | Script |
|---|---|
| Base main figures 1–7 and supplementary figures | `figures/figure*.py`, `figures/supplementary_figures.py` |
| Post-freeze figures (reproducible changes, LUAD decreases, activity-linked increases, robustness, single cell, regulator screen, corrected presentations) | `revision_analyses/*/` figure scripts (`f01_*`, `r01_figures.py`, `q06_figures.py`, `s09_figures.py`, `f07_figure_tf.py`, `submission_checks/s03_figures.py`) |
| Second LUAD cohort (`V2Fig4_second_cohort`) | `revision_analyses/second_cohort_validation/v02_figure.py` |
| GSE140343 technical robustness (`D062_FigS_technical_robustness`) | `revision_analyses/robustness_characterisation/n07_figure_robustness.py` |
| Study design and QC, both LUAD validation cohorts (`D063Fig1_design_and_quality`, new Fig. 1) | `revision_analyses/manuscript_assets/fig1_design_d063.py` |
| Functional characterisation (`D063FigS_functional`) | `revision_analyses/functional_characterisation/f03_figure.py` |
| **All active D-069 figures** (presentation layer over the scripts above) | `figures_d069/render_d069.py` → `figures_d069/src/revision_d069_2026-12-04/r01_render.py`, `r02_fig7_schematic.py` |

The figure-to-script-to-table map, with the D-069 numbering, is [docs/MANUSCRIPT_MAP.md](docs/MANUSCRIPT_MAP.md). Every figure is written as PDF, SVG and 600-dpi PNG; per-panel source data are in `figures/source_data/` (Fig. 1
`D063Fig1_design_and_quality` reads the shipped QC tables and sample sheets directly).

## Expected outputs

- `results/second_cohort_validation/`: `v00_gate.tsv` (gate PASS: 196/318 M0, 166 PD1, 189 M1 reproduced from the
  matrices), `GSE140343/V1_site_results.tsv.gz` (per-site validation; 395/481 replicated), `V2`–`V7` (bootstrap,
  leave-one-patient-out, per-patient, adjusted models, pooled two-cohort), `T1`/`T2`/`T5`, `C1`, figures and workbook.
- `results/robustness_characterisation/`: `n00_candidate_sets.tsv.gz` (frozen sets with annotation), `n01*` library
  covariates and fragment length, `n02_*` sensitivity analyses, `n03_*`–`n06_*` evidence, GO, ranking and prior-site
  overlap, figure and source data.
- `results/functional_characterisation/`: `a00_*` site table and matched draws, `a01_*` coupling per cohort, `b01_*` microRNA
  catalogue and site changes, `c01_*` structure metrics and clusters, `d01_*` eCLIP overlap, `e00`/`e01` sensitivity and the
  integrated R172 candidate table, `f01_*` clinical scores (GSE40419, GSE87340), logs, figure and source data.
- `results/manuscript_assets/`: supplementary workbooks, set-test summary and Fig. 1.
- `results/adar2_perturbation_binding/x0*_huvec_*`: HUVEC per-site statistics and set-level tests.
- Shipped outputs were produced by the code here; the light steps above reproduce them (see
  `release_audit/smoke_test.md`). gzip outputs differ from the shipped bytes only in the gzip header time stamp.

## Provenance and version

- Scientific freeze of the base analyses: decision D-047 (tag in the private analysis repository). Post-freeze analyses
  follow dated plans and amendment records in `docs/plans/`.
- `provenance/mapping.tsv` (base), `mapping_revision.tsv` (first revision modules) and `mapping_commsbio.tsv` (this
  candidate) list every published file with its original path and SHA-256 before and after path/name rewriting; code
  differs from the originals only in paths, module names and comments. Data tables are byte-identical copies.
- Excluded files and reasons: `provenance/excluded*.tsv` (manuscript builders, number audits, AI-use records, run logs,
  raw downloaded metadata records).
- Release 1.0.0-d069: tag `v1.0.0-d069`, Zenodo version DOI 10.5281/zenodo.24835606 (data-root deposit and this
  repository snapshot in one record). Earlier unreleased candidate numbering (0.1.0) is superseded.

## Citation

See [CITATION.cff](CITATION.cff). Cite the archived release as: Ha, H. (2026). Disentangling global and site-specific
A-to-I RNA editing changes across cancers: analysis code, derived data and figure sources (release 1.0.0-d069). Zenodo.
https://doi.org/10.5281/zenodo.24835606. Manuscript in preparation.

## Use of AI-assisted tools

The code and documentation were developed with an AI coding agent under the author's direction; the accompanying
manuscript discloses tools, versions and prompts. All figures are plots of analysed data produced by the scripts here.
