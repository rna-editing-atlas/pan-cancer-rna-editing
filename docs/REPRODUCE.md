# Reproduction guide

Three levels of reproduction, from lightest to heaviest.

## 0. Environment

- Python 3.12 environment: `uv sync` (dependencies pinned in `uv.lock`; see [ENVIRONMENT.md](ENVIRONMENT.md)).
- Workflow tools (in one apptainer image): REDItools3 3.7, JACUSA2 2.1.17, STAR 2.7.11b, samtools/bcftools/htslib 1.23.1,
  fastp 1.3.7, bedtools 2.31.1, pysam 0.24.1; Nextflow 26.04.3; Ensembl VEP 116.2 (separate image).
- Environment variables used by the analysis and figure scripts:

| Variable | Meaning | Default |
|---|---|---|
| `EDITING_DATA_ROOT` | root of workflow outputs (`processed/`, `intermediate/`, `external/`, `reference/`) | `<repo>/data` |
| `EDITING_REFERENCE_DIR`, `EDITING_EXTERNAL_DIR` | reference and external resources for annotation | `reference`, `external` |
| `EDITING_SCRATCH` | temporary space | system temp |
| `VEP_SIF`, `EDITING_CONTAINER` | apptainer images of Ensembl VEP 116.2 and of the workflow tools | — |
| `GENCODE_GENES_BED` | GENCODE v50 gene BED from `workflow/reference/build_gene_annotation.py` | `reference/gencode_v50/genes.bed` |
| `FIGURE_OUTPUT_DIR` | where figure scripts write | `results/figures` |

## 1. Statistics from the shipped tables (minutes)

Every number reported in the manuscript is in `results/tables` (see [FIGURES_AND_TABLES.md](FIGURES_AND_TABLES.md)).
Example of a script that runs on shipped tables only:

```bash
uv run python analysis/audit/estimator_discordance.py      # rewrites results/tables/genotype_screen/estimator_discordance.tsv
```

## 2. Figures from workflow outputs (minutes; needs `EDITING_DATA_ROOT`)

```bash
export EDITING_DATA_ROOT=/path/to/data FIGURE_OUTPUT_DIR=/tmp/figures
for f in figures/figure*.py figures/supplementary_figures.py; do uv run python "$f"; done
```

The figure scripts read shipped tables plus workflow outputs: editing matrices
(`intermediate/discovery_cohort/matrix/{sites.tsv,level_wide.parquet,er_wide.parquet}`), expression and covariates
(`processed/{discovery,validation}/expression/`), network and rewiring outputs (`processed/{discovery,validation}/{networks,rewiring}/`),
pan-cancer tables (`processed/discovery/pancancer/`) and site annotation (`processed/annotation/discovery_sites.annot.tsv.gz`).

## 3. Full analysis from public reads (cluster scale)

1. **References** (`workflow/reference/`): GENCODE v50 annotation and strand-unique Alu intervals
   (`build_gene_annotation.py`), UCSC repeats (`build_repeat_bed.py`), dbSNP b157 common SNVs (`build_dbsnp_common_snv.sh`,
   `build_dbsnp_bitmap.py`), REDIportal v3 sites; download manifests in `config/downloads/` (`workflow/fetch_urls.sh`).
   Set the reference paths in `config/editing_params.json`.
2. **Reads:** SRA runs listed in `metadata/*_samples.tsv` (column `runs`), placed as `<fastq_root>/<run>/<run>_{1,2}.fastq.gz`.
3. **Per-sample processing:**
   `nextflow run workflow/main.nf -c workflow/nextflow.config --container <image> --sheet metadata/discovery_samples.tsv --fastq_root <dir> --outdir <out> --star_index <index> --ref_fasta <fa> --alu_bed <bed> --twopass <Basic|None>`
   (`--twopass Basic` was used for the first 202 discovery libraries, `None` for the remaining 514 discovery and all 214
   validation libraries after an equivalence test; see [METHODS.md](METHODS.md)).
4. **Cohort steps** (union of high-confidence A>G sites, mpileup re-quantification, matrix):
   `nextflow run workflow/cohort.nf -c workflow/nextflow.config --samples <ids.txt> --sa1_dir <out> --outdir intermediate/discovery_cohort`
   (validation: quantified at the discovery union only).
5. **Analyses** (each script documents its arguments with `--help`), in order:
   `analysis/annotation/annotate_sites.py` → `analysis/expression/build_expression.py` → `analysis/networks/build_networks.py`
   → `analysis/networks/rewiring.py` and `hub_stability.py` → `analysis/site_level/pancancer_meta_analysis.py` →
   `analysis/networks/hub_audit.py`, `rewiring_assessment.py`, `analysis/coupling/*.py` → `analysis/validation/validate.py`
   → `analysis/signatures/expression_signatures.py` → `analysis/audit/*.py` → `figures/*.py`.

## What has been verified for this snapshot

- All 15 figures were regenerated from this repository's code against the original workflow outputs and are
  pixel-identical to the published PNGs; all 8 per-panel source-data tables are identical.
- `analysis/audit/estimator_discordance.py` reproduces its shipped table byte-for-byte; the recovered producer scripts
  (`adar_dependence_of_adjusted_sites.py`, `replicated_sites.py`, `rewiring_variance_diagnostics.py`,
  `adar1_knockout_*`) reproduced their tables byte-for-byte before publication.
- All Python files compile; every analysis entry point answers `--help` (except `analysis/audit/eclip_overlap.py`, a
  fixed-input script); shell scripts pass `bash -n`; code differs from the original only in paths and names
  (token-level comparison in `provenance/`).
- **Not re-run for this snapshot:** the full workflow from reads, network construction and the 1,000-permutation
  rewiring test (days of cluster time). Their outputs are the ones shipped.

## D-069 manuscript figures and principal numbers

All active figures of the D-069 manuscript (Figs 1–7, Supplementary Figs 1–13) are re-rendered from this repository and
the deposited data root, and compared byte for byte with `results/figures_d069/`:

```bash
# data root: data_root/ unpacked from data_root.tar.gz of the Zenodo record https://doi.org/10.5281/zenodo.24835606
# (the renderer reads 16 of its 24 files, ~822 MB, listed with SHA-256 in figures_d069/inputs_data_root.tsv)
export EDITING_DATA_ROOT=/path/to/deposit/data_root MPLBACKEND=Agg
uv run python figures_d069/render_d069.py --out /tmp/d069_render      # prints IDENTICAL/DIFFERENT per figure; exit 0 = 20/20
uv run python release_audit/tools/trace_d069_numbers.py               # principal manuscript numbers from release tables (29/29)
```

`render_d069.py` stages a temporary tree in which every repository input of the renderer (103 files,
`figures_d069/inputs_repository.tsv`) is a link to its byte-identical copy in this repository, then runs the D-069 renderer
(`figures_d069/src/revision_d069_2026-12-04/r01_render.py --mode d069`, active figures only, and `r02_fig7_schematic.py`).
The renderer executes the analysis figure scripts with asserted presentation substitutions (layout, typography, panel
selection); it does not recompute statistics. Byte identity requires the pinned environment (`uv.lock`) and the Arial
typeface; on another platform, compare the per-panel source tables (`results/figures_d069/source_data/`) instead.
None of the redacted third-party columns (provenance/redactions_d069.tsv) is an input of any active figure.
