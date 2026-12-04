# Software environment

## Python (analysis, statistics, figures)
Python 3.12; dependencies declared in `pyproject.toml` and pinned in `uv.lock` (`uv sync`). Versions used for the
published results: numpy 2.5.3, scipy 1.18.1, pandas 2.3.3, statsmodels 0.15.0, matplotlib 3.11.2, pyarrow 25.0.1,
openpyxl 3.1.5, pysam 0.24.1. Figures use the Arial typeface (the figure scripts stop if it is not installed).

## Workflow tools (apptainer image)
REDItools3 3.7 · JACUSA2 2.1.17 · STAR 2.7.11b · samtools/bcftools/htslib 1.23.1 · fastp 1.3.7 · bedtools 2.31.1 ·
pysam 0.24.1 · Python 3.12 · OpenJDK 17. Workflow manager: Nextflow 26.04.3. Annotation: Ensembl VEP 116.2 (GTF mode).

## References
GRCh38 primary assembly with GENCODE v50; dbSNP b157 (common SNVs, MAF ≥ 0.01); REDIportal v3; UCSC RepeatMasker and
simpleRepeat (hg38); MirGeneDB 3.0; ENCODE eCLIP merged-replicate peaks. Download manifests: `config/downloads/`.

## Resources (for orientation)
The workflow was run on a Slurm cluster; per-sample alignment used 12 CPUs and 56 GB; cohort quantification and network
analyses used up to 48–160 GB RAM for the largest steps.
