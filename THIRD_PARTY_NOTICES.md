# Third-party notices

## Python libraries (declared dependencies; licence as stated in the installed package metadata)
| Package | Version | Licence |
|---|---|---|
| numpy | 2.5.3 | BSD-3-Clause (with 0BSD, MIT, Zlib components) |
| pandas | 2.3.3 | BSD-3-Clause |
| scipy | 1.18.1 | BSD |
| statsmodels | 0.15.0 | BSD-3-Clause |
| pyarrow | 25.0.1 | Apache-2.0 |
| openpyxl | 3.1.5 | MIT |
| matplotlib | 3.11.2 | Matplotlib License (PSF-based) |
| scikit-learn | 1.9.1 | BSD-3-Clause |
| lifelines | 0.30.3 | MIT |
| pysam | 0.24.1 | MIT |
| networkx | 3.7 | BSD-3-Clause |
| pyfaidx | 0.9.0.4 | BSD-3-Clause |
| tqdm | 4.70.1 | MPL-2.0 and MIT |
| pyliftover | 0.4.1 | MIT |
| python-docx | 1.2.0 | MIT |
| pypdfium2 | 5.15.2 | BSD-3-Clause, Apache-2.0 |
All are permissive and compatible with an MIT licence for the original code. None is vendored in this repository.

## Command-line tools (invoked by the workflow; not redistributed)
REDItools3, JACUSA2, STAR, samtools/bcftools/htslib, fastp, bedtools, Nextflow, Ensembl VEP. Users obtain them from
their upstream distributions under their own licences.

## Data resources (not redistributed; derived values only)
| Resource | Use here |
|---|---|
| GEO/SRA RNA-seq (accessions in `docs/DATA_ACCESSIONS.md`) | input reads (not included) |
| GENCODE v50, GRCh38 | annotation, region classes |
| dbSNP b157 | germline filter |
| REDIportal v3 | known-site rescue; boolean membership flag in tables |
| UCSC RepeatMasker/simpleRepeat | repeat classes |
| MirGeneDB 3.0 | predicted microRNA seed gains/losses |
| ENCODE eCLIP (K562, HepG2) | peak-overlap annotation; file manifest in `config/downloads/` |
| Ensembl VEP 116.2 | recoding predictions |
Please cite these resources as listed in the accompanying article.

## D-069 release: licence check and redactions (2026-12-04)

Terms of every third-party resource contributing values to this release were re-checked on 2026-12-04
(`release_audit/redistribution_review_d069.md`). Copied values from Sharpnack et al. 2018 (CC BY-NC-ND), CAeditome
(Wu et al. 2023; copyright / CC BY-NC-ND), Xu et al. 2020 Table S1 (Elsevier user licence), the ADAR2 CuCLIP/PAR-CLIP
clusters of Wang et al. 2026 (CC BY-NC-ND) and TargetScan conservation classes were removed from this copy
(`provenance/redactions_d069.tsv`). TRRUST v2 (CC BY-SA 4.0) and CollecTRI (Müller-Dott et al. 2023) appear only as
membership flags computed here (`trrust` is False for every pair; no TRRUST record, mode or PMID is reproduced). Remaining derived content is attributed as follows:
GEO/SRA/ENA series (accessions in docs/DATA_ACCESSIONS.md; NCBI places no restrictions, submitters may hold rights);
TCGA/GDC open-access data and UCSC Xena (acknowledged per the GDC data use policy; no attempt to identify participants);
ENCODE (eCLIP peak files and TF ChIP-seq clusters; accessions in config/downloads/encode_eclip_peaks.tsv); REDIportal v3;
GTEx (via Tan et al. 2017 and Gabay et al. 2022, CC BY); MirGeneDB 3.0; miRBase (public domain); JASPAR 2024 (CC BY 4.0);
Gene Ontology (CC BY 4.0); Lambert et al. 2018 (gene identifiers); Maynard et al. 2020 Table S1 (CC BY 4.0);
Peng et al. 2017 (CC BY); Chen et al. 2023, Li et al. 2026, Chigaev et al. 2019, Hong et al. 2018, Pinto et al. 2018
(overlap flags only); Chan et al. 2023 (six site coordinates) and Han et al. 2015 (three control-site descriptors), cited as
factual site identifiers; GSE40419 clinical annotation from the GEO sample records.
