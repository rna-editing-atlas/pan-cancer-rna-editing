# Public dataset accessions

Generated from `metadata/*_samples.tsv` and `results/qc/*/exclusions.tsv`. All data are open-access GEO/SRA records.

## Discovery set: 716 libraries, 358 patients, 758 SRA runs

| GEO series | Cancer | Libraries | Patients | SRA runs | QC-excluded | Layout | Read length (bp) |
|---|---|---|---|---|---|---|---|
| [GSE104836](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104836) | COAD | 20 | 10 | 20 | 1 | PE | 150 |
| [GSE114740](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114740) | PRAD | 20 | 10 | 20 | 4 | PE | 90 |
| [GSE122401](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122401) | STAD | 120 | 60 | 120 | 1 | PE | 100,101 |
| [GSE126964](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126964) | KIRC | 22 | 11 | 22 | 0 | PE | 150 |
| [GSE127165](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127165) | HNSC | 114 | 57 | 114 | 0 | PE | 150 |
| [GSE130605](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130605) | HNSC | 2 | 1 | 2 | 0 | PE | 150 |
| [GSE183947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183947) | BRCA | 58 | 29 | 58 | 17 | PE | 150 |
| [GSE213647](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213647) | THCA | 122 | 61 | 122 | 6 | PE | 101 |
| [GSE40419](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40419) | LUAD | 120 | 60 | 123 | 3 | PE | 101 |
| [GSE77314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77314) | LIHC | 102 | 51 | 102 | 1 | PE | 100 |
| [GSE81089](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81089) | LUAD | 2 | 1 | 2 | 0 | PE | 101 |
| [GSE81089](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81089) | LUSC | 14 | 7 | 53 | 0 | PE | 101 |

## Validation set: 214 libraries, 107 patients, 214 SRA runs

| GEO series | Cancer | Libraries | Patients | SRA runs | QC-excluded | Layout | Read length (bp) |
|---|---|---|---|---|---|---|---|
| [GSE102101](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102101) | KIRC | 20 | 10 | 20 | 0 | PE | 74,76 |
| [GSE130605](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130605) | HNSC | 98 | 49 | 98 | 0 | PE | 146,147,149 |
| [GSE87340](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87340) | LUAD | 54 | 27 | 54 | 0 | PE | 50 |
| [GSE94660](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94660) | LIHC | 42 | 21 | 42 | 0 | PE | 100 |

## Control libraries (ADAR1 knockout and wild type)

| Sample | GEO series | SRA run | Layout |
|---|---|---|---|
| GSE115127_HeLa_WT_R1 | GSE115127 | SRR7239121 | SE |
| GSE115127_HeLa_ADAR1KO_R1 | GSE115127 | SRR7239129 | SE |
| GSE99249_HEK_WT_mock1 | GSE99249 | SRR5564274 | PE |
| GSE99249_HEK_WT_mock2 | GSE99249 | SRR5564275 | PE |
| GSE99249_HEK_WT_mock3 | GSE99249 | SRR5564276 | PE |
| GSE99249_HEK_ADAR1KO_mock1 | GSE99249 | SRR5564268 | PE |
| GSE99249_HEK_ADAR1KO_mock2 | GSE99249 | SRR5564272 | PE |
| GSE99249_HEK_ADAR1KO_mock3 | GSE99249 | SRR5564273 | PE |

Per-library SRA run accessions are in the `runs` column of each sample sheet. Reference resources and the ENCODE
eCLIP file manifest are listed in `config/downloads/` and [ENVIRONMENT.md](ENVIRONMENT.md).

## Second independent LUAD validation cohort (post-freeze; `revision_analyses/second_cohort_validation/`)

| GEO series | SRA study | Cancer | Libraries | Patients (paired) | SRA runs | QC-excluded | Layout | Read length (bp) |
|---|---|---|---|---|---|---|---|---|
| [GSE140343](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140343) | SRP229747 | LUAD | 100 | 51 (49) | 100 | 0 | PE | 150 |

Sample sheet: `metadata/gse140343_samples.tsv`; per-run ENA metadata with FASTQ MD5: `results/second_cohort_validation/manifest/`;
per-library verification: `provenance/gse140343_sample_verification.tsv`.

## Public perturbation, binding and single-cell series used by the post-freeze analyses

| Accession | Content | Module |
|---|---|---|
| [GSE147487](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147487) | A549 siADAR1/siADAR2 RNA-seq | `adar2_perturbation_binding` |
| [GSE228133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228133) | PASMC siADAR RNA-seq | `adar2_perturbation_binding` |
| [GSE60217](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60217) | HUVEC ADAR1/ADAR2 knockdown (SRR1539273–SRR1539280; sheet `results/adar2_perturbation_binding/manifest/huvec_GSE60217_sample_sheet.tsv`) | `adar2_perturbation_binding` |
| [GSE99249](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99249), [GSE115127](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115127) | HEK293 / HeLa ADAR1 knockout controls | base `analysis/audit/`, `adjustment_reassessment` |
| [GSE55361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55361), [GSE188937](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188937), [GSE230844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230844) | ADAR1 CLIP, RIP and iCLIP peak files (processed GEO supplements) | `adar1_perturbation_binding` |
| ADAR2 CuCLIP/PAR-CLIP clusters (Nat Commun 2026, Supplementary Data 5); ADAR2 RIP-seq (Genes 2017, 8:68, Tables S1–S2) | ADAR2 binding (processed supplements only) | `adar2_perturbation_binding` |
| [PRJNA591860](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA591860) | Maynard et al. 2020 LUAD Smart-seq2 single cells | `luad_single_cell` |
| [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907), [GSE308103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308103), [GSE138734](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138734) | LUAD single-cell / pseudobulk expression; RNA Atlas (auxiliary) | `luad_single_cell` |
| ENCODE eCLIP (K562, HepG2) | Peak-overlap annotation; file accessions and MD5 in `config/downloads/encode_eclip_peaks.tsv` | base `analysis/audit/` |

## Processed public resources (open-access tier only)

| Resource | Content used | Module |
|---|---|---|
| TCGA via the GDC PanCanAtlas files and the UCSC Xena GDC hub | LUAD expression, clinical, ABSOLUTE purity, immune/composition scores (open-access tier) | `adar_regulator_screen`, base Tier-1 analyses |
| GTEx, via Tan et al. 2017 (Nature 550:249) Supplementary File 1 and Gabay et al. 2022 Supplementary Data 1 | Per-sample editing levels across tissues | `luad_robustness` |
| REDIportal v3 (hg38 TABLE1) | Known-site membership flag | base annotation |
| GENCODE v50 / GRCh38; dbSNP b157; UCSC RepeatMasker, simpleRepeat, liftOver chains; MirGeneDB 3.0; Ensembl VEP 116.2 | Reference and annotation | base workflow and annotation |
| Gene Ontology (go-basic.obo, goa_human.gaf; downloaded 2026-11-26) | GO enrichment | `robustness_characterisation` |
| CollecTRI (OmniPath), TRRUST v2, JASPAR 2024 CORE, UCSC encRegTfbsClustered, Lambert et al. 2018 TF list | Transcription-factor screen | `adar_regulator_screen` |

## External published site lists (supplementary tables; not redistributed)

| Study | Source | Use |
|---|---|---|
| Sharpnack et al. 2018, EBioMedicine (TCGA LUAD tumour–normal edits; PMC5828651, Table S3) | Europe PMC supplementary files | Prior-site comparison (`luad_prior_site_comparison`, `robustness_characterisation` n06) |
| Peng et al. 2017, Oncotarget 8:11517 (LUAD editome; PMC5355282) | Europe PMC supplementary files | Prior-site overlap (n06) |
| CAeditome (Wu et al. 2023, Genomics Proteomics Bioinformatics; ccsm.uth.edu/CAeditome) | `DifferentialResults.txt`, `ADARInformation.txt` | Prior-site overlap and ADAR correlation (n06) |
| Chen et al. 2023 (Mol Carcinog; PMC10107479), Li et al. 2026 (VPS41), Chigaev et al. 2019 (PMC6435843), Hong et al. 2018 (PMC6125626), Pinto et al. 2018 (PMC5758889) | Europe PMC supplementary files | Prior-site overlap (n06; non-independent or context lists) |
| Han et al. 2015 (Cancer Cell), Chan et al. 2023 (Cancer Res) | Publisher supplementary files | Coordinate controls / context (`luad_prior_site_comparison`) |

## Functional-analysis inputs (`revision_analyses/functional_characterisation/`; not redistributed)

| Resource | File on the data root | Source | SHA-256 |
|---|---|---|---|
| TCGA-LUAD miRNA expression, mature-miRNA level, log2(RPM+1) (open access) | `external/functional_d063_2026-11-26/TCGA.LUAD.miRNA_HiSeq_gene.gz` | UCSC Xena legacy TCGA hub, dataset `TCGA.LUAD.sampleMap/miRNA_HiSeq_gene` (the GDC hub returned 403; plan amendment A2) | `59b988fa…f55589` |
| miRBase mature sequences | `external/functional_d063_2026-11-26/mirbase_mature.fa` | miRBase `mature.fa` (mirbase.org download) | `52d69eeb…2779ff` |
| TargetScan 8.0 miRNA family information (conservation class) | `external/functional_d063_2026-11-26/miR_Family_Info.txt` (from `miR_Family_Info.txt.zip`) | TargetScanHuman 8.0 data download | zip `d91827b9…dc3b7a` |
| MirGeneDB 3.0 human mature sequences | `external/mirna/mirgenedb_hsa_mature.fa` | mirgenedb.org download | — |
| ENCODE eCLIP IDR peaks (K562, HepG2) | `external/encode_eclip/` | ENCODE portal; accessions and MD5 in `config/downloads/encode_eclip_peaks.tsv` | MD5 in manifest |
| Xu et al. 2020, *Cell* 182:245 (doi:10.1016/j.cell.2020.05.043), Table S1 (`mmc1.xlsx`, sheet "Table S1A"): smoking, stage, EGFR/KRAS/TP53, pathology purity/stroma/immune for the GSE140343 patients | `external/xu2020_d063/xu2020_cell_mmc1.xlsx` | publisher supplementary file (Elsevier); **obtain from the publisher**, not included | `3c01b7ed…fe140` |
| GEO series-matrix sample characteristics for GSE40419 and GSE87340 | `external/geo/GSE40419_meta.txt`, `external/geo/GSE87340_meta.txt` | GEO series matrix files (`!Sample_characteristics_ch1`) | — |
| ViennaRNA 2.8.0 (software) | Python bindings | PyPI `ViennaRNA==2.8.0` | — |

Exact download URLs of the Xena, miRBase and TargetScan files were not recorded at download time; the checksums
identify the files used (full values in the data root's `SHA256SUMS.txt` / `SHA256SUMS`).
