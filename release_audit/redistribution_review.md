# Redistribution review (2026-11-26)

Question: may the derived per-site results in this repository and in the proposed deposit (`deposit/MANIFEST.tsv`) be
redistributed, and with what attribution? Based on `THIRD_PARTY_NOTICES.md`, `docs/THIRD_PARTY_NOTICES_REVISION.md`
and the sources' stated terms. **This is a technical review, not legal advice; the PI/institution decides.**

Licence checks made on 2026-11-26:

| Source | What was checked | Result |
|---|---|---|
| Europe PMC REST API, `search?query=PMCID:...&resultType=core` (https://www.ebi.ac.uk/europepmc/webservices/rest/search) | article licence of PMC5828651, PMC5355282, PMC10107479 | Sharpnack 2018 **CC BY-NC-ND**; Peng 2017 **CC BY**; Chen 2023 **CC BY-NC-ND** (verified) |
| https://gdc.cancer.gov/access-data/data-access-policies | GDC open-access data use | users must not attempt to identify participants and must acknowledge the datasets (accessions, NIH repositories) in publications (verified) |
| https://rediportal.cloud.ba.infn.it/ | REDIportal terms | no licence/terms statement on the home page (**unverified**; Download/Help pages not reached) |
| https://ccsm.uth.edu/CAeditome/ | CAeditome terms | only "Copyright 2018-Present - The University of Texas Health Science Center at Houston"; "Site Policies" page not reached (**unverified; treat as all rights reserved**) |
| https://mirgenedb.org/information, https://mirgenedb.org/download | MirGeneDB terms | no licence statement on either page (**unverified**) |
| https://www.encodeproject.org/about/data-use-policy/ | ENCODE data use | HTTP 403 (**unverified**; ENCODE's long-standing policy is free use with citation, not re-checked) |
| https://gtexportal.org/home/license | GTEx terms | page content not retrievable (**unverified**) |
| PMC article pages | licence lines | blocked by a browser check; licences taken from the Europe PMC API instead |

## Assessment by resource

| Resource | What the repository contains | Assessment | Attribution / action |
|---|---|---|---|
| **GEO/SRA RNA-seq** (all cohorts incl. GSE40419, GSE87340, GSE140343, perturbation series) | Our per-site statistics and editing matrices computed from open reads; GEO/ENA run metadata (accessions, MD5) | Open-access public submissions; derived quantitative results are our own work. Low risk. | Cite each GEO series (`docs/DATA_ACCESSIONS.md`) and the original publications. The raw GEO series records with a submitter e-mail were not copied. |
| **REDIportal v3** | One boolean column (`rediportal_known`) per site; no REDIportal values (levels, sample counts) | Membership flag of a public coordinate list; minimal extraction. Terms unverified. Low risk. | Cite REDIportal (Picardi et al., NAR) ; confirm terms on the Download page before release. |
| **GTEx** (via Tan et al. 2017 Supplementary File 1 and Gabay et al. 2022) | Per-site correlation statistics across tissues (`gtex_rho_ADARB1`, `indirect_ADARB1`); no per-sample GTEx values | Open-access tier summaries; our derived statistics only. Terms unverified. Low risk. | Cite GTEx Consortium, Tan 2017, Gabay 2022. |
| **TCGA-derived open tables** (GDC PanCanAtlas, UCSC Xena GDC hub) | `adar_regulator_screen/f01_tcga_covariates.tsv`: per-tumour TCGA barcodes, age, sex, ABSOLUTE purity, composition scores; expression PCs; model statistics | Open-access tier; GDC policy requires acknowledgement and no re-identification. Per-patient age/sex with barcodes is open-tier clinical data already public, but it is the most person-level content in the repository. Moderate (policy, not licence) risk. | Acknowledge TCGA/GDC with dataset identifiers. **PI decision:** keep, or drop age/sex columns from the public copy. |
| **CAeditome** (Wu et al. 2023) | `n06_prior_overlap_per_site.tsv.gz` columns `L4_diff`, `L4_bh` (CAeditome tumour–normal difference and BH value per overlapping site); summary counts; ADAR-correlation counts | Values copied from a database whose terms are unverified (copyright notice only). **Concern.** | Remove `L4_*` columns from the public copy (keep the overlap flag and counts) or obtain permission. Cite Wu et al. 2023. |
| **Sharpnack et al. 2018** (EBioMedicine, CC BY-NC-ND) | `luad_prior_site_comparison/prior_sites/p01_luad_candidates_vs_L1.tsv` (`L1_tumour_mean`, `L1_normal_mean`, `L1_diff`, `L1_t`, `L1_bh_q`, hg19 names) and `n06_prior_overlap_per_site.tsv.gz` (`L1_diff`); summaries | ND prohibits sharing adapted material; NC conflicts with a CC BY release of the repository. Redistributing extracted per-site values (already present in the previous release candidate) is the **main redistribution concern**. | Drop the copied `L1_*` value columns from public files (keep `L1_status`/`L1_sig` flags and our own statistics) and describe the comparison by reference; or seek permission. Cite Sharpnack 2018. |
| **Peng et al. 2017** (Oncotarget, CC BY) | `L5_hypo_patients`, `L5_hyper_patients` per overlapping site | CC BY permits redistribution with attribution. Low risk. | Cite Peng 2017 with licence. |
| Chen 2023 (CC BY-NC-ND), Li 2026, Chigaev 2019, Hong 2018, Pinto 2018 | Overlap flags and counts only (`L6_gain_listed`, summaries) | No source values redistributed. Low risk. | Cite. |
| **MirGeneDB 3.0** | Predicted seed gain/loss annotation columns (base tables) | Derived annotation, no MirGeneDB sequences. Terms unverified. Low risk. | Cite Fromm et al. (MirGeneDB). |
| **ENCODE eCLIP** | Peak-overlap flags per site; enrichment statistics; file accessions | Derived overlap results; ENCODE requests citation. Low risk. | Cite ENCODE and list file accessions (`config/downloads/encode_eclip_peaks.tsv`). |
| ADAR1/ADAR2 binding supplements (GSE55361, GSE188937, GSE230844, CuCLIP 2026, Genes 2017) | `adar1_perturbation_binding/y04_binding_intervals_hg38/*.bed.gz`: lifted-over **binding intervals** from the source files | These are coordinate copies (lifted to hg38) of third-party processed files, already in the previous release candidate. GEO supplements are public, but the CuCLIP and Genes 2017 supplementary-table terms were not checked. Moderate risk. | Check those two articles' licences; if not CC BY, replace the interval files by per-site overlap flags (already in `y04_binding_per_site.tsv.gz`). |
| Gene Ontology | GO term statistics | GO is distributed under CC BY 4.0 (not re-checked). Low risk. | Cite GO Consortium with release date. |
| Maynard et al. 2020 cell table (`luad_single_cell/s06_cells*.tsv`) | Published cell-type labels with per-cell coverage | Labels from a CC BY-licensed resource are typical but not verified here. Low–moderate. | Verify, cite. |

## Added with the functional characterisation (D-063)

| Resource | What the repository contains | Assessment | Attribution / action |
|---|---|---|---|
| **Xu et al. 2020, Cell 182:245, Table S1** (Elsevier; Europe PMC record has no open licence and no PMC full text, checked in the downloaded Europe PMC core record) | The source file is **not copied**. `f02_GSE140343_scores.tsv` (full per-patient rows incl. dates of last visit and survival) is **not copied**. The workbook `d063_functional_tables.xlsx`, sheet `F_scores_GSE140343`, contains per patient: ever-smoker, stage II+, EGFR/KRAS/TP53 mutation, pathology purity/stroma/immune %, plus our scores | Publisher-licensed supplement; facts extracted for 49 patients. Redistribution of the derived per-patient variables is **unclear**. Not directly identifying, but per-patient clinical data. | **PI decision:** remove the sheet from public copies (keep aggregate results `F_results`), or confirm that redistributing the analysed variables is acceptable. Cite Xu 2020. |
| GEO GSE40419 sample characteristics | `f01_GSE40419_scores.tsv`: age, gender, smoking status, stage per patient (from the public GEO series matrix) | Public GEO metadata. Low risk. | Cite GSE40419 / Seo et al. 2012. |
| miRBase mature sequences; TargetScan 8.0 family info | `b01_mirna_catalogue.tsv`: 2,789 mature sequences and seeds, TargetScan conservation class per family | Sequence and class extraction; miRBase and TargetScan terms **unverified** (mirbase.org/about returned 404; targetscan.org blocked by bot protection). Low–moderate risk. | Cite miRBase (Kozomara et al.) and TargetScan 8.0 (McGeary et al. 2019); verify terms, or drop the `seq` column. |
| TCGA-LUAD miRNA (Xena legacy hub, open access) | median RPM per miRNA (tumour, normal) | Aggregate statistics of open-access data. Low risk. | Acknowledge TCGA/GDC and UCSC Xena. |
| ENCODE eCLIP | per-site overlap flags | as above. Low risk. | Cite ENCODE. |
| ViennaRNA 2.8.0 | invoked, not redistributed | — | Cite Lorenz et al. 2011. |

## Summary of concerns (for the PI)

1. **Sharpnack 2018 per-site values (CC BY-NC-ND)** in two files; incompatible with the proposed CC BY data licence.
2. **CAeditome per-site values** (terms unverified) in one file.
3. Lifted-over third-party **binding interval files** (CuCLIP, Genes 2017 sources unverified).
4. TCGA per-patient open clinical fields (age, sex) with barcodes — allowed under open access; decide whether needed.
5. REDIportal, GTEx, MirGeneDB, ENCODE terms not verified online (pages unreachable or silent); attribution is planned.
6. **Xu et al. 2020 per-patient clinical variables** (workbook sheet `F_scores_GSE140343`); the source table and the full
   per-patient file are excluded.
7. Sharpnack/CAeditome per-site values are also reproduced in workbook `d062_characterisation_tables.xlsx` (sheet `prior_overlap_per_site`).
8. miRBase sequences and TargetScan conservation classes in `b01_mirna_catalogue.tsv` (terms unverified).

No file was removed or altered for these reasons in this candidate: the data stay byte-identical to the analysis
outputs until the PI decides. Removing columns is a mechanical change (no statistic depends on the copied columns).

## Institutional IP

**PI item:** confirm the host institution's (Seoul National University Hospital) intellectual-property and software/data
licensing policy for code and data produced under the funding that supported this work, and obtain any approval needed
before a licence is applied or the repository is made public (also listed in `LICENSING.md`, open item 1).
