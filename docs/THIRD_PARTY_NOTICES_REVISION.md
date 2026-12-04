# Third-party resources used by the post-freeze analyses (revision_analyses/)

Status: **licence terms not yet verified for redistribution**. The author must confirm them before any public release. The
base repository's THIRD_PARTY_NOTICES.md covers the frozen analyses. No raw third-party file is redistributed here; the
table below lists what derived content the result tables contain.

| Resource | Used for | Derived content included in results/ |
|---|---|---|
| TCGA lung adenocarcinoma, via the UCSC Xena GDC hub (open-access tier) | TF discovery | Per-tumour covariates (TCGA barcode, age, sex, ABSOLUTE purity, composition scores) in `adar_regulator_screen/f01_tcga_covariates.tsv`; expression principal components; model statistics |
| CollecTRI; TRRUST v2 | Curated TF–target edges; regulon activity | Edges to ADAR, ADARB1 and ADARB2 and per-TF evidence flags; regulon activity scores per tumour |
| ENCODE TF ChIP-seq clusters (UCSC encRegTfbsClustered) | Promoter binding | Cluster records overlapping the ADAR-gene promoter windows (`f04_R2_encode_clusters_at_targets.tsv`) |
| JASPAR 2024 CORE vertebrates | Motif scan | Motif hit coordinates and scores in the promoter windows |
| Lambert et al. 2018 human TF list | TF universe | Gene identifiers only |
| GTEx (open-access summaries) | Cross-tissue ADARB1 tracking | Per-site correlation statistics |
| Maynard et al. 2020 Smart-seq2 (PRJNA591860) | Cell-type editing | Cell table with published cell-type labels and per-cell coverage (`luad_single_cell/s06_cells*.tsv`) |
| GEO GSE308103, GSE131907 | Cell-type expression and composition | Pseudobulk summaries per sample and cell type |
| Public ADAR1/ADAR2 perturbation and binding series (accessions in the module headers) | Perturbation and binding evidence | Site-level statistics |

## Added for the second-cohort validation and robustness/characterisation modules

| Resource | Used for | Derived content included in results/ |
|---|---|---|
| GEO GSE140343 / SRA SRP229747 (LUAD tumour and adjacent normal, 49 pairs) | Second independent validation cohort | Per-site statistics; per-library QC metrics; GEO/ENA run metadata (`second_cohort_validation/manifest/`) |
| GEO GSE60217 (HUVEC ADAR1/ADAR2 knockdown) | Endothelial ADAR2 perturbation | Per-site statistics and set-level tests (`adar2_perturbation_binding/x0*_huvec_*`) |
| Gene Ontology (go-basic.obo, goa_human.gaf; CC BY 4.0 per geneontology.org, not re-checked here) | GO enrichment | Term-level enrichment statistics only |
| Sharpnack et al. 2018 (EBioMedicine, CC BY-NC-ND), Peng et al. 2017 (Oncotarget, CC BY), Chen et al. 2023 (Mol Carcinog, CC BY-NC-ND), CAeditome (Wu et al. 2023), Li et al. 2026, Chigaev et al. 2019, Hong et al. 2018, Pinto et al. 2018 | Prior-site overlap | Per-site overlap flags and direction labels against our sites; no source table is redistributed |
| UCSC liftOver chain hg19ToHg38 | Coordinate conversion | None |

See `release_audit/redistribution_review.md` for the redistribution assessment.

## Added for the functional characterisation (`functional_characterisation`, `manuscript_assets`)

| Resource | Used for | Derived content included in results/ |
|---|---|---|
| miRBase mature sequences; MirGeneDB 3.0 | microRNA seed catalogue | `b01_mirna_catalogue.tsv` lists mature sequences (from miRBase) and seeds per miRNA |
| TargetScan 8.0 family information | conservation class | per-family conservation class in `b01_mirna_catalogue.tsv` |
| TCGA-LUAD miRNA expression (Xena legacy hub, open access) | expressed-miRNA filter | median RPM in tumour and normal per miRNA |
| ENCODE eCLIP | RBP overlap | per-site overlap flags; per-RBP enrichment |
| ViennaRNA 2.8.0 (software, invoked) | RNA structure | folding metrics per site |
| Xu et al. 2020 Table S1 (Cell; publisher terms) | GSE140343 clinical associations | analysed variables only (ever-smoker, stage II+, EGFR/KRAS/TP53, purity/stroma/immune %) per patient in workbook sheet `F_scores_GSE140343`; the source table and the full per-patient rows are not included |
| GEO GSE40419 / GSE87340 sample characteristics | clinical associations | GSE40419: age, gender, smoking status, stage per patient (`f01_GSE40419_scores.tsv`); GSE87340: scores only |
