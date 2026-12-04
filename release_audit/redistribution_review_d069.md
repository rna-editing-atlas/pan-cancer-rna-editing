# Redistribution review for the D-069 release (2026-12-04)

Supersedes the open items of `redistribution_review.md` (2026-11-26), which is kept unchanged. **Technical review, not legal
advice.** Terms were read on 2026-12-04 from the source sites, the Europe PMC REST API (`license` field) and Crossref
(`license` array). "Verified" means the decisive statement was read; "unverified" means the site states no terms or could
not be read.

## Decision rule
A value is kept in the public copy if (a) it is the author's own computation (statistics, flags, overlaps) from data whose
terms permit analysis and publication of results, or (b) it is copied from a source whose terms permit redistribution
under CC BY with attribution. Copied values from sources that are non-commercial, no-derivatives, share-alike, reserved or
not verifiable are removed. Removal is by column (or file); no statistic is recomputed and no active D-069 figure uses a
removed value (checked: none of the 103 repository inputs of `figures_d069/render_d069.py` is a redacted file).

## Resources

| Resource | Terms (as read) | Status | Content in the release | Action |
|---|---|---|---|---|
| Sharpnack et al. 2018, EBioMedicine (doi:10.1016/j.ebiom.2017.12.005) | CC BY-NC-ND (Europe PMC) | verified | per-site means, difference, t, q (`L1_*`) in 4 tables | **removed**; flags `L1_status`, `L1_sig` (our comparison) kept |
| CAeditome; Wu et al. 2023, GPB (doi:10.1016/j.gpb.2022.12.010) | site: copyright only; article CC BY-NC-ND | verified | `L4_diff`, `L4_bh` in 2 tables | **removed**; overlap flags and counts kept |
| Xu et al. 2020, Cell 182:245 (doi:10.1016/j.cell.2020.05.043), Table S1 | Elsevier open-archive user licence: no redistribution | verified | 8 per-patient clinical variables (sheet `F_scores_GSE140343`) | **removed**; our scores and aggregate results kept; source table to be obtained from the publisher |
| ADAR2 CuCLIP/PAR-CLIP clusters, Wang et al. 2026, Nat Commun (doi:10.1038/s41467-026-72350-7), Supplementary Data 5 | CC BY-NC-ND 4.0 (Europe PMC, Crossref) | verified (article level) | lifted-over cluster BED `x02_adar2_reproducible_clusters_hg38.bed` | **file removed**; per-site overlap flags (`x02_binding_per_site.tsv.gz`) and mapping counts kept |
| TRRUST v2 | CC BY-SA 4.0 (site footer) | verified | columns `trrust`, `trrust_mode`, `pmids` | **kept** (item review 2026-12-04): `trrust` is False for all 3,924 pairs, `trrust_mode` and `pmids` are empty; no TRRUST record is reproduced (an earlier draft removed the columns unnecessarily) |
| CollecTRI (Müller-Dott et al. 2023) | article CC BY; edges inherit per-source licences | verified (mixed) | `collectri` True/False per TF–target pair | **kept**: membership look-up computed here (factual flag, like the REDIportal flag); no edge attribute or source record copied |
| TargetScan 8.0 family information | site blocks automated access; no licence found | unverified | `ts_conservation` class | **removed**; derived boolean `conserved` kept |
| Chen et al. 2023, Mol Carcinog (doi:10.1002/mc.23490) | CC BY-NC-ND | verified | overlap flags only | kept (no source values) |
| Peng et al. 2017, Oncotarget | CC BY | verified | patient counts per overlapping site | kept with attribution |
| Gabay et al. 2022, Nat Commun | CC BY | verified | our correlation statistics | kept with attribution |
| Tan et al. 2017, Nature (GTEx editing) | no open licence found | unverified | our correlation statistics only; source file not included | kept (own statistics); source file not redistributed |
| GTEx Portal | terms page not readable | unverified | none copied | cite GTEx (phs000424) |
| REDIportal v3 | site states none; articles CC BY | partly verified | boolean membership flag | kept (minimal, factual); cite |
| MirGeneDB 3.0 | site states none; article CC BY-NC | partly verified | our predicted seed gain/loss calls | kept (derived annotation); cite |
| miRBase | "in the public domain … You may freely modify, redistribute" | verified | mature sequences (`seq`) | kept; cite |
| ENCODE (eCLIP, encRegTfbsClustered) | "freely download, analyze and publish results … without restrictions" | verified | overlap flags; cluster records at promoters | kept; cite with accessions |
| JASPAR 2024 | CC BY 4.0 | verified | motif hits and scores | kept with attribution |
| Gene Ontology | CC BY 4.0 | verified | term statistics | kept with attribution |
| Lambert et al. 2018 human TF list | article: Elsevier user licence | verified (article) | gene identifiers (facts) only | kept; cite |
| Maynard et al. 2020, Cell (Table S1) | CC BY 4.0 (published version) | verified | published cell-type labels from Table S1 | kept with attribution |
| NCBI GEO/SRA (all series) | "NCBI itself places no restrictions … some submitters … may claim … rights" | verified | our statistics; run metadata (accessions, MD5); ADAR1 binding intervals lifted from GEO supplements (GSE55361, GSE230844, GSE188937) | kept; cite each accession. **Residual caveat:** the lifted ADAR1 interval files are coordinate copies of submitter-processed files; NCBI does not grant rights on behalf of submitters (PI may prefer flags only) |
| TCGA/GDC open access; UCSC Xena | GDC: adhere to NIH GDS policy, no re-identification, acknowledge datasets | verified | per-tumour barcode, age, sex, purity (open tier) | kept; acknowledgement in THIRD_PARTY_NOTICES; PI may drop age/sex |

Also reviewed item by item (2026-12-04, D-071): Chan et al. 2023 Table S1 (six recoding-site coordinates; factual
identifiers with our flags, kept); Han et al. 2015 Table S3 (three control-site descriptors, kept); GSE40419 smoking and stage
(from GEO sample records, kept); per-site L5/L6 flags and Peng 2017 patient counts (kept); summary sheets comparing this
study with L1 (our counts and agreement statistics, kept). A printed table preview in the README sheet of
`d063_functional_tables.xlsx` (= Supplementary Data 17) contained Xu 2020 values; the README cells were corrected (no data
value changed).

Not established: GTEx and TargetScan terms (pages unreadable), REDIportal/MirGeneDB data licences (sites silent),
CollecTRI per-source licences (only our membership flag is present), the CuCLIP Supplementary Data 5 file itself
(article-level licence used).

## Manuscript supplementary tables (journal package) — applied in D-071
The same removals were applied to the journal Supplementary Data in a new manuscript version (D-071; D-069 unchanged):
Supplementary Data 7 (`prior_overlap_per_site`: `L1_diff`, `L4_diff`, `L4_bh`; README description), 8
(`LUAD_candidates_sites`: Sharpnack `L1_*` values; README note) and 17 (`B_mirna_catalogue`: `ts_conservation`;
`F_scores_GSE140343`: Xu 2020 variables; README cells). Supplementary Data 20 is unchanged (no third-party record).
All statistics computed in the study, site identifiers, flags and citations are unchanged.
