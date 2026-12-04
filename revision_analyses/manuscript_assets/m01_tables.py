#!/usr/bin/env python3
"""D-063: build the two new supplementary workbooks from committed result files (values copied, not recomputed).
results/manuscript_assets/tables/d062_characterisation_tables.xlsx and d063_functional_tables.xlsx, plus set-test summary TSV."""
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D62 = ROOT / "results/robustness_characterisation"; D63 = ROOT / "results/functional_characterisation"
OUT = ROOT / "results/manuscript_assets/tables"; OUT.mkdir(parents=True, exist_ok=True)


def rd(p):
    return pd.read_csv(p, sep="\t", low_memory=False)


def write(path, sheets, readme):
    with pd.ExcelWriter(path, engine="openpyxl") as w:
        pd.DataFrame({"sheet": [s for s, _, _ in sheets], "content": [c for _, _, c in sheets], "source file": [str(f.relative_to(ROOT)) if isinstance(f, Path) else f for _, f, _ in sheets]}).to_excel(w, "README", index=False)
        pd.DataFrame({"note": readme}).to_excel(w, "README", index=False, startrow=len(sheets) + 3)
        for name, f, _ in sheets:
            df = rd(f) if isinstance(f, Path) else f
            assert len(df) < 1_000_000, name
            df.to_excel(w, name[:31], index=False)


S62 = [
    ("sets", D62 / "n00_candidate_sets.tsv.gz", "591 decrease sites (and increases), membership in R420/R172 and per-cohort replication, annotation, flags"),
    ("library_covariates", D62 / "n01_library_covariates.tsv", "per-library technical covariates, both validation cohorts"),
    ("paired_differences", D62 / "n01_B2_paired_differences.tsv", "tumour - normal differences in library covariates"),
    ("fragment_length", D62 / "n01b_fragment_length.tsv", "median unspliced template length per library"),
    ("thinning", D62 / "n02_B3a_thinning_replicates.tsv", "coverage-matched (binomial thinning) replication, 20 replicates"),
    ("covariate_correlations", D62 / "n02_B3e_patient_correlations.tsv", "per-patient decrease vs library covariates"),
    ("matched_background", D62 / "n02_B3f_summary.tsv", "matched-background comparison summary"),
    ("matched_bg_patients_R420", D62 / "n02_B3f_per_patient_R420.tsv", "per patient, decreases vs matched background (R420)"),
    ("bias_uniform_shift", D62 / "n02_B3i_uniform_shift.tsv", "replication under hypothetical uniform shift"),
    ("bias_attenuation", D62 / "n02_B3i_attenuation.tsv", "replication under hypothetical attenuation"),
    ("annotation_enrichment", D62 / "n03_C1_annotation_enrichment.tsv", "region/repeat/catalogue enrichment"),
    ("recoding_R420", D62 / "n03_C1_recoding_R420.tsv", "recoding sites among R420"),
    ("adar_evidence", D62 / "n03_C2_site_evidence.tsv.gz", "per-site ADAR1/ADAR2 evidence classes"),
    ("adar_evidence_enrichment", D62 / "n03_C2_evidence_enrichment.tsv", "evidence class enrichment vs background"),
    ("GO_R420", D62 / "n04_C3_GO_R420.tsv.gz", "GO enrichment of host genes, matched editing-site universe (negative)"),
    ("GO_R172", D62 / "n04_C3_GO_R172.tsv.gz", "GO enrichment, R172 (negative)"),
    ("candidate_ranking", D62 / "n05_C4_ranked_R172_eligible.tsv", "pre-specified ranking for targeted follow-up"),
    ("panel_review", D62 / "n05_C4_D061_panel_vs_D062.tsv", "earlier targeted-panel proposal vs ranking"),
    ("prior_overlap_summary", D62 / "n06_prior_overlap_summary.tsv", "overlap with published site lists"),
    ("prior_overlap_per_site", D62 / "n06_prior_overlap_per_site.tsv.gz", "per-site overlap; published values reproduced under their source licences"),
]
write(OUT / "d062_characterisation_tables.xlsx", S62, ["D-062 results (plan docs/plans/robustness_characterisation_plan.md, amendments A1-A4).",
      "The list derived from the discovery cohort (Chen 2023) is non-independent and not interpreted.", "Effects are tumour - normal differences in logit editing level."])

# set tests flattened from logs
rows = []
def add(ws, setname, test, r, weighting="per site"):
    rows.append({"workstream": ws, "set": setname, "test": test, "weighting": weighting, "n_set_sites": r.get("n_set"), "observed": r.get("observed"),
                 "matched_mean": r.get("null_mean"), "matched_ci95_low": r.get("null_ci95", [None, None])[0], "matched_ci95_high": r.get("null_ci95", [None, None])[1], "p_two_sided": r.get("p_two_sided")})
a = json.load(open(D63 / "a01_log.json"))
for c, v in a["A_set_tests_R172_site_level"].items():
    for t, r in v.items(): add("A", "R172", f"{t} ({c})", r)
for ws, f, key in (("B", "b01_log.json", "B_set_tests"), ("C", "c01_log.json", "C_set_tests"), ("D", "d01_log.json", "D_set_tests")):
    L = json.load(open(D63 / f))[key]
    for s, v in L.items():
        for t, r in v.items():
            if isinstance(r, dict): add(ws, s, t, r)
e = json.load(open(D63 / "e00_log.json"))["A1_gene_weighted"]
for s, v in e.items():
    for t, r in v.items(): add(t.split("_")[0], s, t, r, "gene-weighted (A1)")
ST = pd.DataFrame(rows); ST.to_csv(OUT / "d063_set_tests.tsv", sep="\t", index=False)
cl = []
for f, key in (("f01_log.json", "F_results"), ("f02_log.json", "F2_results")):
    L = json.load(open(D63 / f))[key]
    for k, r in L.items():
        if isinstance(r, dict) and "beta" in r or isinstance(r, dict) and "rho" in r: cl.append({"analysis": k, **{kk: (str(vv) if isinstance(vv, list) else vv) for kk, vv in r.items()}})
        elif isinstance(r, dict):
            for k2, r2 in r.items(): cl.append({"analysis": k2, **{kk: (str(vv) if isinstance(vv, list) else vv) for kk, vv in r2.items()}})
        else: cl.append({"analysis": k, "note": r})
CL = pd.DataFrame(cl)
S63 = [
    ("sites_strata", D63 / "a00_sites.tsv.gz", "set and background sites with annotation and matching strata"),
    ("matched_R172", D63 / "a00_matched_R172.tsv.gz", "20 matched background sites per R172 site"),
    ("matched_R420", D63 / "a00_matched_R420.tsv.gz", "20 matched background sites per R420 site"),
    ("set_tests", ST, "all set tests vs matched background, per site and gene-weighted"),
    ("A_gene_R172_GSE40419", D63 / "a01_gene_R172_GSE40419.tsv", "editing-expression coupling, discovery (primary)"),
    ("A_gene_R172_GSE87340", D63 / "a01_gene_R172_GSE87340.tsv", "editing-expression coupling, validation 1"),
    ("A_gene_R172_GSE140343", D63 / "a01_gene_R172_GSE140343.tsv", "editing-expression coupling, validation 2"),
    ("A_replication_R172", D63 / "a01_replication_R172.tsv", "replication of discovery-significant genes"),
    ("A_replication_R420", D63 / "a01_replication_R420.tsv", "replication, secondary set"),
    ("B_mirna_catalogue", D63 / "b01_mirna_catalogue.tsv", "miRBase mature miRNAs, MirGeneDB support, TCGA-LUAD expression, TargetScan conservation"),
    ("B_site_mirna", D63 / "b01_site_mirna.tsv.gz", "canonical site gains/losses per eligible 3'UTR site"),
    ("B_R172_candidates", D63 / "b01_R172_candidates.tsv", "R172 sites with a predicted change (predictions only)"),
    ("C_site_structure", D63 / "c01_site_structure.tsv.gz", "ViennaRNA metrics per site and window, inverted Alu"),
    ("C_clusters", D63 / "c01_clusters.tsv", "cluster folding (unedited, fully edited, observed-level draws)"),
    ("D_per_rbp", D63 / "d01_per_rbp.tsv", "per-RBP eCLIP overlap vs matched background"),
    ("D_site_rbp", D63 / "d01_site_rbp_overlap.tsv.gz", "per-site eCLIP overlap (1 = in an IDR peak)"),
    ("F_scores_GSE40419", D63 / "f01_GSE40419_scores.tsv", "tumour hypoediting score, discovery cohort clinical annotation (GEO)"),
    ("F_scores_GSE140343", rd(D63 / "f02_GSE140343_scores.tsv")[["patient", "score", "frac_measurable", "AEI", "log10_pairs", "ever_smoker", "stage_II_plus", "EGFR_mut", "KRAS_mut", "TP53_mut", "purity", "stroma", "immune", "mean_dlogit_R172"]], "tumour hypoediting score with the analysed variables from Xu 2020 Table S1 (other clinical fields omitted)"),
    ("F_results", CL, "clinical association results"),
    ("E_candidates", D63 / "e01_integrated_candidates_R172.tsv", "integrated evidence-classed candidate table"),
]
write(OUT / "d063_functional_tables.xlsx", S63, ["D-063 results (plan docs/plans/functional_characterisation_plan.md, amendments A1-A4).",
      "Inosine approximated as G in miRNA and structure analyses. eCLIP from K562/HepG2; overlap does not show editing-dependent binding.",
      "Clinical analyses exploratory; no survival analysis."])
print("ok")
