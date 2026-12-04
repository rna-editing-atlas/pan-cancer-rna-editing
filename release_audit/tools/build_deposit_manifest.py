#!/usr/bin/env python3
"""Writes deposit/MANIFEST.tsv: derived data files proposed for a Zenodo-type deposit (nothing is copied or uploaded).

Repository files are listed by repository path. Cohort matrices are too large for the repository and stay on the data
root; they are listed by their path in the published data-root layout ($EDITING_DATA_ROOT/...), with size and SHA-256
computed from the actual files. Usage (from the repository root):

    build_deposit_manifest.py --data-root <data root> [--map <published>=<actual> ...]
"""
import argparse, hashlib, re
from pathlib import Path

ap = argparse.ArgumentParser(); ap.add_argument("--data-root", required=True)
ap.add_argument("--map", action="append", default=[], help="published-layout dir=actual dir under the data root")
A = ap.parse_args()
REPO = Path.cwd(); DR = Path(A.data_root); MAP = dict(m.split("=", 1) for m in A.map)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()


OPEN = "derived from open-access GEO/SRA reads; original work of the author (licence pending, proposed CC BY 4.0)"
NOTES = [  # (regex on path, extra source/licence note)
    (r"n06_prior_overlap_per_site", "CONTAINS third-party per-site values: Sharpnack 2018 tumour-normal differences (L1_*; CC BY-NC-ND), CAeditome differences/BH (L4_*; terms unverified), Peng 2017 patient counts (L5_*; CC BY). See release_audit/redistribution_review.md before deposit"),
    (r"n06_", "summary counts against published site lists (Sharpnack 2018, CAeditome, Peng 2017 and others); no source values"),
    (r"luad_prior_site_comparison/prior_sites/p01_luad_candidates_vs_L1", "CONTAINS Sharpnack 2018 per-site tumour/normal means and statistics (L1_*; CC BY-NC-ND); see redistribution review"),
    (r"n03_C2_site_evidence", "includes indicators derived from public perturbation/binding series (GEO) and GTEx-derived correlations (Tan 2017 supplement); GTEx open-access terms"),
    (r"d063_functional_tables\.xlsx", "CONTAINS sheet F_scores_GSE140343: per-patient clinical variables derived from Xu et al. 2020 Table S1 (Cell; publisher terms, no open licence); see redistribution review"),
    (r"d062_characterisation_tables\.xlsx", "CONTAINS sheet prior_overlap_per_site with Sharpnack 2018 (CC BY-NC-ND) and CAeditome (terms unverified) per-site values; see redistribution review"),
    (r"b01_mirna_catalogue", "lists miRBase mature sequences, TargetScan 8.0 conservation class and TCGA-LUAD median RPM per miRNA (miRBase/TargetScan terms unverified)"),
    (r"f01_GSE40419_scores", "per-patient GEO sample characteristics (age, gender, smoking, stage) of GSE40419 (public GEO)"),
    (r"rediportal|n00_candidate_sets", "includes REDIportal v3 membership flag (boolean) and dbSNP/VEP annotation; REDIportal terms unverified"),
    (r"n04_", "GO term statistics (Gene Ontology CC BY 4.0, not re-checked)"),
    (r"huvec", "GSE60217 (open GEO)"),
    (r"manifest/|gse140343_samples|sample_verification", "public GEO/ENA metadata (accessions, MD5)"),
]
rows = []


def add(path, loc, size, digest, cat, desc):
    note = next((n for r, n in NOTES if re.search(r, path)), OPEN)
    rows.append((path, loc, str(size), digest, cat, desc, note))


SEL = [
    ("results/second_cohort_validation", r"\.(tsv|tsv\.gz|xlsx|json)$", "validation table", "second independent LUAD cohort (GSE140343) validation of the frozen 591-site set"),
    ("results/robustness_characterisation", r"\.(tsv|tsv\.gz|json)$", "robustness / characterisation table", "GSE140343 technical robustness, annotation, ADAR evidence, GO, ranking, prior-site overlap"),
    ("results/qc/gse140343", r".", "QC table", "GSE140343 per-library QC and gate verdict"),
    ("results/luad_robustness/q09_d040_sentinel_fixed", r"meta_all_models_.*\.tsv\.gz$", "per-site model table", "genome-wide per-site tumour-normal models, corrected LOCO-index models (discovery / validation)"),
    ("results/tables/validation", r"\.(tsv|tsv\.gz)$", "validation table", "frozen independent validation (base analyses)"),
    ("results/luad_prior_site_comparison/prior_sites", r"\.tsv$", "prior-site comparison", "coordinate-level comparison with Sharpnack 2018"),
    ("results/functional_characterisation", r"\.(tsv|tsv\.gz|json)$", "functional characterisation table", "functional characterisation of the replicated LUAD decreases (coupling, microRNA, structure, eCLIP, candidates, clinical scores)"),
    ("results/manuscript_assets/tables", r"\.(tsv|xlsx)$", "supplementary workbook", "supplementary workbooks of the robustness/characterisation and functional analyses; set-test summary"),
]
for d, rx, cat, desc in SEL:
    for p in sorted((REPO / d).rglob("*")):
        rel = str(p.relative_to(REPO))
        if p.is_file() and re.search(rx, p.name) and "/source_data/" not in rel and not p.name.endswith("_log.json"):
            add(rel, "repository", p.stat().st_size, sha(p), cat, desc)
for p in sorted(p for p in (REPO / "results").rglob("source_data/*") if p.is_file()):
    add(str(p.relative_to(REPO)), "repository", p.stat().st_size, sha(p), "figure source data", f"per-panel source data of {p.name.split('_')[0]}")
for p in sorted((REPO / "results/adar2_perturbation_binding").glob("x0*_huvec_*")):
    add(str(p.relative_to(REPO)), "repository", p.stat().st_size, sha(p), "perturbation table", "HUVEC ADAR1/ADAR2 knockdown per-site and set-level statistics")
for p in sorted((REPO / "metadata").glob("*.tsv")):
    add(str(p.relative_to(REPO)), "repository", p.stat().st_size, sha(p), "sample sheet", "frozen sample sheet with SRA run accessions")
# cohort matrices (data root; not copied)
for pub, label in (("intermediate/discovery_cohort/matrix", "discovery (716 libraries)"), ("intermediate/validation_cohort/matrix", "validation (214 libraries)"),
                   ("intermediate/gse140343_cohort/matrix", "GSE140343 (100 libraries)")):
    act = DR / MAP.get(pub, pub)
    for f, what in (("sites.tsv", "site table (union of high-confidence A>G sites)"), ("level_wide.parquet", "per-site x library editing level (edited/total reads)"),
                    ("er_wide.parquet", "per-site x library read coverage"), ("samples.txt", "library order")):
        p = act / f
        add(f"$EDITING_DATA_ROOT/{pub}/{f}", "data root (not copied; > 50 MB or companion of one)", p.stat().st_size, sha(p),
            "per-site editing matrix", f"{label}: {what}; frozen sets (D591/R420/R172) are row subsets via results/robustness_characterisation/n00_candidate_sets.tsv.gz")
out = REPO / "deposit"; out.mkdir(exist_ok=True)
with open(out / "MANIFEST.tsv", "w") as fh:
    fh.write("path\tlocation\tsize_bytes\tsha256\tcategory\tdescription\tsource_licence_notes\n")
    for r in rows: fh.write("\t".join(r) + "\n")
print(len(rows), "files;", sum(int(r[2]) for r in rows) / 1e6, "MB")
