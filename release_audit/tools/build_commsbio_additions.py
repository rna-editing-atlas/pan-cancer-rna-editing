#!/usr/bin/env python3
"""Adds the second-cohort validation and the robustness/characterisation analyses to the release candidate.

Run once on a worktree created from the previous release candidate. It follows the conventions of the earlier
release-candidate builders (module renaming, node-specific locations replaced by environment variables with
repository-relative defaults, byte-identical data copies, exclusion of manuscript builders, number audits, AI-use
records, run logs and stdout captures, and of any file > 50 MB), and records every copied file with SHA-256 before and
after in provenance/mapping_commsbio.tsv and every excluded file in provenance/excluded_commsbio.tsv.

All machine-specific locations are supplied as arguments, so the script itself contains none:

  build_commsbio_additions.py --src <analysis repository> --ws <release worktree> --data-root <data root>
      --scratch-root <scratch root> --analysis-home <cluster submit directory> --runtime-python <python>
      --container-root <directory holding the apptainer images>

Statistical code is never edited beyond paths, module names and comments.
"""
import argparse, hashlib, re, shutil
from pathlib import Path

ap = argparse.ArgumentParser()
for a in ("--src", "--ws", "--data-root", "--scratch-root", "--analysis-home", "--runtime-python", "--container-root"):
    ap.add_argument(a, required=True)
A = ap.parse_args()
SRC, WS = Path(A.src).resolve(), Path(A.ws).resolve()
sha = lambda b: hashlib.sha256(b).hexdigest()
E = re.escape

_base = (SRC / "src/release/build_publication_repo.py").read_text()
ns = {}
exec(_base[_base.index("RULES = ["):_base.index("FILE_PATCH = {")], {}, ns)        # base renaming rules, verbatim
BASE_RULES = ns["RULES"]

# src module -> published name; results/<dir> -> results/<name>. The follow-up module is listed first so that the
# shorter 'revision_2026-11-18' rule cannot capture it (the earlier builder applied them in the opposite order).
MOD = [
    ("revision_2026-11-18_followup", "replication_audit", "revision_2026-11-18_followup"),
    ("reassessment", "adjustment_reassessment", "reassessment_2026-11-18"),
    ("revision_2026-11-18", "reproducible_editing_revision", "revision_2026-11-18"),
    ("adar1_integration_2026-11-20", "adar1_perturbation_binding", "adar1_integration_2026-11-20"),
    ("adar2_external_2026-11-19", "adar2_perturbation_binding", "adar2_external_2026-11-19"),
    ("restructure_2026-11-20", "figure_restructuring", "restructure_2026-11-20"),
    ("luad_revision_2026-11-20", "luad_prior_site_comparison", "luad_revision_2026-11-20"),
    ("luad_robustness_2026-11-20", "luad_robustness", "luad_robustness_2026-11-20"),
    ("luad_singlecell_2026-11-20", "luad_single_cell", "luad_singlecell_2026-11-20"),
    ("final_2026-11-22", "adar_regulator_screen", "final_2026-11-22"),
    ("submission_rnabiology", "submission_checks", "submission_rnabiology_2026-11-22"),
    ("validation_gse140343_2026-11-23", "second_cohort_validation", "validation_gse140343_2026-11-23"),
    ("novelty_d062_2026-11-26", "robustness_characterisation", "novelty_d062_2026-11-26"),
]
PRJ, DR, SR, AH, PY, CR = (E(x.rstrip("/")) for x in (A.src, A.data_root, A.scratch_root, A.analysis_home, A.runtime_python, A.container_root))
ENVD = 'D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))'
RULES = [
    # documents of the two analyses -> docs/plans and provenance
    (r"docs/validation_gse140343_2026-11-23/analysis_plan_2026-11-23\.md", "docs/plans/second_cohort_validation_plan.md"),
    (r"docs/validation_gse140343_2026-11-23/amendments\.md", "docs/plans/second_cohort_validation_amendments.md"),
    (r"docs/novelty_d062_2026-11-26/analysis_plan_2026-11-26\.md", "docs/plans/robustness_characterisation_plan.md"),
    (r"docs/novelty_d062_2026-11-26/amendments\.md", "docs/plans/robustness_characterisation_amendments.md"),
    (r'DOC = ROOT / "docs/(validation_gse140343_2026-11-23|novelty_d062_2026-11-26)"', 'DOC = ROOT / "provenance"'),
    (r"docs/(validation_gse140343_2026-11-23|novelty_d062_2026-11-26)/run_ledger\.tsv", "provenance/run_ledger.tsv"),
    (r"docs/validation_gse140343_2026-11-23/gse140343_sample_verification\.tsv", "provenance/gse140343_sample_verification.tsv"),
    (r"docs/adar2_external_2026-11-19/README\.md recipe", "recipe of revision_analyses/adar2_perturbation_binding/"),
    (r"docs/manuscript/luad_revision_2026-11-20/analysis/prior_site_comparison_specification\.md", "specification in revision_analyses/luad_prior_site_comparison/p01_prior_site_comparison.py"),
    (r" \(commit [0-9a-f]{7}\)", ""), (r"\(src/sa1 at [0-9a-f]{7}\)", "(workflow/)"),
    # cluster chains: locations -> environment variables
    (rf"\bP={PRJ}\b", 'P="${REPO:-$PWD}"'),
    (rf"\bL={DR}/logs\b", 'L="${EDITING_DATA_ROOT:?set EDITING_DATA_ROOT}/logs"'),
    (rf"\bD={DR}(?=;|\s)", 'D="${EDITING_DATA_ROOT:?set EDITING_DATA_ROOT}"'),
    (rf"\bPY={PY}\b", 'PY="${PYTHON:-python}"'),
    (rf"\bSIF={CR}/rna-editing/1\.0/rna-editing\.sif", 'SIF="${EDITING_CONTAINER:?set EDITING_CONTAINER}"'),
    (rf"-B {AH},[^\s]+", '-B ${EDITING_BIND:-$PWD}'),
    (rf"cd {AH}\b(?!/)", 'cd "${SUBMIT_DIR:-.}"'),
    (r" --constraint=analysis_data", ""),
    (r"-J P\d{4}-", "-J editing-"),
    (r"\$P/src/sa1/bin/", "$P/workflow/bin/"), (r"\bsrc/sa1/bin/", "workflow/bin/"),
    (r"\$P/src/sa3/build_expression\.py", "$P/analysis/expression/build_expression.py"),
    (r"bash \$P/src/pipeline/acquire_batch\.sh", 'bash "${ACQUIRE_SCRIPT:?set ACQUIRE_SCRIPT to a FASTQ download helper (not included)}"'),
    (r"\$P/metadata/gse140343_samples\.tsv", "$P/metadata/gse140343_samples.tsv"),
    # python data root
    (rf'D = Path\("{DR}"\)', ENVD),
    (rf'SCR = Path\("{SR}/', 'SCR = Path("scratch/'),
]
for m, name, res in MOD:
    RULES.append((E(f"src/{m}") + r"\b", f"revision_analyses/{name}"))
    RULES.append((E(f"results/{res}") + r"\b", f"results/{name}"))
RULES += [
    (r"src/figures", "figures"),
    # data-root layout of the new cohort (published layout; see README 'Data root layout')
    (r"intermediate/sa1_gse140343_cohort", "intermediate/gse140343_cohort"),
    (r"intermediate/sa1_gse140343\b", "intermediate/gse140343_persample"),
    (r"intermediate/sa1_gate2\b", "intermediate/persample"),
    (r"processed/sa3/gse140343_expression", "processed/gse140343/expression"),
    (r"\$R/gse140343_expression", "$R/gse140343/expression"),
    (r"prior_sites_d062_2026-11-26", "prior_sites_2026-11-26"),
    # remaining node-specific locations
    (rf"{PRJ}/?", "./"), (rf"{DR}", "${EDITING_DATA_ROOT}"), (rf"{SR}", "${EDITING_SCRATCH:-scratch}"), (rf"{PY}", "python"),
    (r"\(Slurm, gpu-\d\d data\)", "(Slurm)"), (r"on gpu-\d\d\b", "on the compute node"), (r"\bgpu-\d\d\b", "the compute node"),
    (r"P0002_DATA_ROOT", "EDITING_DATA_ROOT"), (r"P0002_Table_S", "Table_S"),
]
RULES += BASE_RULES


def rewrite(t):
    for a, b in RULES:
        t = re.sub(a, b, t)
    return t


EXCLUDE = re.compile(r"^(build_|derive_|c01_|m01_|m02_|m03_|r_phrases|n09_ai_record|render)")
RES_EXCLUDE = re.compile(r"(^|/)(logs|preservation|b1_records)/|(\.log$|stdout[^/]*\.txt$|_stdout\.txt$)")
rows, skipped = [], []


def put_code(src_rel, dst_rel, note="code; renaming rules"):
    p = SRC / src_rel; b = p.read_bytes(); out = rewrite(b.decode())
    d = WS / dst_rel; d.parent.mkdir(parents=True, exist_ok=True); d.write_text(out)
    if p.stat().st_mode & 0o111: d.chmod(0o755)
    rows.append((src_rel, dst_rel, sha(b), sha(out.encode()), note))


def put_data(src_rel, dst_rel, note="data; byte-identical"):
    p = SRC / src_rel
    if p.stat().st_size > 50e6:
        skipped.append((src_rel, f"> 50 MB ({p.stat().st_size / 1e6:.0f} MB)")); return
    d = WS / dst_rel; d.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(p, d)
    b = p.read_bytes(); rows.append((src_rel, dst_rel, sha(b), sha(b), note))


# 1. code of the two new analyses (and the cohort / HUVEC processing chains that belong to the second-cohort study)
for m, name in (("validation_gse140343_2026-11-23", "second_cohort_validation"), ("novelty_d062_2026-11-26", "robustness_characterisation")):
    for p in sorted((SRC / "src" / m).iterdir()):
        rel = str(p.relative_to(SRC))
        if p.is_dir():
            continue
        if EXCLUDE.match(p.name):
            skipped.append((rel, "internal AI-use record / manuscript machinery (excluded by policy)")); continue
        if p.suffix not in (".py", ".sh"):
            skipped.append((rel, "non-code")); continue
        put_code(rel, f"revision_analyses/{name}/{p.name}")
put_code("src/pipeline/gse140343_cohort_chain.sh", "revision_analyses/second_cohort_validation/gse140343_cohort_chain.sh", "cluster chain; renaming rules")
put_code("src/pipeline/huvec_adar2_chain.sh", "revision_analyses/second_cohort_validation/huvec_adar2_chain.sh", "cluster chain; renaming rules")
# 2. the two ADAR2-module scripts changed by the second-cohort study (HUVEC cohort; empty-contrast guard)
for f in ("x01_matrix_qc.py", "x04_sets.py"):
    put_code(f"src/adar2_external_2026-11-19/{f}", f"revision_analyses/adar2_perturbation_binding/{f}", "code; renaming rules (updated version)")
# 3. manuscript-revision machinery of the same period: excluded (precedent)
for p in sorted((SRC / "src/revision_2026-11-23").rglob("*")):
    if p.is_file() and "__pycache__" not in str(p):
        skipped.append((str(p.relative_to(SRC)), "manuscript builder / number audit / renderer (excluded by policy)"))
# 4. result tables, figures and source data
for res, name in (("validation_gse140343_2026-11-23", "second_cohort_validation"), ("novelty_d062_2026-11-26", "robustness_characterisation")):
    for p in sorted((SRC / "results" / res).rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(SRC / "results" / res))
        if RES_EXCLUDE.search(rel):
            why = ("public GEO/SRA metadata records as downloaded (contain submitter contact details; re-downloadable)"
                   if "b1_records/" in rel else "run log or stdout capture (contains node paths; not needed to reproduce results)")
            skipped.append((str(p.relative_to(SRC)), why)); continue
        put_data(str(p.relative_to(SRC)), f"results/{name}/{rel}")
for p in sorted((SRC / "results/adar2_external_2026-11-19").glob("x0*_huvec_*")):
    put_data(str(p.relative_to(SRC)), f"results/adar2_perturbation_binding/{p.name}")
for p in sorted((SRC / "results/qc/gse140343").iterdir()):
    put_data(str(p.relative_to(SRC)), f"results/qc/gse140343/{p.name}")
# 5. sample sheets, accession manifests and the sample verification table
put_data("metadata/gse140343_samples.tsv", "metadata/gse140343_samples.tsv")
put_data("docs/validation_gse140343_2026-11-23/gse140343_sample_verification.tsv", "provenance/gse140343_sample_verification.tsv")
put_data("docs/validation_gse140343_2026-11-23/ena_runs.tsv", "results/second_cohort_validation/manifest/GSE140343_ena_runs.tsv")
put_data("docs/validation_gse140343_2026-11-23/gsm_table.tsv", "results/second_cohort_validation/manifest/GSE140343_gsm_table.tsv")
put_data("docs/validation_gse140343_2026-11-23/gse60217_huvec_sample_sheet.tsv", "results/adar2_perturbation_binding/manifest/huvec_GSE60217_sample_sheet.tsv")
# 6. dated analysis plans and amendment records
for s, d in (("docs/validation_gse140343_2026-11-23/analysis_plan_2026-11-23.md", "docs/plans/second_cohort_validation_plan.md"),
             ("docs/validation_gse140343_2026-11-23/amendments.md", "docs/plans/second_cohort_validation_amendments.md"),
             ("docs/novelty_d062_2026-11-26/analysis_plan_2026-11-26.md", "docs/plans/robustness_characterisation_plan.md"),
             ("docs/novelty_d062_2026-11-26/amendments.md", "docs/plans/robustness_characterisation_amendments.md")):
    put_code(s, d, "dated analysis plan; renaming rules")
for s, why in (("docs/validation_gse140343_2026-11-23/run_ledger.tsv", "internal run ledger (re-created in provenance/ when scripts run)"),
               ("docs/validation_gse140343_2026-11-23/resource_audit_2026-11-23.md", "internal resource/storage audit"),
               ("docs/novelty_d062_2026-11-26/run_ledger.tsv", "internal run ledger (re-created in provenance/ when scripts run)")):
    skipped.append((s, why))
for p in sorted((SRC / "docs/novelty_d062_2026-11-26").iterdir()):
    if p.name.endswith(".md") and p.name not in ("analysis_plan_2026-11-26.md", "amendments.md"):
        skipped.append((str(p.relative_to(SRC)), "internal report / proposal / readiness assessment (handoff-style; excluded by policy)"))
    elif p.is_dir():
        skipped.append((str(p.relative_to(SRC)) + "/", "AI-use records or literature working files (excluded by policy)"))

with open(WS / "provenance/mapping_commsbio.tsv", "w") as fh:
    fh.write("original\tpublished\tsha256_original\tsha256_published\ttransformation\n")
    for r in rows: fh.write("\t".join(r) + "\n")
with open(WS / "provenance/excluded_commsbio.tsv", "w") as fh:
    fh.write("original\treason\n")
    for r in skipped: fh.write("\t".join(r) + "\n")
print(f"added {len(rows)} files; excluded {len(skipped)}")
