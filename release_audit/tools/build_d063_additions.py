#!/usr/bin/env python3
"""Adds the functional analysis (decision record D-063) and the manuscript Figure 1 / supplementary-workbook scripts.

Uses the renaming rules of build_commsbio_additions.py (read from that file, not duplicated), plus rules for the two new
modules and for the optional ViennaRNA site directory. Appends to provenance/mapping_commsbio.tsv and
provenance/excluded_commsbio.tsv. Machine-specific locations are arguments:

  build_d063_additions.py --src <analysis repository> --ws <release worktree> --data-root <data root>
      --scratch-root <scratch root> --analysis-home <cluster submit directory> --runtime-python <python>
      --container-root <apptainer image directory> --viennarna-site <ViennaRNA site directory>
"""
import argparse, hashlib, re, shutil
from pathlib import Path

ap = argparse.ArgumentParser()
for a in ("--src", "--ws", "--data-root", "--scratch-root", "--analysis-home", "--runtime-python", "--container-root", "--viennarna-site"):
    ap.add_argument(a, required=True)
A = ap.parse_args()
SRC, WS = Path(A.src).resolve(), Path(A.ws).resolve()
sha = lambda b: hashlib.sha256(b).hexdigest()
E = re.escape

# rules of the first builder, verbatim (module table, location rules, base renaming rules)
_b = (Path(__file__).parent / "build_commsbio_additions.py").read_text()
ns = {"A": A, "SRC": SRC, "WS": WS, "E": E, "re": re, "Path": Path}
exec(_b[_b.index("_base = "):_b.index("\ndef rewrite")], ns)
VSITE = 'sys.path[:0] = [p for p in [__import__("os").environ.get("VIENNARNA_SITE")] if p]   # optional site dir of the ViennaRNA 2.8.0 Python bindings'
NEW = [
    (rf'sys\.path\.insert\(0, "{E(A.viennarna_site.rstrip("/"))}"\)', VSITE),
    (r"docs/functional_d063_2026-11-26/analysis_plan_2026-11-26\.md", "docs/plans/functional_characterisation_plan.md"),
    (r"docs/functional_d063_2026-11-26/amendments\.md", "docs/plans/functional_characterisation_amendments.md"),
    (r'DOC = ROOT / "docs/functional_d063_2026-11-26"', 'DOC = ROOT / "provenance"'),
    (r"docs/novelty_d062_2026-11-26/analysis_plan_2026-11-26\.md", "docs/plans/robustness_characterisation_plan.md"),
    (rf"installed as a runtime under `{E(str(Path(A.runtime_python).parents[2]))}/`", "installed as a separate runtime (`VIENNARNA_SITE`)"),
    (r"\n- cpu-\d\d is not used\.", ""),
    (r"src/functional_d063_2026-11-26\b", "revision_analyses/functional_characterisation"),
    (r"results/functional_d063_2026-11-26\b", "results/functional_characterisation"),
    (r"src/manuscript_d063\b", "revision_analyses/manuscript_assets"),
    (r"results/manuscript_d063\b", "results/manuscript_assets"),
    (r'Path\(__file__\)\.resolve\(\)\.parents\[1\] / "figures"', 'Path(__file__).resolve().parents[2] / "figures"'),
    # inputs that lived under the repository's 'data' link or its internal metadata folder -> the data root
    (r'd\.ROOT / "data/external/', 'd.v.D / "external/'),
    (r'd\.ROOT / "metadata/tier2_cohorts/geo/', 'd.v.D / "external/geo/'),
    (r"src/figures/fig1_design_qc\.py \(unchanged\) by revision_analyses/manuscript_assets/derive_fig1\.py", "figures/figure1_design_quality.py"),
]
RULES = NEW + ns["RULES"]


def rewrite(t):
    for a, b in RULES:
        t = re.sub(a, b, t)
    return t


rows, skipped = [], []


def put_code(s, d, note="code; renaming rules"):
    b = (SRC / s).read_bytes(); out = rewrite(b.decode()); p = WS / d; p.parent.mkdir(parents=True, exist_ok=True); p.write_text(out)
    rows.append((s, d, sha(b), sha(out.encode()), note))


def put_data(s, d):
    p = SRC / s
    if p.stat().st_size > 50e6: skipped.append((s, f"> 50 MB")); return
    q = WS / d; q.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(p, q); b = p.read_bytes()
    rows.append((s, d, sha(b), sha(b), "data; byte-identical"))


CODE = {"src/functional_d063_2026-11-26": ("functional_characterisation", ["dlib.py", "a00_sites.py", "a01_editing_expression.py", "b01_mirna.py",
        "c01_structure.py", "c01b_tests_clusters.py", "d01_eclip.py", "e00_gene_weighted.py", "e01_candidates.py", "f01_clinical.py",
        "f02_clinical_gse140343.py", "f03_figure.py"]),
        "src/manuscript_d063": ("manuscript_assets", ["fig1_design_d063.py", "m01_tables.py"])}
for src, (name, keep) in CODE.items():
    for p in sorted((SRC / src).iterdir()):
        rel = str(p.relative_to(SRC))
        if p.is_dir(): continue
        if p.name in keep: put_code(rel, f"revision_analyses/{name}/{p.name}")
        elif p.name.startswith(("g01_", "g02_", "derive_ai")): skipped.append((rel, "internal AI-use record (excluded by policy)"))
        else: skipped.append((rel, "manuscript builder / text assembly / renderer (excluded by policy)"))
for res, name in (("results/functional_d063_2026-11-26", "functional_characterisation"),):
    for p in sorted((SRC / res).rglob("*")):
        if not p.is_file(): continue
        rel = str(p.relative_to(SRC / res))
        if rel.endswith("_stdout.txt"):
            skipped.append((str(p.relative_to(SRC)), "stdout capture (not needed to reproduce results)")); continue
        if p.name == "f02_GSE140343_scores.tsv":
            skipped.append((str(p.relative_to(SRC)), "contains the full per-patient clinical rows of Xu et al. 2020 Table S1 (Cell; no open licence), incl. dates and survival; "
                            "only the analysed variables are shipped (sheet F_scores_GSE140343 of results/manuscript_assets/tables/d063_functional_tables.xlsx)")); continue
        put_data(str(p.relative_to(SRC)), f"results/{name}/{rel}")
for sub in ("tables", "figures"):
    for p in sorted((SRC / "results/manuscript_d063" / sub).rglob("*")):
        if p.is_file(): put_data(str(p.relative_to(SRC)), f"results/manuscript_assets/{p.relative_to(SRC / 'results/manuscript_d063')}")
for s, d in (("docs/functional_d063_2026-11-26/analysis_plan_2026-11-26.md", "docs/plans/functional_characterisation_plan.md"),
             ("docs/functional_d063_2026-11-26/amendments.md", "docs/plans/functional_characterisation_amendments.md")):
    put_code(s, d, "dated analysis plan; renaming rules")
skipped += [("docs/functional_d063_2026-11-26/run_ledger.tsv", "internal run ledger (re-created in provenance/ when scripts run)"),
            ("docs/functional_d063_2026-11-26/ai_use/", "AI-use records (excluded by policy)")]
with open(WS / "provenance/mapping_commsbio.tsv", "a") as fh:
    for r in rows: fh.write("\t".join(r) + "\n")
with open(WS / "provenance/excluded_commsbio.tsv", "a") as fh:
    for r in skipped: fh.write("\t".join(r) + "\n")
print(f"added {len(rows)} files; excluded {len(skipped)}")
