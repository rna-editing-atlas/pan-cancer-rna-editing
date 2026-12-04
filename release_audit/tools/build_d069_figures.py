#!/usr/bin/env python3
"""Adds the D-069 figure set (Figs 1-7, Supplementary Figs 1-13) and its renderer to the release candidate.

Run on the release-candidate-d069 worktree. All machine-specific locations are arguments; this file contains none.

  build_d069_figures.py --src <analysis repository> --ws <release worktree> --data-root <node data root>
      --scratch-root <node scratch root> --trace <repository-input trace .json> [--trace ...]
      --data-trace <data-root input trace .json>

What it writes (and records with SHA-256):
  figures_d069/src/<original path>       the renderer chain and the figure scripts it executes, byte-identical except for the
                                         two node locations (data root -> $EDITING_DATA_ROOT, scratch -> $EDITING_SCRATCH)
  figures_d069/inputs_repository.tsv     every repository file the renderer reads -> its byte-identical copy in this release
  figures_d069/inputs_data_root.tsv      every data-root file the renderer reads (deposited with the data, not in Git)
  results/figures_d069/                  the D-069 figures (PDF, PNG, SVG), per-panel source tables, FIGURE_MANIFEST.tsv,
                                         Source_Data_D069.xlsx and its manifest
  provenance/mapping_d069.tsv            original -> published path with SHA-256 before/after and the transformation
Statistical and plotting code is not edited.
"""
import argparse, csv, hashlib, json, os, shutil
from pathlib import Path

ap = argparse.ArgumentParser()
for a in ("--src", "--ws", "--data-root", "--scratch-root", "--data-trace"):
    ap.add_argument(a, required=True)
ap.add_argument("--trace", action="append", required=True)
A = ap.parse_args()
SRC, WS = Path(A.src).resolve(), Path(A.ws).resolve()
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

# ------------------------------------------------------------------ 1. renderer chain and the scripts it executes
SCRIPTS = [
    "src/revision_d069_2026-12-04/r01_render.py", "src/revision_d069_2026-12-04/r02_fig7_schematic.py",
    "src/figures_d068_2026-12-02/g01_render.py", "src/integration_d067_2026-11-30/i03_figure_fixes.py",
    "src/figures_d065_2026-11-26/fx01_layout_fixes.py",
    "src/figures/figstyle.py", "src/figures/fig4_replication.py", "src/figures/figS_supplementary.py",
    "src/figures/fig7_network_negative.py",                  # loaded by the harness; its figure is not requested
    "src/functional_d063_2026-11-26/f03_figure.py", "src/luad_robustness_2026-11-20/q06_figures.py",
    "src/luad_robustness_2026-11-20/qlib.py", "src/luad_singlecell_2026-11-20/s09_figures.py",
    "src/manuscript_d063/fig1_design_d063.py", "src/novelty_d062_2026-11-26/n07_figure_robustness.py",
    "src/restructure_2026-11-20/r01_figures.py", "src/revision_2026-11-18/f01_figures.py",
    "src/revision_2026-11-18_followup/f01_figures_fu.py", "src/revision_2026-11-18_followup/fu_lib.py",
    "src/submission_rnabiology/s03_figures.py", "src/validation_gse140343_2026-11-23/v02_figure.py",
]
DR = f'Path("{A.data_root}")'
SUBS = [
    (DR, 'Path(__import__("os").environ.get("EDITING_DATA_ROOT", "data"))', "data root -> $EDITING_DATA_ROOT"),
    (f'Path("{SRC}")', 'Path(__file__).resolve().parents[2]', "repository root -> location of this file"),
    ('"""' + "P000" + '2 figure style', '"""Figure style', "internal project code removed from a docstring"),
    (f'dir="{A.scratch_root}"', 'dir=__import__("os").environ.get("EDITING_SCRATCH") or None', "scratch -> $EDITING_SCRATCH"),
]
rows = []
FD = WS / "figures_d069"
if (FD / "src").exists():                  # the driver render_d069.py and README.md in figures_d069/ are kept
    shutil.rmtree(FD / "src")
for rel in SCRIPTS:
    t = (SRC / rel).read_text()
    done = []
    for x, y, lab in SUBS:
        n = t.count(x)
        if n:
            t = t.replace(x, y); done.append(f"{lab} ({n})")
    for bad in (A.data_root, A.scratch_root, str(SRC)):
        assert bad not in t, (rel, "node location left")
    out = FD / rel
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(t)
    rows.append((rel, f"figures_d069/{rel}", sha(SRC / rel), sha(out), "code; " + ("; ".join(done) if done else "byte-identical")))

# ------------------------------------------------------------------ 2. repository inputs -> byte-identical release copies
idx = {}
for p in sorted(WS.rglob("*")):
    if p.is_file() and ".git" not in p.parts and "figures_d069" not in p.parts:
        idx.setdefault(sha(p), []).append(str(p.relative_to(WS)))
traced = sorted({x for t in A.trace for x in json.load(open(t)) if not x.startswith("src/")})
with open(FD / "inputs_repository.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["original_path", "release_path", "sha256"])
    for x in traced:
        s = sha(SRC / x)
        assert s in idx, f"input not in release: {x}"
        cand = idx[s]
        best = next((c for c in cand if Path(c).name == Path(x).name), cand[0])
        w.writerow([x, best, s])

# ------------------------------------------------------------------ 3. data-root inputs (deposited, not in Git)
import re
_base = (SRC / "src/release/build_publication_repo.py").read_text(); _ns = {}
exec(_base[_base.index("RULES = ["):_base.index("FILE_PATCH = {")], {"re": re}, _ns)   # base renaming rules, verbatim
def published(x):                       # original data-root path -> published layout (as used by the release code)
    q = f'DATA / "{x}"'
    for pat, rep in _ns["RULES"]:
        q = re.sub(pat, rep, q)
    m = re.fullmatch(r'(DATA|REPO) / "(.+)"', q)
    return ("repository:" if m.group(1) == "REPO" else "") + m.group(2)
dtr = json.load(open(A.data_trace))
with open(FD / "inputs_data_root.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["original_path", "published_path", "size_bytes", "sha256"])
    for x in sorted(dtr):
        p = Path(A.data_root) / x; s = sha(p); pub = published(x)
        if pub.startswith("repository:"):
            assert sha(WS / pub.split(":", 1)[1]) == s, (x, "repository copy differs")
        w.writerow([x, pub, p.stat().st_size, s])

# ------------------------------------------------------------------ 4. rendered D-069 figures, source tables, Source Data
FIGS = SRC / "results/figures_d069_2026-12-04"
OUTF = WS / "results/figures_d069"
if OUTF.exists():
    shutil.rmtree(OUTF)
(OUTF / "source_data").mkdir(parents=True)
for p in sorted(FIGS.iterdir()):
    if p.suffix in (".pdf", ".png", ".svg"):
        shutil.copyfile(p, OUTF / p.name)
        rows.append((str(p.relative_to(SRC)), f"results/figures_d069/{p.name}", sha(p), sha(OUTF / p.name), "figure; byte-identical"))
for p in sorted((FIGS / "source_data").iterdir()):
    shutil.copyfile(p, OUTF / "source_data" / p.name)
    rows.append((str(p.relative_to(SRC)), f"results/figures_d069/source_data/{p.name}", sha(p), sha(OUTF / "source_data" / p.name), "source table; byte-identical"))
num = json.load(open(SRC / "docs/manuscript/master_d069_2026-12-04/numbering_d069.json"))
SD = SRC / "docs/manuscript/master_d069_2026-12-04/source_data"
for name, new in (("P0002_Source_Data_d069.xlsx", "Source_Data_D069.xlsx"), ("source_data_manifest_d069.tsv", "SOURCE_DATA_MANIFEST.tsv")):
    shutil.copyfile(SD / name, OUTF / new)
    rows.append((str((SD / name).relative_to(SRC)), f"results/figures_d069/{new}", sha(SD / name), sha(OUTF / new), "source data; byte-identical (renamed)"))
import openpyxl                                              # documentation cell: internal project code removed
_wb = openpyxl.load_workbook(OUTF / "Source_Data_D069.xlsx"); _ws = _wb.worksheets[0]
assert _ws["A1"].value == "P000" + "2 Source Data (D-069)", _ws["A1"].value
_ws["A1"] = "Source Data (D-069)"; _wb.save(OUTF / "Source_Data_D069.xlsx")
rows[-2] = rows[-2][:3] + (sha(OUTF / "Source_Data_D069.xlsx"), "source data; renamed; title cell A1 of the first sheet without the internal project code (values unchanged)")
RSD = SRC / "results/source_data_d069_2026-12-04"          # per-panel tables assembled into the workbook
(OUTF / "source_data_workbook_tables").mkdir()
for p in sorted(RSD.rglob("*")):
    if p.is_file():
        q = OUTF / "source_data_workbook_tables" / p.relative_to(RSD); q.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, q)
        rows.append((str(p.relative_to(SRC)), str(q.relative_to(WS)), sha(p), sha(q), "source table; byte-identical"))
json.dump(num, open(OUTF / "numbering_d069.json", "w"), indent=1)   # D-069 numbering (figure stems, table keys, reference order)
with open(OUTF / "FIGURE_MANIFEST.tsv", "w", newline="") as h:      # D-069 number -> file stem -> checksums
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["figure", "stem", "png_sha256", "pdf_sha256"])
    for i, stem in enumerate(num["main_figures"], 1):
        w.writerow([f"Fig. {i}", stem, sha(OUTF / f"{stem}.png"), sha(OUTF / f"{stem}.pdf")])
    for f in num["supplementary_figures"]:
        w.writerow([f"Supplementary Fig. {f['number'][1:]}", f["source_file"], sha(OUTF / f"{f['source_file']}.png"), sha(OUTF / f"{f['source_file']}.pdf")])

with open(WS / "provenance/mapping_d069.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["original", "published", "sha256_original", "sha256_published", "transformation"])
    w.writerows(rows)
print(len(rows), "files recorded;", len(traced), "repository inputs;", len(dtr), "data-root inputs")
