#!/usr/bin/env python3
"""Re-render the active D-069 figures (Figs 1-7, Supplementary Figs 1-13) from this repository and the deposited data root,
then compare them with results/figures_d069/ byte for byte.

  EDITING_DATA_ROOT=<deposit>/data_root python figures_d069/render_d069.py --out <empty folder>

The renderer chain (figures_d069/src/) addresses its inputs by their paths in the analysis repository. This script stages a
temporary tree in which each of those paths is a link to its byte-identical copy in this repository
(figures_d069/inputs_repository.tsv), maps the data-root files from the deposit layout to the paths the renderer reads and
checks them against figures_d069/inputs_data_root.tsv, runs
r01_render.py (D-069 mode, active figures only) and r02_fig7_schematic.py, and reports PNG checksums against
results/figures_d069/FIGURE_MANIFEST.tsv. Exit status 0 only if every active figure is identical.
Matplotlib, numpy, pandas, scipy, statsmodels and pyarrow as pinned in uv.lock; the Arial typeface must be installed.
"""
import argparse, csv, hashlib, os, shutil, subprocess, sys, tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
HERE = REPO / "figures_d069"
ACTIVE = "fig1,figs,fig4,fig5,fig6,audit,fu,rev,f4,n07,f03"          # renderer labels that produce the active figures
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--skip-data-check", action="store_true", help="do not verify data-root checksums (faster)")
a = ap.parse_args()
OUT = Path(a.out).resolve(); OUT.mkdir(parents=True, exist_ok=True)
DATA = Path(os.environ.get("EDITING_DATA_ROOT", REPO / "data")).resolve()

bad = []; links = []
for r in csv.DictReader(open(HERE / "inputs_data_root.tsv"), delimiter="\t"):
    pub = r["published_path"]       # deposit layout (renamed as in the release code), or a file shipped in this repository
    p = REPO / pub.split(":", 1)[1] if pub.startswith("repository:") else DATA / pub
    links.append((r["original_path"], p))
    if not p.is_file():
        bad.append(f"missing {p}")
    elif not a.skip_data_check and sha(p) != r["sha256"]:
        bad.append(f"checksum differs {p}")
if bad:
    sys.exit("data root incomplete (set EDITING_DATA_ROOT to the deposit's data_root folder):\n  " + "\n  ".join(bad))

T = Path(tempfile.mkdtemp(prefix="render_d069_"))
shutil.copytree(HERE / "src", T / "src")
for r in csv.DictReader(open(HERE / "inputs_repository.tsv"), delimiter="\t"):
    q = T / r["original_path"]; q.parent.mkdir(parents=True, exist_ok=True)
    os.symlink(REPO / r["release_path"], q)
for orig, p in links:                # the renderer reads the data root by its original (pre-release) paths
    q = T / "data" / orig; q.parent.mkdir(parents=True, exist_ok=True); os.symlink(p, q)
env = dict(os.environ, EDITING_DATA_ROOT=str(T / "data"), EDITING_SCRATCH=str(T / "scratch"), MPLBACKEND="Agg")
(T / "scratch").mkdir()
for cmd in ([sys.executable, str(T / "src/revision_d069_2026-12-04/r01_render.py"), "--mode", "d069", "--only", ACTIVE, "--out", str(OUT)],
            [sys.executable, str(T / "src/revision_d069_2026-12-04/r02_fig7_schematic.py"), "--out", str(OUT)]):
    subprocess.run(cmd, cwd=T, env=env, check=True, stdout=subprocess.DEVNULL)

ok = 0; rows = list(csv.DictReader(open(REPO / "results/figures_d069/FIGURE_MANIFEST.tsv"), delimiter="\t"))
for r in rows:
    p = OUT / f"{r['stem']}.png"
    same = p.is_file() and sha(p) == r["png_sha256"]
    ok += same
    print(f"{'IDENTICAL' if same else 'DIFFERENT'}\t{r['figure']}\t{r['stem']}")
print(f"{ok}/{len(rows)} active figures identical to results/figures_d069/")
shutil.rmtree(T, ignore_errors=True)
sys.exit(0 if ok == len(rows) else 1)
