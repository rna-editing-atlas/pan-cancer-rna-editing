#!/usr/bin/env python3
"""Stages the proposed D-069 data deposit (nothing is uploaded).

  stage_deposit_d069.py --ws <release worktree> --data-root <node data root> --out <empty staging folder>

Contents of <out>:
  data_root/<published path>   the data-root files needed by the release code: the cohort matrices listed in
                               deposit/MANIFEST.tsv (discovery, validation, GSE140343) and every data-root input of the
                               D-069 figure renderer (figures_d069/inputs_data_root.tsv), in the published (renamed) layout
  data_root.tar.gz             the same tree as one deterministic archive (sorted, fixed mtime/owner, gzip -n)
  DATA_MANIFEST.tsv            published path, original path, size, SHA-256 (verified after staging)
Files are hard-linked when possible, else copied; every checksum is verified against the original.
"""
import argparse, csv, gzip, hashlib, os, shutil, tarfile
from pathlib import Path

ap = argparse.ArgumentParser()
for x in ("--ws", "--data-root", "--out"):
    ap.add_argument(x, required=True)
A = ap.parse_args()
WS, DR, OUT = Path(A.ws).resolve(), Path(A.data_root).resolve(), Path(A.out).resolve()
assert not OUT.exists() or not any(OUT.iterdir()), "staging folder must be empty"
(OUT / "data_root").mkdir(parents=True, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


COHORT = {"intermediate/discovery_cohort/": "intermediate/sa1_gate3_cohort/",     # published -> original cohort folders
          "intermediate/validation_cohort/": "intermediate/sa1_gate3b_cohort/",
          "intermediate/gse140343_cohort/": "intermediate/sa1_gse140343_cohort/"}
items = {}
for r in csv.DictReader(open(WS / "deposit/MANIFEST.tsv"), delimiter="\t"):
    if r["location"] == "repository":
        continue
    pub = r["path"].replace("$EDITING_DATA_ROOT/", "")
    orig = next(pub.replace(k, v) for k, v in COHORT.items() if pub.startswith(k))
    items[pub] = (orig, r["sha256"])
for r in csv.DictReader(open(WS / "figures_d069/inputs_data_root.tsv"), delimiter="\t"):
    if not r["published_path"].startswith("repository:"):
        items.setdefault(r["published_path"], (r["original_path"], r["sha256"]))

rows = []
for pub, (orig, expect) in sorted(items.items()):
    src, dst = DR / orig, OUT / "data_root" / pub
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copyfile(src, dst)
    s = sha(dst)
    assert s == expect, (pub, "checksum differs from the manifest")
    rows.append((pub, orig, dst.stat().st_size, s))

with open(OUT / "DATA_MANIFEST.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["published_path", "original_path", "size_bytes", "sha256"])
    w.writerows(rows)


def norm(ti):
    ti.uid = ti.gid = 0; ti.uname = ti.gname = ""; ti.mtime = 1764806400   # 2025-12-04 00:00 UTC, fixed
    ti.mode = 0o755 if ti.isdir() else 0o644
    return ti


with open(OUT / "data_root.tar.gz", "wb") as raw:
    with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as gz:
        with tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tar:
            paths = sorted({p for pub, *_ in rows for p in [Path("data_root") / pub] + list((Path("data_root") / pub).parents)[:-1]})
            for p in paths:
                tar.add(OUT / p, arcname=str(p), recursive=False, filter=norm)
print(len(rows), "files,", sum(r[2] for r in rows) / 1e9, "GB; archive", (OUT / "data_root.tar.gz").stat().st_size / 1e9, "GB")
