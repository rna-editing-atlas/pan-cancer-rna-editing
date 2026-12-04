#!/usr/bin/env python3
"""Removes node-specific paths, host names and the internal project code from text cells of two inherited workbooks
(documentation sheets only: README, specification, dataset manifest, run ledger). Numeric cells are untouched.
Appends one row per changed workbook to provenance/mapping_commsbio.tsv.

Usage (from the repository root): sanitize_workbooks.py --data-root <data root> --runtime-python <python>
"""
import argparse, hashlib, re
from pathlib import Path
import openpyxl

ap = argparse.ArgumentParser(); ap.add_argument("--data-root", required=True); ap.add_argument("--runtime-python", required=True)
A = ap.parse_args()
SUBS = [(re.escape(A.runtime_python), "the project Python environment (uv.lock)"),
        (re.escape(A.data_root.rstrip("/")) + "/?", "$EDITING_DATA_ROOT/"),
        (r"\(P\d{4}, ", "(pan-cancer RNA editing, "), (r"# P\d{4} ", "# "), (r"\bgpu-\d\d\b", "the compute node")]
FILES = ["results/luad_single_cell/tables/luad_singlecell_tables.xlsx", "results/figure_restructuring/tables/adar1_evidence_corrected.xlsx"]
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
rows = []
for f in FILES:
    before = sha(f); wb = openpyxl.load_workbook(f); n = 0
    for ws in wb:
        for row in ws.iter_rows():
            for c in row:
                if isinstance(c.value, str):
                    v = c.value
                    for a, b in SUBS: v = re.sub(a, b, v)
                    if v != c.value: c.value = v; n += 1
    if n:
        wb.save(f); rows.append((f, f, before, sha(f), f"data; {n} documentation text cells sanitised (node paths / host / project code); values unchanged"))
with open("provenance/mapping_commsbio.tsv", "a") as fh:
    for r in rows: fh.write("\t".join(r) + "\n")
for r in rows: print(r[0], r[4])
