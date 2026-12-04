#!/usr/bin/env python3
"""Removes third-party content whose redistribution rights are not established from the public D-069 release copy.

  redact_d069.py --ws <release worktree>

Decisions follow release_audit/redistribution_review_d069.md (licences checked 2026-12-04). Every table in the release is
scanned for the listed column names (TSV/CSV, gzip, and every worksheet of every workbook, header within the first ten
rows); matching columns are removed, all other cells are unchanged (checked: remaining columns value-identical, row counts
unchanged). Listed files are removed. Each change is written to provenance/redactions_d069.tsv with SHA-256 before/after.
No statistic in the release is recomputed; the removed values are inputs taken from the cited sources.
"""
import argparse, csv, gzip, hashlib, io
from pathlib import Path
import openpyxl
import pandas as pd

DROP = {   # column -> (source, licence, reason)
    **{c: ("Sharpnack et al. 2018, EBioMedicine (doi:10.1016/j.ebiom.2017.12.005)", "CC BY-NC-ND 4.0",
           "copied per-site value; ND/NC terms do not permit redistribution under CC BY")
       for c in ("L1_tumour_mean", "L1_normal_mean", "L1_diff", "L1_t", "L1_bh_q")},
    **{c: ("CAeditome; Wu et al. 2023, Genomics Proteomics Bioinformatics (doi:10.1016/j.gpb.2022.12.010)",
           "database: copyright, no licence; article CC BY-NC-ND 4.0", "copied per-site value")
       for c in ("L4_diff", "L4_bh")},
    **{c: ("Xu et al. 2020, Cell 182:245 (doi:10.1016/j.cell.2020.05.043), Table S1",
           "Elsevier open-archive user licence (no redistribution)", "per-patient clinical variable taken from the publisher supplement")
       for c in ("ever_smoker", "stage_II_plus", "EGFR_mut", "KRAS_mut", "TP53_mut", "purity", "stroma", "immune")},
    # TRRUST/CollecTRI columns are NOT redacted (item review 2026-12-04): `trrust` is False for every pair and
    # `trrust_mode`/`pmids` are empty (no TRRUST record is present); `collectri` is the author's membership look-up
    # (True/False per TF-target pair), a factual overlap flag like the REDIportal flag. See redistribution_review_d069.md.
    "ts_conservation": ("TargetScan 8.0 family information (McGeary et al. 2019)", "terms not verifiable",
                        "copied conservation class (the derived boolean 'conserved' is kept)"),
}
ONLY_IN = {   # columns with generic names are dropped only in these files/sheets (Xu 2020 variables)
    "purity": {"F_scores_GSE140343"}, "stroma": {"F_scores_GSE140343"}, "immune": {"F_scores_GSE140343"},
    "ever_smoker": {"F_scores_GSE140343"}, "stage_II_plus": {"F_scores_GSE140343"},
    "EGFR_mut": {"F_scores_GSE140343"}, "KRAS_mut": {"F_scores_GSE140343"}, "TP53_mut": {"F_scores_GSE140343"},
}
NOTE_XU = ("Third-party values not reproduced (2026-12-04): the Xu et al. 2020 Table S1 clinical variables used in the GSE140343 "
           "analysis (sheet F_scores_GSE140343) and the TargetScan family conservation classes (sheet B_mirna_catalogue; the derived flag "
           "'conserved' is kept). Obtain them from the cited sources. All statistics computed in this study are unchanged.")
README_EDITS = {   # release path -> [(sheet, row, column, expected start of the old value, new value)]; None = append a row
    "results/manuscript_assets/tables/d063_functional_tables.xlsx": [
        ("README", 5, 3, "   workstream", "assembled by src/manuscript_d063/m01_tables.py from results/functional_d063_2026-11-26/{b01,c01,d01,e00}_log.json"),
        ("README", 11, 2, "miRBase mature miRNAs", "miRBase mature miRNAs, MirGeneDB support, TCGA-LUAD expression, conservation flag derived from TargetScan (class not reproduced)"),
        ("README", 19, 2, "tumour hypoediting score with", "tumour hypoediting score per patient (the Xu 2020 Table S1 clinical variables used in the analysis are not reproduced)"),
        ("README", 19, 3, "           patient", "results/functional_d063_2026-11-26/f02_GSE140343_scores.tsv (third-party columns removed)"),
        ("README", 20, 3, "               analysis", "assembled by src/manuscript_d063/m01_tables.py from results/functional_d063_2026-11-26/f01_log.json and f02_log.json"),
        ("README", None, 1, None, NOTE_XU)],
    "results/manuscript_assets/tables/d062_characterisation_tables.xlsx": [
        ("README", 21, 2, "per-site overlap; published values", "per-site overlap status and flags; the published per-site values of Sharpnack 2018 (L1) and CAeditome (L4) are not reproduced (source terms); Peng 2017 patient counts (CC BY) are reproduced")],
    "results/luad_prior_site_comparison/tables/luad_prior_site_comparison.xlsx": [
        ("README", None, 1, None, "Third-party values"),
        ("README", "last", 2, None, "The per-site L1 statistics (tumour mean, normal mean, difference, t, BH q) of Sharpnack et al. 2018 (CC BY-NC-ND) are not "
         "reproduced in sheet LUAD_candidates_sites (2026-12-04); the status and significance flags computed here are kept. Obtain the values from the source.")],
}

REMOVE = {
    "results/adar2_perturbation_binding/x02_adar2_reproducible_clusters_hg38.bed":
        ("Wang et al. 2026, Nat Commun (doi:10.1038/s41467-026-72350-7), Supplementary Data 5 (CuCLIP/PAR-CLIP clusters, lifted to hg38)",
         "CC BY-NC-ND 4.0", "coordinate copy of third-party processed intervals; per-site overlap flags kept in x02_binding_per_site.tsv.gz"),
}

ap = argparse.ArgumentParser(); ap.add_argument("--ws", required=True); A = ap.parse_args()
WS = Path(A.ws).resolve()
sha = lambda b: hashlib.sha256(b).hexdigest()
log = []


def applies(col, where):
    return col in DROP and (col not in ONLY_IN or where in ONLY_IN[col])


def text_table(p):
    raw = p.read_bytes(); gz = p.name.endswith(".gz")
    txt = gzip.decompress(raw).decode() if gz else raw.decode()
    sep = "," if ".csv" in p.name else "\t"
    lines = txt.split("\n")
    i = next((k for k, l in enumerate(lines) if l and not l.startswith("#")), None)
    if i is None:
        return
    hdr = lines[i].split(sep)
    drop = [c for c in hdr if applies(c, p.name.split(".")[0])]
    if not drop:
        return
    df = pd.read_csv(io.StringIO("\n".join(lines[i:])), sep=sep, dtype=str, keep_default_na=False)
    kept = df.drop(columns=drop)
    body = kept.to_csv(sep=sep, index=False, lineterminator="\n")
    new = "\n".join(lines[:i] + [body.rstrip("\n")]) + ("\n" if txt.endswith("\n") else "")
    chk = pd.read_csv(io.StringIO("\n".join(new.split("\n")[i:])), sep=sep, dtype=str, keep_default_na=False)
    assert chk.equals(df[[c for c in df.columns if c not in drop]]), p
    out = gzip.compress(new.encode(), mtime=0) if gz else new.encode()
    p.write_bytes(out)
    log.append((str(p.relative_to(WS)), "", ";".join(drop), len(df), sha(raw), sha(out)))


def workbook(p):
    raw = p.read_bytes()
    wb = openpyxl.load_workbook(p)
    changed = []
    for ws in wb.worksheets:
        for r in range(1, min(ws.max_row, 10) + 1):
            vals = [ws.cell(r, c).value for c in range(1, ws.max_column + 1)]
            cols = [c + 1 for c, v in enumerate(vals) if isinstance(v, str) and applies(v, ws.title)]
            if cols and sum(isinstance(v, str) for v in vals) >= 3:
                names = [vals[c - 1] for c in cols]
                before = [[ws.cell(i, c).value for c in range(1, ws.max_column + 1) if c not in cols] for i in range(1, ws.max_row + 1)]
                for c in sorted(cols, reverse=True):
                    ws.delete_cols(c)
                after = [[ws.cell(i, c).value for c in range(1, ws.max_column + 1)] for i in range(1, ws.max_row + 1)]
                assert before == after, (p, ws.title)
                changed.append((ws.title, names, ws.max_row - r))
                break
    rel = str(p.relative_to(WS))
    for sheet, row, col, old, new in README_EDITS.get(rel, []):
        ws = wb[sheet]
        if row is None:
            row = ws.max_row + 1
        elif row == "last":
            row = ws.max_row
        cur = ws.cell(row, col).value
        assert (old is None and cur is None) or (isinstance(cur, str) and cur.startswith(old)), (rel, sheet, row, col, str(cur)[:60])
        ws.cell(row, col).value = new
        changed.append((sheet, [f"README cell {ws.cell(row, col).coordinate}"], 0))
    if changed:
        wb.save(p)
        out = p.read_bytes()
        for title, names, n in changed:
            log.append((str(p.relative_to(WS)), title, ";".join(names), n, sha(raw), sha(out)))


for p in sorted(WS.rglob("*")):
    if not p.is_file() or ".git" in p.parts or "release_audit" in p.parts:
        continue
    if p.name.endswith((".tsv", ".tsv.gz", ".csv", ".csv.gz")):
        text_table(p)
    elif p.suffix == ".xlsx":
        workbook(p)
for rel, (src, lic, why) in REMOVE.items():
    p = WS / rel
    if p.exists():
        raw = p.read_bytes(); p.unlink()
        log.append((rel, "", "FILE REMOVED", raw.count(b"\n"), sha(raw), ""))

out = WS / "provenance/redactions_d069.tsv"
prev = list(csv.reader(open(out), delimiter="\t"))[1:] if out.exists() else []
with open(out, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["file", "sheet", "removed", "data_rows", "sha256_before", "sha256_after", "source", "licence", "reason"])
    for r in prev:
        w.writerow(r)
    for f, s, cols, n, a, b in log:
        c0 = cols.split(";")[0]
        if cols.startswith("README cell"):
            src, lic, why = "documentation", "", "description of removed third-party values corrected (no data value changed)"
        else:
            src, lic, why = REMOVE[f] if cols == "FILE REMOVED" else DROP[c0]
        w.writerow([f, s, cols, n, a, b, src, lic, why])
print(len(log), "changes")
for r in log:
    print(r[0], r[1], r[2], r[3])
