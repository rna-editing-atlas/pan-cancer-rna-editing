#!/usr/bin/env python3
"""r02: corrected copy of the D-053 ADAR1 evidence workbook (Table S23 of the D-053 revision, unchanged on disk) for the
restructured manuscript. Correction (documented in editorial/technical_corrections.md, item C2): the informativeness class
`low_baseline` meant "mean editing level of the two compared arms < 0.05" (spec §6.1, amendment A3), not "control level
< 0.05" (e.g. FLNB M2293V: A549 control 0.073, siADAR1 0.005, pair mean 0.039). The value is renamed
`pair_mean_below_0.05` in a549_class, a549_response, hek_class and hek_response, and the README / column sheets say so.
It also adds the binding-versus-depletion result (family F4), which is in the set_level sheet, to the README in words.
No other cell changes. Output: results/figure_restructuring/tables/adar1_evidence_corrected.xlsx"""
from pathlib import Path
import openpyxl
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "docs/manuscript/revision_2026-11-20_adar1/supplementary_tables/Table_S23.xlsx"
OUT = ROOT / "results/figure_restructuring/tables"; OUT.mkdir(parents=True, exist_ok=True); DST = OUT / "adar1_evidence_corrected.xlsx"
wb = openpyxl.load_workbook(SRC)
ws = wb["evidence_table"]; hdr = [c.value for c in ws[1]]
cols = [hdr.index(c) + 1 for c in ("a549_class", "a549_response", "hek_class", "hek_response")]
n = 0
for row in ws.iter_rows(min_row=2):
    for j in cols:
        if row[j - 1].value == "low_baseline":
            row[j - 1].value = "pair_mean_below_0.05"; n += 1
assert n > 0
# no residual old label anywhere in the evidence sheet
assert not any(c.value == "low_baseline" for r in ws.iter_rows(min_row=2) for c in r)
rd = wb["README"]
rd.cell(row=1, column=1, value="ADAR1 cell-line evidence (restructured manuscript 2026-11-20; corrected copy of the D-053 workbook)")
rd.append(["Correction 2026-11-20: the informativeness class formerly labelled 'low_baseline' is renamed 'pair_mean_below_0.05'. It means that the mean editing level of the two compared arms (A549 control and siADAR1; HEK293T wild type and ADAR1-KO) was below 0.05. It does not mean that the control level was below 0.05: a site with a control level above 0.05 that falls strongly after depletion can fail this criterion (e.g. FLNB M2293V, A549 control 0.073, siADAR1 0.005, mean 0.039). Thresholds were not changed."])
rd.append(["Binding versus depletion response (family F4, set_level sheet): among informative replicated increases, the 10 A549 sites (5 genes) inside an ADAR1 CLIP cluster lost less editing than the other 234 sites (D = +0.79 logit, 95% CI 0.38 to 1.17, Holm-adjusted P = 0.008); in HEK293T the 7 such sites did not differ (D = -0.09, Holm-adjusted P = 0.565). With so few sites from so few genes this comparison is not reliable."])
ec = wb["evidence_columns"]
for r in ec.iter_rows(min_row=2):
    if r[0].value in ("a549_*", "hek_*"):
        r[1].value = r[1].value + "; class 'pair_mean_below_0.05' = mean level of the two compared arms < 0.05 (not the control level)"
wb.save(DST); print(f"{n} cells relabelled -> {DST}")
