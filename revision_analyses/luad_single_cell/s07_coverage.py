#!/usr/bin/env python3
"""D-058 E1: coverage-only feasibility (plan E1). Uses only A+G totals per (site, cell) (primary 'dd' setting and 'raw' as
sensitivity); no editing fraction is computed or written here. Unit: patient x tissue x group pseudobulk of QC-passing cells.
Group eligible: >=10 QC cells. Site measurable: >=10 reads from >=3 cells. Also counts shared measurable sites for every planned
E2 contrast and evaluates the Tier 2 launch rule."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
D = Path("data/intermediate/luad_singlecell_2026-11-20/maynard")
tag = sys.argv[1] if len(sys.argv) > 1 else "tier1"
cells = pd.read_csv(OUT / f"s06_cells_{tag.split('_')[0]}.tsv", sep="\t", index_col=0)
sites = pd.read_csv(OUT / "s01_all_sites.tsv", sep="\t").set_index("site_id")
fz = pd.read_csv(OUT / "s00_frozen_sites.tsv", sep="\t").set_index("site_id")
SETS = {"dec591": fz.index[fz.set == "decrease"], "rep196": fz.index[(fz.set == "decrease") & fz.replicated_P],
        "inc467": fz.index[fz.set == "increase"], "B0": sites.index[sites.set == "B0"]}
parts = []
for bd in sorted(D.iterdir()):
    f = bd / "site_counts.tsv.gz"
    if bd.name.startswith("TEST") or not f.exists(): continue
    t = pd.read_csv(f, sep="\t", usecols=["site_id", "cell", "A_raw", "G_raw", "A_dd", "G_dd"])
    t["tot_dd"] = t.A_dd + t.G_dd; t["tot_raw"] = t.A_raw + t.G_raw
    parts.append(t[["site_id", "cell", "tot_dd", "tot_raw"]])
c = pd.concat(parts); c = c[c.cell.isin(cells.index[cells.qc_pass])]
c = c.join(cells[["patient", "tissue", "group"]], on="cell")
res, meas = [], {}
for setting in ("dd", "raw"):
    col = f"tot_{setting}"
    g = c[c[col] > 0].groupby(["patient", "tissue", "group", "site_id"]).agg(reads=(col, "sum"), ncell=("cell", "nunique")).reset_index()
    g["measurable"] = (g.reads >= 10) & (g.ncell >= 3)
    ncell = cells[cells.qc_pass].groupby(["patient", "tissue", "group"]).size()
    for key, n in ncell.items():
        sub = g[(g.patient == key[0]) & (g.tissue == key[1]) & (g.group == key[2]) & g.measurable]
        ms = set(sub.site_id); meas[(setting,) + key] = ms
        row = {"setting": setting, "patient": key[0], "tissue": key[1], "group": key[2], "qc_cells": int(n), "eligible": bool(n >= 10),
               "gene_reads_total": int(cells[cells.qc_pass & (cells.patient == key[0]) & (cells.tissue == key[1]) & (cells.group == key[2])].gene_reads.sum())}
        for s, ids in SETS.items():
            row[f"measurable_{s}"] = len(ms & set(ids)) if n >= 10 else 0
            row[f"anyread_{s}"] = int(g[(g.patient == key[0]) & (g.tissue == key[1]) & (g.group == key[2])].site_id.isin(ids).sum())
        res.append(row)
cov = pd.DataFrame(res); cov.to_csv(OUT / f"e1_coverage_by_group_{tag}.tsv", sep="\t", index=False)
# per-cell coverage distribution (primary setting)
pc = c[c.tot_dd > 0].assign(s=lambda d: d.site_id.map(lambda x: next((k for k, v in SETS.items() if k != "rep196" and x in set(v)), "other")))
pcd = pc.groupby(["cell", "s"]).agg(sites=("site_id", "nunique"), reads=("tot_dd", "sum")).unstack(fill_value=0)
pcd.columns = [f"{a}_{b}" for a, b in pcd.columns]
pcd = cells[cells.qc_pass][["patient", "tissue", "group"]].join(pcd).fillna(0)
pcd.to_csv(OUT / f"e1_percell_coverage_{tag}.tsv.gz", sep="\t")
# contrasts (shared measurable sites, primary setting)
con = []
pd_ = cov[(cov.setting == "dd") & cov.eligible]
for p in sorted(pd_.patient.unique()):
    sub = pd_[pd_.patient == p]; groups = {(r.tissue, r.group) for r in sub.itertuples()}
    for (t1, g1) in groups:
        for (t2, g2) in groups:
            if (t1, g1) >= (t2, g2): continue
            kind = "E2a_within_type_T_vs_TAT" if (g1 == g2 and t1 != t2) else ("E2b_malignant_vs_TAT_alveolar" if {g1, g2} & {"malignant_epithelial"} and {g1, g2} & {"AT2", "AT1"} and t1 != t2 else ("E2c_between_types_same_tissue" if t1 == t2 else "other"))
            s1, s2 = meas[("dd", p, t1, g1)], meas[("dd", p, t2, g2)]; sh = s1 & s2
            con.append({"patient": p, "a": f"{t1}:{g1}", "b": f"{t2}:{g2}", "kind": kind, **{f"shared_{s}": len(sh & set(ids)) for s, ids in SETS.items()}})
con = pd.DataFrame(con); con.to_csv(OUT / f"e1_contrast_shared_sites_{tag}.tsv", sep="\t", index=False)
tat_pat = sorted(cells[cells.tissue == "TAT"].patient.unique())
rule = {p: int(pd_[pd_.patient == p].measurable_dec591.max()) if (pd_.patient == p).any() else 0 for p in tat_pat}
summ = {"tag": tag, "qc_cells": int(cells.qc_pass.sum()), "cells_aligned": int(len(cells)), "patients": sorted(cells.patient.unique()),
        "max_measurable_dec591_per_TAT_patient": rule, "tier2_rule_met": sum(v >= 50 for v in rule.values()) >= 2,
        "patients_with_eligible_within_type_contrast_ge20_dec": int(con[(con.kind == "E2a_within_type_T_vs_TAT") & (con.shared_dec591 >= 20)].patient.nunique()) if len(con) else 0}
json.dump(summ, open(OUT / f"e1_summary_{tag}.json", "w"), indent=1); print(json.dumps(summ, indent=1))
print(cov[cov.setting == "dd"].to_string())
