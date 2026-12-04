#!/usr/bin/env python3
"""D-058 S02: Maynard (PRJNA591860) cell manifest for Tier 1 / Tier 2 (plan E0). Joins the ENA run report with Maynard Table S1
(sample -> patient, site, timepoint, TAT), inferCNV labels, normal-epithelial subtype labels and the immune / non-immune lists.
Assigns download priority and alignment batches (<=96 cells, one sample per batch)."""
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; E = ROOT / "data/external/luad_singlecell_2026-11-20/maynard2020"
OUT = ROOT / "results/luad_single_cell"
r = pd.read_csv(E / "PRJNA591860_ena_read_run.tsv", sep="\t")
x = pd.read_excel(E / "maynard2020_TableS1_mmc1.xlsx", sheet_name=None)
dem = x["1. Sample Clincal Demographics"].set_index("Sample Name")
epi = x["3. Cancer cell annoation"].set_index("cell_id")
ne = pd.read_csv(E / "NI05_norm_epi_annotations.csv").set_index("cell_id").norm_epi_annotation
imm = set(pd.read_csv(E / "immune_cells.csv").x); non = set(pd.read_csv(E / "nonimmune_cells.csv").x)
r = r.rename(columns={"sample_title": "cell_id", "isolate": "sample"})
r["patient"] = r["sample"].map(dem["Patient ID"]).str.replace("_TAT", "", regex=False)
r["tissue"] = r["sample"].map(lambda s: "TAT" if str(dem.loc[s, "Patient ID"]).endswith("_TAT") else "tumour")
r["biopsy_site"] = r["sample"].map(dem["Biopsy Site"]); r["timepoint"] = r["sample"].map(dem["Treatement Timepoint"])
r["maynard_epi"] = r.cell_id.map(epi.inferCNV_annotation)          # cancer cell / noncancer cell / NaN
r["maynard_normepi"] = r.cell_id.map(ne)
r["maynard_list"] = ["immune" if c in imm else ("nonimmune" if c in non else "none") for c in r.cell_id]
T1 = ["LT_S65", "LT_S66", "LT_S78", "LT_S79", "AZ_04", "AZ_05"]; T2 = ["LT_S56", "LT_S74", "LT_S52", "LT_S67"]
keep = r.maynard_epi.notna() | (r.maynard_list == "nonimmune") | ((r.maynard_list == "none") & r["sample"].str.startswith("AZ_"))
r["tier"] = 0
r.loc[r["sample"].isin(T1) & keep, "tier"] = 1
r.loc[r["sample"].isin(T2) & keep, "tier"] = 2
m = r[r.tier > 0].copy()
order = {s: i for i, s in enumerate(T1 + T2)}
m["prio"] = m["sample"].map(order); m = m.sort_values(["prio", "run_accession"]).reset_index(drop=True)
m["batch"] = ""
for s, g in m.groupby("sample", sort=False):
    for i, idx in enumerate(range(0, len(g), 96)):
        m.loc[g.index[idx:idx + 96], "batch"] = f"{s}_b{i:02d}"
m["fastq_gb"] = m.fastq_bytes.map(lambda s: sum(int(v) for v in str(s).split(";")) / 1e9)
cols = ["run_accession", "cell_id", "sample", "patient", "tissue", "biopsy_site", "timepoint", "maynard_epi", "maynard_normepi",
        "maynard_list", "tier", "batch", "read_count", "fastq_gb", "fastq_md5"]
m[cols].to_csv(OUT / "s02_maynard_manifest.tsv", sep="\t", index=False)
print(m.groupby(["tier", "sample", "patient", "tissue"]).agg(cells=("cell_id", "size"), gb=("fastq_gb", "sum"), batches=("batch", "nunique")))
