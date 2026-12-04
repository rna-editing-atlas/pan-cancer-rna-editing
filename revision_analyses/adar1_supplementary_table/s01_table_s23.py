#!/usr/bin/env python3
"""s01: Table S23 (ADAR1 perturbation and binding integration) for the 2026-11-20 ADAR1 revision. Reads only
results/adar1_perturbation_binding and docs/adar1_integration_2026-11-20; writes
docs/manuscript/revision_2026-11-20_adar1/supplementary_tables/Table_S23.xlsx (+ manifest row with sha256)."""
import hashlib
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
Y = ROOT / "results/adar1_perturbation_binding"; DOC = ROOT / "docs/adar1_integration_2026-11-20"
OUTD = ROOT / "docs/manuscript/revision_2026-11-20_adar1/supplementary_tables"; OUTD.mkdir(parents=True, exist_ok=True)
out = OUTD / "Table_S23.xlsx"
legend = pd.DataFrame({"Table S23": [
    "ADAR1 perturbation and binding integration (pan-cancer RNA editing, revision 2026-11-20).",
    "Sheets: README (this sheet); specification; dataset_manifest; assembly_audit; liftover_audit; set_level; concentration; evidence_table; evidence_columns; F11R_literature.",
    "set_level: D = candidate proportion (or mean delta-logit) minus background re-weighted to the candidate strata; 95% CI and P from a gene-clustered bootstrap (B = 2000, seed 20261120). P_adj: F1 single primary test; F2-F4 Holm; secondary BH; sensitivity and concordance nominal.",
    "Binding sources are kept separate: CLIP (GSE55361, U87MG, endogenous), iCLIP (GSE230844, HEK293, endogenous), RIP p110/p150 (GSE188937, HEK293, FLAG-tagged overexpressed). RIP is association, not crosslink-resolved binding; p110/p150 are descriptive only.",
    "HEK293T threshold classes are the D-049 rule (not a statistical test). Representative loci were selected excluding HEK293T-KO-persistent sites, so their HEK293T results are not independent confirmation.",
    "Coordinates GRCh38 (1-based site positions; site_id = chrom:pos:strand:ref>alt). hg19 binding data lifted with unique conversions only."]})
with pd.ExcelWriter(out, engine="openpyxl") as w:
    legend.to_excel(w, sheet_name="README", index=False)
    pd.DataFrame({"line": (DOC / "analysis_specification_2026-11-20.md").read_text().splitlines()}).to_excel(w, sheet_name="specification", index=False)
    pd.DataFrame({"line": (DOC / "dataset_manifest.md").read_text().splitlines()}).to_excel(w, sheet_name="dataset_manifest", index=False)
    pd.read_csv(Y / "y01_assembly_audit.tsv", sep="\t").to_excel(w, sheet_name="assembly_audit", index=False)
    pd.read_csv(Y / "y04_binding_mapping_audit.tsv", sep="\t").to_excel(w, sheet_name="liftover_audit", index=False)
    pd.read_csv(Y / "y05_set_level.tsv", sep="\t").to_excel(w, sheet_name="set_level", index=False)
    pd.read_csv(Y / "y05_concentration.tsv", sep="\t").to_excel(w, sheet_name="concentration", index=False)
    pd.read_csv(Y / "y06_candidate_evidence_table.tsv", sep="\t").to_excel(w, sheet_name="evidence_table", index=False)
    pd.read_csv(Y / "y06_columns.tsv", sep="\t").to_excel(w, sheet_name="evidence_columns", index=False)
    pd.read_csv(Y / "y08_literature_F11R.tsv", sep="\t").to_excel(w, sheet_name="F11R_literature", index=False)
h = hashlib.sha256(out.read_bytes()).hexdigest()
pd.DataFrame([{"table": "S23", "file": out.name, "sha256": h, "source": "results/adar1_perturbation_binding"}]).to_csv(OUTD / "tables_manifest_adar1.tsv", sep="\t", index=False)
print(out, h)
