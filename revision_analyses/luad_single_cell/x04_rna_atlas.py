#!/usr/bin/env python3
"""D-058 X4 (plan X4, descriptive only): ADAR / ADARB1 / ADARB2 polyA TPM in RNA Atlas (GSE138734) pulmonary samples:
9 NCI-60 NSCLC lines, cultured primary pulmonary cell types, lung tissue. n = 1 library each; no inference."""
import re
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]; E = ROOT / "data/external/luad_singlecell_2026-11-20"
soft = (E / "geo_meta/gse138734_gsm.soft").read_text().split("^SAMPLE")[1:]
meta = []
for b in soft:
    if "Pulmonary" not in b and "Pulmonary Mesenchymal" not in b: continue
    t = re.search(r"!Sample_title = (RNAAtlas\d+)_polyA_RNA", b)
    if not t: continue
    src = re.search(r"!Sample_source_name_ch1 = (.*)", b).group(1); typ = re.search(r"sample type: (.*)", b).group(1)
    meta.append({"atlas_id": t.group(1), "source": src, "sample_type": typ})
meta = pd.DataFrame(meta)
tpm = pd.read_csv(E / "gse138734/GSE138734_RNAAtlas_polyA_tpm_filtered.txt.gz", sep="\t", index_col=0)
g = tpm.loc[[x for x in ["ADAR", "ADARB1", "ADARB2", "PECAM1", "SFTPC", "AGER", "EPCAM"] if x in tpm.index], meta.atlas_id].T
out = meta.set_index("atlas_id").join(g).sort_values(["sample_type", "ADARB1"], ascending=[True, False])
out.to_csv(ROOT / "results/luad_single_cell/x04_rna_atlas_pulmonary_adar_tpm.tsv", sep="\t"); print(out.round(1).to_string())
