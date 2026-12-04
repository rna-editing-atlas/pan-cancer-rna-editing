"""Supplementary table: public ADAR2 knockdown data and the LUAD decrease sites (values copied from the frozen D-052
study, results/adar2_perturbation_binding/; no recomputation). Binding layers of D-052 are not included (non-lung cell
lines; not used in the manuscript)."""
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
X = ROOT / "results/adar2_perturbation_binding"
OUT = ROOT / "results/luad_prior_site_comparison/tables"; OUT.mkdir(parents=True, exist_ok=True)
readme = [
    ("Source", "D-052 external ADAR2 study (specification frozen before any external editing measurement, commit a2ff196; report docs/adar2_external_2026-11-19/report_en.md). Values are copied unchanged."),
    ("Data", "A549 lung adenocarcinoma cells, GSE147487 (control, siADAR1, siADAR2, siADAR1+2; three libraries each; dUTP-stranded). Pulmonary artery smooth-muscle cells (PASMC), GSE228133 (same design; SMARTer, single-end). Same alignment pipeline as the patient data; transcript-strand pileup at the 18,948 sites tested in LUAD patients."),
    ("Contrasts", "Per site, limma-moderated linear model on logit editing levels over libraries with >=10 reads (>=2 per arm). A2 = siADAR2 - control; A1 = siADAR1 - control; A12 = siADAR1+2 - control; A2vA1 = siADAR2 - siADAR1."),
    ("Primary test", "H1: mean siADAR2 effect at informative, flag-free LUAD decrease sites (mean level of the compared arms >=0.05) minus the background re-weighted to the candidates' strata (D), gene-clustered bootstrap (2,000 resamples)."),
    ("Interpretation", "In A549, siADAR2 did not change editing measurably anywhere (positive_control sheet), so the H1 null does not test ADAR2 dependence. In PASMC, only five candidate sites could be compared. Neither dataset supports or excludes ADAR2 dependence of the LUAD decreases."),
]
funnel = json.loads((X / "x05_testability_funnel.json").read_text())
fun = pd.json_normalize(funnel, sep=".").T.reset_index(); fun.columns = ["field", "value"]
dst = OUT / "luad_adar2_perturbation.xlsx"
with pd.ExcelWriter(dst) as w:
    pd.DataFrame(readme, columns=["item", "description"]).to_excel(w, sheet_name="README", index=False)
    for c in ("a549", "pasmc"):
        pd.read_csv(X / f"x08_{c}_positive_control.tsv", sep="\t").to_excel(w, sheet_name=f"{c}_positive_control", index=False)
        pd.read_csv(X / f"x04_{c}_set_level.tsv", sep="\t").to_excel(w, sheet_name=f"{c}_set_level", index=False)
        pd.read_csv(X / f"x01_{c}_library_qc.tsv", sep="\t").to_excel(w, sheet_name=f"{c}_library_qc", index=False)
        pd.read_csv(X / f"x08_{c}_canonical_substrates.tsv", sep="\t").to_excel(w, sheet_name=f"{c}_canonical_substrates", index=False)
    fun.to_excel(w, sheet_name="testability_funnel", index=False)
print(dst)
