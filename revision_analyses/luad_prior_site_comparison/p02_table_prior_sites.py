"""Supplementary table: comparison of LUAD candidates with published LUAD site lists (outputs of p01)."""
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "results/luad_prior_site_comparison/prior_sites"
OUT = ROOT / "results/luad_prior_site_comparison/tables"; OUT.mkdir(parents=True, exist_ok=True)
A = json.loads((P / "p01_audit.json").read_text())
readme = [
    ("Purpose", "Coordinate-level comparison of this study's LUAD cancer-level candidates (591 decreases, 467 increases) with published LUAD editing-site lists. Follow-up exploration, specified before any overlap was computed (docs/manuscript/luad_revision_2026-11-20/analysis/prior_site_comparison_specification.md). Descriptive; no new multiplicity family."),
    ("L1 (primary)", "Sharpnack et al. 2018, EBioMedicine 27:167-175, Supplementary Table 3: TCGA LUAD tumour-normal editing tests for sites with predicted regulatory edit-gene associations (6,055 sites; 5,157 with a tumour-normal test). Significant = BH q < 0.05; direction = sign(tumour mean - normal mean), which agreed with the sign of the t statistic for every tested site."),
    ("L2", "Chan et al. 2023, Cancer Res 83:374-385, Table S1: six recoding sites with higher editing in cancer cells than non-malignant epithelial cells (single-cell)."),
    ("Controls", "Han et al. 2015, Cancer Cell 28:515-528, Table S3: COPA I164V and COG3 I635V used as coordinate controls (both lifted to the exact GRCh38 sites of this study)."),
    ("Coordinates", "This study: GRCh38 primary assembly, 1-based, transcribed strand (site_id chrom:pos:strand:ref>alt; ref/alt on the forward strand). Published lists: hg19, 1-based, gene strand; lifted base-by-base with the UCSC hg19ToHg38 chain (pyliftover), unique same-chromosome conversions only."),
    ("Convention check", f"GRCh38 base A (+) or T (-) at the lifted position: {A['L1_convention_pass_by_shift']['0']} of {A['L1_lifted']} lifted L1 sites at the stated position, against {A['L1_convention_pass_by_shift']['-1']} and {A['L1_convention_pass_by_shift']['1']} at -1 and +1 nt. {A['L1_sites'] - A['L1_lifted']} L1 sites did not lift uniquely."),
    ("Match rule", "Identical chromosome, GRCh38 position and strand. No opposite-strand position matches occurred."),
    ("Implementation note", "898 L1 sites have no tumour-normal statistics; they are treated as not tested in L1 (the first run counted them as tested but not significant; corrected before interpretation)."),
    ("Interpretation", "A site not in L1 was not tested there; absence from a published list is not evidence of novelty. L1 covers only sites with predicted regulatory associations, so the comparison credits prior reports and checks direction; it cannot establish that any site or the set as a whole is new."),
]
summ = pd.read_csv(P / "p01_overlap_summary.tsv", sep="\t")
rev = pd.read_csv(P / "p01_reverse_view.tsv", sep="\t")
sites = pd.read_csv(P / "p01_luad_candidates_vs_L1.tsv", sep="\t")
l2 = pd.DataFrame(A["L2"]); ctrl = pd.DataFrame(A["L3_controls"]).T.reset_index(names="gene")
ctrl["in_LUAD_candidates"] = ctrl.in_LUAD_candidates.map(lambda x: ";".join(x)); l2["in_LUAD_candidates"] = l2.in_LUAD_candidates.map(lambda x: ";".join(x))
dst = OUT / "luad_prior_site_comparison.xlsx"
with pd.ExcelWriter(dst) as w:
    pd.DataFrame(readme, columns=["item", "description"]).to_excel(w, "README", index=False)
    summ.to_excel(w, "this_study_vs_L1", index=False)
    rev.to_excel(w, "L1_vs_this_study", index=False)
    sites.to_excel(w, "LUAD_candidates_sites", index=False)
    l2.to_excel(w, "L2_Chan2023", index=False)
    ctrl.to_excel(w, "coordinate_controls", index=False)
print(dst)
