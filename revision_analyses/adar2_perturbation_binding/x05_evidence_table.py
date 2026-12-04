#!/usr/bin/env python3
"""x05: candidate evidence table for all 591 predefined LUAD decrease candidates (deliverable B) + testability funnel."""
import json
import numpy as np, pandas as pd
from xlib import OUT

U = pd.read_csv(OUT / "x00_universe_sites.tsv.gz", sep="\t", index_col=0)
BIND = pd.read_csv(OUT / "x02_binding_per_site.tsv.gz", sep="\t", index_col=0)
ST = pd.read_csv(OUT / "x04_site_strata.tsv.gz", sep="\t", index_col=0)
c = U[U.S_dec].copy()
T = pd.DataFrame(index=c.index)
T["chrom"], T["pos_1based"], T["strand"] = c.chrom, c.pos, c.strand
for k in ("gene_name", "gene_id", "region", "repeat_class", "vep_Consequence", "vep_Amino_acids", "recoding", "rediportal_known"):
    T[k] = c[k]
T["patient_disc_effect_dlogit"], T["patient_disc_se"], T["patient_disc_pairs"], T["patient_disc_p"], T["patient_disc_fdr"] = c.disc_effect, c.disc_se, c.disc_pairs, c.disc_p, c.disc_fdr
T["patient_val_effect_dlogit"], T["patient_val_se"], T["patient_val_pairs"], T["patient_val_p1"], T["patient_val_fdr1"] = c.val_effect, c.val_se, c.val_n, c.val_p1, c.val_fdr1
T["patient_val_status"] = c.val_status
T["hek_adar1ko_class_project"] = c.hek_ko_class
funnel = {}
for cohort in ("a549", "pasmc"):
    f = OUT / f"x03_{cohort}_primary_site_stats.tsv.gz"
    if not f.exists(): continue
    s = pd.read_csv(f, sep="\t", index_col=0).reindex(c.index); P = cohort.upper()
    for a in ("control", "siADAR1", "siADAR2", "siADAR1_ADAR2"):
        T[f"{P}_level_{a}"] = s[f"level_{a}"]; T[f"{P}_n_measurable_{a}"] = s[f"n_{a}"]
    T[f"{P}_level_fourarm_mean"] = s.level_allarms
    covcols = [k for k in s.columns if k.startswith("cov__")]
    T[f"{P}_coverage_per_library"] = s[covcols].astype("Int64").astype(str).agg(";".join, axis=1)
    T[f"{P}_libraries_order"] = ";".join(k[5:] for k in covcols)
    for ctr in ("A2", "A1", "A12", "A2vA1"):
        for k in ("testable", "dlogit", "lo95", "hi95", "dlevel", "p", "fdr_cand"):
            T[f"{P}_{ctr}_{k}"] = s[f"{ctr}_{k}"]
        if f"{ctr}_glm_dlogit" in s: T[f"{P}_{ctr}_quasibinomial_dlogit"] = s[f"{ctr}_glm_dlogit"]; T[f"{P}_{ctr}_quasibinomial_fdr_cand"] = s[f"{ctr}_glm_fdr_cand"]
    T[f"{P}_A2_coverage_ratio_kd_vs_ctrl"] = s.A2_cov_ratio
    T[f"{P}_snv_suspect"] = s.snv_suspect; T[f"{P}_technical_flag"] = s.technical_flag
    T[f"{P}_evidence_class"] = s.evidence_class
    fp = OUT / f"x03_{cohort}_basepair_site_stats.tsv.gz"          # amendment A5 (post hoc): control+siADAR2 baseline
    if fp.exists(): T[f"{P}_evidence_class_posthoc_pairbaseline"] = pd.read_csv(fp, sep="\t", index_col=0, usecols=["site_id", "evidence_class"]).reindex(c.index).evidence_class
    funnel[cohort] = {"591_candidates": 591, "quantified (≥1 read in any library)": int((s.evidence_class != "not_quantified").sum()),
                      "A2_testable (≥2/3 libraries ≥10 reads in siADAR2 and control)": int(s.A2_testable.astype(bool).sum()),
                      "informative (four-arm mean level ≥0.05; amendment A3)": int(s.informative_A2.astype(bool).sum()),
                      "informative and flag-free": int((s.informative_A2.astype(bool) & ~s.technical_flag.astype(bool)).sum()),
                      "classes": s.evidence_class.value_counts().to_dict()}
T["binding_category_ADAR2_HEK293T"] = BIND.binding_category.reindex(c.index)
T["binding_dist_nt_union"] = BIND.dist_union.reindex(c.index); T["binding_dist_nt_CuCLIP"] = BIND.dist_CuCLIP.reindex(c.index); T["binding_dist_nt_PARCLIP"] = BIND.dist_PARCLIP.reindex(c.index)
T["binding_replicate_sheets_overlapping"] = BIND.n_replicate_sheets_overlap.reindex(c.index)
T["HEK293_mean_coverage"] = ST.hek_cov.reindex(c.index); T["HEK293_detectability"] = ST.hek_det.reindex(c.index)
T["RIP_HeLa_window"] = BIND.rip_window.reindex(c.index); T["RIP_HeLa_gene"] = BIND.rip_gene.reindex(c.index)
T["ILF3_A549_eCLIP_overlap_NOT_ADAR2"] = BIND.ilf3_eclip_overlap.reindex(c.index)
T["technical_concern_project"] = c.technical_concern
if "A549_evidence_class" in T:
    sb = T.binding_category_ADAR2_HEK293T.isin(["overlap", "proximal"]); gb = T.binding_category_ADAR2_HEK293T == "gene_only"
    T["integrated_evidence"] = T.A549_evidence_class + np.where(sb, "+site_binding", np.where(gb, "+gene_binding", ""))
T = T.sort_values(["patient_val_status", "patient_disc_p"])
T.to_csv(OUT / "x05_candidate_evidence_table.tsv", sep="\t")
json.dump(funnel, open(OUT / "x05_testability_funnel.json", "w"), indent=1)
print(json.dumps(funnel, indent=1)); print(T.shape)
