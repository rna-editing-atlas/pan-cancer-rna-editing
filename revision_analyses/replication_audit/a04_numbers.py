#!/usr/bin/env python3
"""Follow-up a04: derived numbers quoted in the manuscript that are not already in a01-a03 logs (single source for the
text and for c01_check_numbers_fu.py). Reads follow-up results and frozen tables only."""
import json
import numpy as np, pandas as pd
from scipy import stats
import fu_lib as fu
from fu_lib import OUT, R49, R50, A
N = {}
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); V = pd.read_csv(OUT / "a01_validation_C1_M0_primary.tsv.gz", sep="\t", index_col=0)
WV = pd.read_csv(A / "meta_all_models_validation.tsv.gz", sep="\t", index_col=0); C1 = T.loc[V.index]
N["C1_class_counts"] = V.val_class.value_counts().to_dict()
rep = V.replicated; t = V.val_cohorts_testable > 0
N["C1_replicated"] = int(rep.sum()); N["C1_testable"] = int(t.sum()); N["C1_rate"] = round(float(rep.sum() / t.sum()), 3)
N["C1_replicated_median_dfrac_disc"] = round(float(C1.disc_dfrac_pooled[rep].median()), 3); N["C1_replicated_median_dfrac_val"] = round(float(C1.val_dfrac_pooled[rep].median()), 3)
N["C1_replicated_region_pct"] = (C1.region[rep].value_counts(normalize=True) * 100).round(1).to_dict(); N["C1_replicated_Alu_pct"] = round(float((C1.repeat_class[rep] == "Alu").mean() * 100), 1)
v442 = set(WV.index[WV[fu.M0 + "__fdr_re"] < 0.05]); N["v442"] = len(v442); N["v442_tested"] = int(WV[fu.M0 + "__p_re"].notna().sum())
N["v442_in_C1"] = len(v442 & set(V.index)); N["v442_in_C1_replicated"] = len(v442 & set(V.index[rep])); N["replicated_not_in_442"] = len(set(V.index[rep]) - v442)
# Shortlist A under the primary-procedure classes (rule unchanged)
SA = C1[V.shortlist_A_primary]; SA = SA.assign(locus=fu.locus_ids(SA))
N["SA_sites"] = len(SA); N["SA_loci"] = int(SA.locus.nunique()); N["SA_genes"] = int(SA.gene_name.nunique()); N["SA_increases"] = int((SA.M0_effect > 0).sum())
N["SA_max_cluster"] = SA.groupby("gene_name").size().sort_values(ascending=False).head(4).to_dict(); N["SA_max_locus"] = int(SA.groupby("locus").size().max())
hk = SA.hek_ko_class.isin(["ADAR1_dependent", "persistent_in_KO"]); N["SA_hek_testable"] = int(hk.sum()); N["SA_hek_dependent"] = int((SA.hek_ko_class == "ADAR1_dependent").sum())
N["SA_mapping_ambiguous"] = int(V.mapping_ambiguous[V.shortlist_A_primary].sum()); N["SA_lost_M1_or_PD1"] = int(SA.focus_subset.sum())
H = pd.read_csv(R49 / "r06_host_abundance_edited_molecule_proxy.tsv", sep="\t")
for lab, ids in (("legacy270", T.index[T.shortlist.eq("A") & T.in_C1_unadj_sig]), ("primary", SA.index)):
    h = H[(H.set == "shortlist_A") & H.site_id.isin(ids)].drop_duplicates("site_id").set_index("site_id"); d = np.sign(T.M0_effect.reindex(h.index))
    N[f"SA_{lab}_host"] = {"sites_with_host": len(h), "host_up": int((h.median_dlog2cpm_host > 0).sum()), "proxy_opposite_to_editing": int((np.sign(h.median_dlog2_edited_molecule_proxy) != d).sum())}
json.dump(N, open(OUT / "a04_numbers.json", "w"), indent=1, default=str); print(json.dumps(N, indent=0, default=str))
