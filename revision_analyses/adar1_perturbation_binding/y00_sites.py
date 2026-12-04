#!/usr/bin/env python3
"""y00: testing universes, predefined patient candidate sets, patient-level matching covariates and pileup BEDs
(spec §3-§4). Reads only patient-derived files (no binding or perturbation data).

Universe U (pan-cancer): the 23,241 sites with an unadjusted (M0) random-effects meta-analysis P value, i.e. eligible in
>=2 discovery cancers (results/tables/audit/meta_all_models_discovery.tsv.gz). Universe L (LUAD): sites tested in LUAD in
the per-cancer analysis (results/adjustment_reassessment/r01_per_cancer_tests.tsv.gz).
Sets (patient-defined; none uses external evidence except where stated):
  S1   primary: pan-cancer candidates (M0 meta FDR<0.05) with higher editing in tumours that replicated under the D-051
       primary procedure (a01_validation_C1_M0_primary: direction>0 & replicated).
  S1n  testable pan-cancer increases that did not replicate (contrast within candidates).
  SA   Shortlist A (D-051 primary; replicated, no technical concern, |delta level|>=0.05). Does not use KO or binding.
  REP  representative loci (D-051 rule). CONDITIONED on HEK293T ADAR1-KO (persistent_in_KO excluded) -> not usable
       for confirmatory HEK293T KO inference.
  C1d / C1d_rep  pan-cancer decreases (all / replicated): secondary, descriptive.
  L_inc_rep / L_dec_rep  LUAD cancer-level increases / decreases that replicated in the LUAD validation cohort (universe L).
Background: B_U = U minus all pan-cancer candidates (meta FDR>=0.05); B_L = L minus all LUAD cancer-level and
pan-cancer candidates."""
import json
import numpy as np, pandas as pd, pyarrow.parquet as pq
from ylib import ROOT, OUT, D, R49, FU

OUT.mkdir(parents=True, exist_ok=True)
W = pd.read_csv(ROOT / "results/tables/audit/meta_all_models_discovery.tsv.gz", sep="\t", index_col=0,
                usecols=lambda c: c == "Unnamed: 0" or c.startswith("M0_unadjusted__") or c == "site_id")
W.index.name = "site_id"
M0 = "M0_unadjusted__"
U = W[W[M0 + "p_re"].notna()][[M0 + "effect_re", M0 + "se_re", M0 + "p_re", M0 + "fdr_re"]].copy()
U.columns = ["disc_effect", "disc_se", "disc_p", "disc_fdr"]
assert len(U) == 23241, len(U)
U["C1"] = U.disc_fdr < 0.05
assert U.C1.sum() == 2656 and ((U.disc_effect > 0) & U.C1).sum() == 2573
V = pd.read_csv(FU / "a01_validation_C1_M0_primary.tsv.gz", sep="\t", index_col=0)
assert set(V.index) == set(U.index[U.C1])
v = V.reindex(U.index)
U["val_class"] = v.val_class; U["val_pooled_effect"] = v.val_pooled_effect; U["val_pooled_fdr1"] = v.val_pooled_fdr1
U["val_cohorts_testable"] = v.val_cohorts_testable; U["val_cohorts_nominal"] = v.val_cohorts_nominal
U["technical_concern"] = v.technical_concern.astype("boolean"); U["mapping_ambiguous"] = v.mapping_ambiguous.astype("boolean")
inc = U.C1 & (U.disc_effect > 0); dec = U.C1 & (U.disc_effect < 0)
rep = v.replicated.fillna(False).astype(bool)
U["S1"] = inc & rep
U["S1n"] = inc & ~rep & (U.val_cohorts_testable > 0)
U["SA"] = v.shortlist_A_primary.fillna(False).astype(bool)
R = pd.read_csv(FU / "a03_representative_eligible_loci.tsv", sep="\t")
reps = R.loc[R.selected, ["site_id", "gene_name", "context"]]
U["REP"] = U.index.isin(reps.site_id)
U["C1d"] = dec; U["C1d_rep"] = dec & rep
U["B"] = ~U.C1
# LUAD universe and LUAD-specific sets
t = pd.read_csv(R49 / "r01_per_cancer_tests.tsv.gz", sep="\t")
L = t[t.cancer == "LUAD"].set_index("site_id")[["effect", "se", "n", "p", "fdr_within_cancer"]]
L.columns = ["luad_effect", "luad_se", "luad_pairs", "luad_p", "luad_fdr"]
c2 = pd.read_csv(R49 / "r01_C2_site_cancer.tsv", sep="\t"); c2l = c2[c2.cancer == "LUAD"]
v2 = pd.read_csv(FU / "a01_validation_C2_primary.tsv.gz", sep="\t"); v2 = v2[(v2.cancer == "LUAD") & (v2.model == "M0")].set_index("site_id")
L["L_inc"] = L.index.isin(c2l.site_id[c2l.effect > 0]); L["L_dec"] = L.index.isin(c2l.site_id[c2l.effect < 0])
L["L_inc_rep"] = L.index.isin(v2.index[(v2.direction > 0) & v2.replicated]); L["L_dec_rep"] = L.index.isin(v2.index[(v2.direction < 0) & v2.replicated])
L["in_C1"] = L.index.isin(U.index[U.C1])
L["B_L"] = ~(L.L_inc | L.L_dec | L.in_C1)
L["luad_val_effect"] = v2.val_LUAD_effect.reindex(L.index); L["luad_val_fdr1"] = v2.val_pooled_fdr1.reindex(L.index)
L["luad_val_class"] = v2.val_class.reindex(L.index)
assert L.L_inc.sum() == 467 and L.L_dec.sum() == 591 and L.L_dec_rep.sum() == 196 and L.L_inc_rep.sum() == 60

# annotation (frozen site table)
ann = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "region", "gene_id", "gene_name", "gene_type",
      "vep_Consequence", "vep_Amino_acids", "vep_Protein_position", "recoding", "repeat_class", "rediportal_known"]).drop_duplicates("site_id").set_index("site_id")
ALL = pd.DataFrame(index=U.index.union(L.index))
assert ALL.index.isin(ann.index).all()
ALL = ALL.join(ann)
p = ALL.index.to_series().str.split(":", expand=True)
ALL["chrom"] = p[0]; ALL["pos"] = p[1].astype(int); ALL["strand"] = p[2]
ALL["in_U"] = ALL.index.isin(U.index); ALL["in_L"] = ALL.index.isin(L.index)

# patient-level matching covariates from the discovery matrices (716 libraries): median coverage over measurable
# (>=20 reads) libraries, mean level in normal and tumour libraries over measurable libraries, n measurable.
M = D / "intermediate/discovery_cohort/matrix"
sites = pd.read_csv(M / "sites.tsv", sep="\t", usecols=["site_id"])
want = sites.site_id.isin(ALL.index).to_numpy()
idx = np.flatnonzero(want)
samples = [l.strip() for l in open(M / "samples.txt") if l.strip()]
isN = np.array([s.endswith("N") for s in samples])
meta = pd.read_csv(ROOT / "metadata/discovery_samples.tsv", sep="\t", usecols=["sample_id", "tumor_normal"]).set_index("sample_id")
tn = meta.tumor_normal.reindex(samples)
if tn.notna().all():
    isN = (tn == "normal").to_numpy()
def take(f):
    pf = pq.ParquetFile(M / f); out = []; start = 0
    for rg in range(pf.num_row_groups):
        tb = pf.read_row_group(rg); n = tb.num_rows
        sel = idx[(idx >= start) & (idx < start + n)] - start
        if len(sel): out.append(tb.take(sel).to_pandas().to_numpy(dtype=float))
        start += n
    return np.vstack(out)
cov = take("er_wide.parquet"); lev = take("level_wide.parquet")
assert cov.shape == (len(idx), len(samples)) and set(sites.site_id.iloc[idx]) == set(ALL.index)
meas = cov >= 20
lev_m = np.where(meas, lev, np.nan)
covm = np.where(meas, cov, np.nan)
pc = pd.DataFrame({"pt_n_measurable": meas.sum(1), "pt_median_cov": np.nanmedian(covm, 1),
                   "pt_level_normal": np.nanmean(np.where(isN, lev_m, np.nan), 1),
                   "pt_level_tumour": np.nanmean(np.where(~isN, lev_m, np.nan), 1)}, index=sites.site_id.iloc[idx].to_numpy())
ALL = ALL.join(pc)
ALL["pt_level_baseline"] = ALL[["pt_level_normal", "pt_level_tumour"]].mean(1)     # symmetric T/N baseline (spec §4.3)

U.join(ALL).to_csv(OUT / "y00_universe_U.tsv.gz", sep="\t")
L.join(ALL).to_csv(OUT / "y00_universe_L.tsv.gz", sep="\t")
# pileup BEDs: every site of U and L plus two reference events (AZIN1, FLNA are in U if eligible)
bed = ALL[["chrom", "pos", "strand"]].copy(); bed["start"] = bed.pos - 1; bed["name"] = bed.index; bed["score"] = 0
for s, nm in (("+", "plus"), ("-", "minus")):
    b = bed[bed.strand == s].sort_values(["chrom", "pos"])
    b[["chrom", "start", "pos", "name", "score", "strand"]].to_csv(OUT / f"y00_sites_{nm}.bed", sep="\t", header=False, index=False)
bed.sort_values(["chrom", "pos"])[["chrom", "start", "pos", "name", "score", "strand"]].to_csv(OUT / "y00_sites_all.bed", sep="\t", header=False, index=False)
summ = {"U": int(len(U)), "C1": int(U.C1.sum()), "C1_increase": int(inc.sum()), "S1_primary": int(U.S1.sum()), "S1n": int(U.S1n.sum()),
        "SA": int(U.SA.sum()), "SA_increase": int((U.SA & (U.disc_effect > 0)).sum()), "REP": int(U.REP.sum()), "C1d": int(dec.sum()),
        "C1d_rep": int(U.C1d_rep.sum()), "B_U": int(U.B.sum()), "L": int(len(L)), "L_inc": int(L.L_inc.sum()), "L_inc_rep": int(L.L_inc_rep.sum()),
        "L_dec_rep": int(L.L_dec_rep.sum()), "B_L": int(L.B_L.sum()), "pileup_sites": int(len(bed)),
        "S1_technical_concern": int(U.loc[U.S1, "technical_concern"].fillna(False).sum()),
        "S1_patient_cov_missing": int(ALL.loc[U.index[U.S1], "pt_median_cov"].isna().sum()),
        "isN_from_sheet": bool(tn.notna().all()), "n_normal_libs": int(isN.sum())}
json.dump(summ, open(OUT / "y00_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
