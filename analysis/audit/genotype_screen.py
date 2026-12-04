#!/usr/bin/env python3
"""Extension pilot 1 (2026-11-17): are the Track 2 sites editing events or genotype-like artefacts?

Question: do any of the adjusted-significant sites (39 pooled-residual ∪ 60 paired-difference = 84 sites) behave like
germline variants (RNA allele fractions clustered near 0.5 or 1, identical in tumour and normal of the same patient) or
lack the sequence context of ADAR editing? No genotypes exist for these cohorts, so the test uses RNA-level signatures.

Pre-specified criteria (fixed before running):
  genotype-like  : median editing level >= 0.35 across measurable libraries, OR >= 20% of measurable libraries at
                   level >= 0.90, OR (within-patient tumour–normal Pearson r >= 0.9 AND >= 30% of libraries in 0.35–0.65)
  editing support: REDIportal-known site; Alu context; ADAR motif (no G at -1, G at +1 on the transcribed strand)
Reference sets: 2,000 random unadjusted-significant sites (Track 1) and 5,000 random union sites.
Decision rule for the pilot: PROMOTE only if the check changes the interpretation of the Track 2 set (e.g., a material
fraction is genotype-like and their removal alters a reported conclusion) or provides a clear, reportable reassurance
that answers an open reviewer objection; otherwise HOLD/REJECT.
Data: discovery matrix (level_wide / er_wide parquet), QC exclusions, SA2 annotation, GRCh38. Read in column batches.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[2]; D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
MX = D / "intermediate/discovery_cohort/matrix"; OUT = ROOT / "results/tables/genotype_screen"; OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261117)
A = pd.read_csv(ROOT / "results/tables/audit/meta_all_models_discovery.tsv.gz", sep="\t", index_col=0)
M0, M1, PD1 = "M0_unadjusted", "M1_primary_AEI+ADAR1+depth", "PD1_dAEI+dADAR1+ddepth"
s39 = set(A.index[A[M1 + "__fdr_re"] < 0.05]); s60 = set(A.index[A[PD1 + "__fdr_re"] < 0.05]); su = sorted(set(A.index[A[M0 + "__fdr_re"] < 0.05]))
sites = pd.read_csv(MX / "sites.tsv", sep="\t", usecols=["site_id"]).site_id
idx = pd.Index(sites)
cand = sorted(s39 | s60); ref = list(rng.choice(sorted(set(su) - set(cand)), 2000, replace=False))
bg = list(rng.choice(sites.to_numpy(), 5000, replace=False))
want = pd.Index(sorted(set(cand) | set(ref) | set(bg)))
rows = idx.get_indexer(want); assert (rows >= 0).all()
cov = pd.read_csv(D / "processed/discovery/expression/covariates.tsv", sep="\t").set_index("sample")
excl = set(pd.read_csv(ROOT / "results/qc/discovery/exclusions.tsv", sep="\t")["sample"])
pf_l, pf_e = pq.ParquetFile(MX / "level_wide.parquet"), pq.ParquetFile(MX / "er_wide.parquet")
cols = [c for c in pf_l.schema.names if c in cov.index and c not in excl]
L, E = [], []
for i in range(0, len(cols), 40):
    b = cols[i:i + 40]
    L.append(pf_l.read(columns=b).to_pandas().iloc[rows].set_axis(want)); E.append(pf_e.read(columns=b).to_pandas().iloc[rows].set_axis(want))
L = pd.concat(L, axis=1); E = pd.concat(E, axis=1)
lv = L.where(E >= 20)                                   # measurable (>= 20 reads), never imputed
grp = cov.loc[cols, "tumor_normal"]; pat = cov.loc[cols, "patient_id"]
T = lv.loc[:, grp[grp == "tumor"].index].T.groupby(pat[grp == "tumor"].values).mean().T
N = lv.loc[:, grp[grp == "normal"].index].T.groupby(pat[grp == "normal"].values).mean().T
common = T.columns.intersection(N.columns); T, N = T[common], N[common]
def tn_r(s):
    x, y = T.loc[s], N.loc[s]; m = x.notna() & y.notna()
    return np.corrcoef(x[m], y[m])[0, 1] if m.sum() >= 10 and x[m].std() > 0 and y[m].std() > 0 else np.nan
an = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "chrom", "pos", "strand", "gene_name", "region", "repeat_class", "rediportal_known"]).set_index("site_id").reindex(want)
fa = Fasta(str(D / "reference/genome/GRCh38.gencode_v50.primary.fa"))
comp = str.maketrans("ACGTN", "TGCAN")
def ctx(s):
    c, p, st = an.loc[s, "chrom"], int(an.loc[s, "pos"]), an.loc[s, "strand"]
    seq = str(fa[c][p - 2:p + 1]).upper()          # positions p-1, p, p+1 (1-based)
    if st == "-":
        seq = seq.translate(comp)[::-1]
    return seq[0], seq[2]
rec = []
for s in want:
    x = lv.loc[s].dropna()
    m5, p1 = ctx(s)
    rec.append({"site_id": s, "set": "track2_candidate" if s in cand else ("track1_reference" if s in ref else "union_background"),
                "in_39": s in s39, "in_60": s in s60, "n_measurable": len(x), "median_level": x.median() if len(x) else np.nan,
                "frac_ge_0.90": (x >= 0.9).mean() if len(x) else np.nan, "frac_0.35_0.65": x.between(0.35, 0.65).mean() if len(x) else np.nan,
                "tn_pearson_r": tn_r(s), "minus1_base": m5, "plus1_base": p1})
R = pd.DataFrame(rec).set_index("site_id").join(an[["gene_name", "region", "repeat_class", "rediportal_known"]])
R["genotype_like"] = (R.median_level >= 0.35) | (R["frac_ge_0.90"] >= 0.20) | ((R.tn_pearson_r >= 0.9) & (R["frac_0.35_0.65"] >= 0.30))
R["adar_motif"] = (R.minus1_base != "G") & (R.plus1_base == "G")
R["alu"] = R.repeat_class.astype(str).str.lower().eq("alu")
R.to_csv(OUT / "site_specificity.tsv", sep="\t")
summ = R.groupby("set").agg(sites=("n_measurable", "size"), genotype_like=("genotype_like", "sum"), median_level=("median_level", "median"),
                            rediportal_known=("rediportal_known", "mean"), alu=("alu", "mean"), adar_motif=("adar_motif", "mean"),
                            minus1_G=("minus1_base", lambda v: (v == "G").mean()), plus1_G=("plus1_base", lambda v: (v == "G").mean()),
                            median_tn_r=("tn_pearson_r", "median"))
summ.to_csv(OUT / "site_specificity_summary.tsv", sep="\t")
print(summ.round(3).to_string())
print("\nGenotype-like Track 2 candidates:")
print(R[(R.set == "track2_candidate") & R.genotype_like][["gene_name", "region", "in_39", "in_60", "n_measurable", "median_level", "frac_ge_0.90", "frac_0.35_0.65", "tn_pearson_r", "rediportal_known", "minus1_base", "plus1_base"]].round(3).to_string())
