#!/usr/bin/env python3
"""D-063 a00: set/background site table with annotation and matching strata (plan §1).
Background = D-062 T1 background (GSE140343-testable non-candidates, n >= 10)."""
import numpy as np, pandas as pd
import dlib as d

log = d.Log("a00"); t0 = d.now()
S, r140, r87, r7 = d.n.frozen_sets()
log("sets", {k: len(x) for k, x in S.items()})
bgfile = pd.read_csv(d.v.OUT / "GSE140343/T1_background_effects.tsv.gz", sep="\t", index_col=0)
bg = bgfile.index[(bgfile.n >= 10) & ~bgfile.index.isin(d.CAND.index)]
log("background_n", len(bg))
ids = pd.Index(S["D591"]).append(pd.Index(bg))
T = pd.DataFrame(index=ids); T.index.name = "site_id"
T["role"] = np.where(T.index.isin(S["D591"]), "D591", "background")
for k in ("R420", "R172"): T[k] = T.index.isin(S[k])
T["D591"] = T.role == "D591"

# annotation (SA2, GENCODE v50)
cols = ["site_id", "chrom", "pos", "strand", "region", "gene_id", "gene_name", "dist_to_exon_boundary_nt", "vep_Amino_acids",
        "vep_Consequence", "recoding", "repeat_class", "rediportal_known", "UTR3_seed_sites_gained", "UTR3_seed_sites_lost"]
A = []
for ch in pd.read_csv(d.SA2, sep="\t", usecols=cols, chunksize=500000, low_memory=False):
    A.append(ch[ch.site_id.isin(T.index)])
A = pd.concat(A).drop_duplicates("site_id").set_index("site_id")
T = T.join(A)
log("annot_missing", int(T.region.isna().sum()))
T["gene"] = T.gene_name.astype(str).str.split(";").str[0]
T["gene_id1"] = T.gene_id.astype(str).str.split(";").str[0]
T["n_genes_overlap"] = T.gene_name.astype(str).str.count(";") + 1
T["reg5"] = T.region.map({"UTR3": "UTR3", "CDS": "CDS", "intron": "intron", "exon_nc": "exon_nc"}).fillna("other")
T["alu"] = T.repeat_class.eq("Alu")

# GSE140343 normal level (D-062 strata files, same definition) and host-gene normal expression
L = pd.concat([pd.read_csv(d.D62 / f, sep="\t", usecols=["site_id", "level_N"]) for f in
               ("n02_B3f_background_strata.tsv.gz", "n02_B3f_decrease_strata.tsv.gz")]).drop_duplicates("site_id").set_index("site_id").level_N
T["level_N140"] = L.reindex(T.index).to_numpy()
E = d.v.COHORTS["GSE140343"][1]
cpm = pd.read_parquet(E / "log2cpm.parquet"); cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
nsmp = [s for s in cov.index[(cov.cohort == "GSE140343") & (cov.tumor_normal == "normal")] if s in cpm.columns]
genes = pd.read_csv(E / "genes.tsv", sep="\t")
gid = genes.gene_id.str.split(".").str[0]
med = pd.Series(cpm[nsmp].median(1).to_numpy(), index=gid.to_numpy())
med = med[~med.index.duplicated()]
T["expr_N140"] = med.reindex(T.gene_id1.str.split(".").str[0]).to_numpy()
log("expr_missing", {"set_R420": int(T.loc[T.R420, "expr_N140"].isna().sum()), "background": int(T.loc[T.role == "background", "expr_N140"].isna().sum())})

# strata: reg5 x alu x level tertile x expr tertile (tertile cut points from the background); fallback as planned
B = T[T.role == "background"]
lq = np.nanquantile(B.level_N140, [1 / 3, 2 / 3]); eq = np.nanquantile(B.expr_N140, [1 / 3, 2 / 3])
T["lvt"] = np.digitize(T.level_N140, lq).astype(str); T.loc[T.level_N140.isna(), "lvt"] = "na"
T["ext"] = np.digitize(T.expr_N140, eq).astype(str); T.loc[T.expr_N140.isna(), "ext"] = "na"
base = T.reg5 + "|" + T.alu.map({True: "Alu", False: "nonAlu"})
full = base + "|L" + T["lvt"] + "|E" + T["ext"]; mid = base + "|L" + T["lvt"]
cnt_full = full[T.role == "background"].value_counts(); cnt_mid = mid[T.role == "background"].value_counts()
T["stratum"] = np.where(full.map(cnt_full).fillna(0) >= d.NDRAW, full, np.where(mid.map(cnt_mid).fillna(0) >= d.NDRAW, mid, base))
T["stratum_level"] = np.where(T.stratum == full, "full", np.where(T.stratum == mid, "no_expr", "base"))
log("strata_fallback_R172", T.loc[T.R172, "stratum_level"].value_counts().to_dict())
log("strata_fallback_R420", T.loc[T.R420, "stratum_level"].value_counts().to_dict())
log("cutpoints", {"level_N140": lq.tolist(), "expr_N140": eq.tolist()})
for k in ("R172", "R420"):
    log(f"region_{k}", T.loc[T[k], "reg5"].value_counts().to_dict()); log(f"alu_{k}", int(T.loc[T[k], "alu"].sum()))
log("region_background", T.loc[T.role == "background", "reg5"].value_counts().to_dict())
T.to_csv(d.OUT / "a00_sites.tsv.gz", sep="\t", compression="gzip")
for k in ("R172", "R420"):
    M = d.matched_draws(T, k); M.to_csv(d.OUT / f"a00_matched_{k}.tsv.gz", sep="\t", index=False, compression="gzip")
    log(f"matched_{k}", {"set_sites_matched": int(M.set_site.nunique()), "rows": len(M)})
log.save()
d.ledger("a00", "P", "a00_sites.py", "done", f"background {len(bg)}; R172/R420 matched; strata fallback R172 {T.loc[T.R172,'stratum_level'].value_counts().to_dict()}",
         "a00_sites.tsv.gz; a00_matched_*.tsv.gz", started=t0)
