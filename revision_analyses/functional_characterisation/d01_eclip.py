#!/usr/bin/env python3
"""D-063 Workstream D (plan §5): ENCODE eCLIP IDR-peak overlap (strand-aware) for R172/R420 vs expression-matched background.
Overlap != editing-dependent binding. No motif scan and no stability data (bounded scope; recorded)."""
import gzip
import numpy as np, pandas as pd, scipy.stats as ss
import dlib as d

log = d.Log("d01"); t0 = d.now()
T = d.site_table()
M = {k: pd.read_csv(d.OUT / f"a00_matched_{k}.tsv.gz", sep="\t") for k in ("R172", "R420")}
sites = sorted(set(T.index[T.R420]) | set(M["R172"].bg_site) | set(M["R420"].bg_site))
P = pd.DataFrame([s.split(":")[:3] for s in sites], columns=["chrom", "pos", "strand"], index=sites); P["pos"] = P.pos.astype(int)
EC = d.v.D / "external/encode_eclip"
man = pd.read_csv(EC / "manifest.tsv", sep="\t")
log("eclip_files", {"n": len(man), "rbps": int(man.target.nunique()), "cells": man.cell.value_counts().to_dict()})


def overlaps(path, pad):
    pk = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 5], names=["chrom", "s", "e", "strand"])
    hit = np.zeros(len(P), bool)
    for (ch, st), g in P.groupby(["chrom", "strand"]):
        q = pk[(pk.chrom == ch) & (pk.strand == st)]
        if q.empty: continue
        q = q.sort_values("s"); s = q.s.to_numpy() - pad; e = np.maximum.accumulate(q.e.to_numpy() + pad)
        pos0 = g.pos.to_numpy() - 1
        k = np.searchsorted(s, pos0, side="right") - 1
        ok = (k >= 0) & (e[np.clip(k, 0, None)] > pos0)
        hit[P.index.get_indexer(g.index)] = ok
    return hit


H0 = {}; H50 = {}
for _, r in man.iterrows():
    f = EC / f"{r.accession}.bed.gz"
    if not f.exists(): continue
    H0[(r.target, r.cell, r.accession)] = overlaps(f, 0); H50[(r.target, r.cell, r.accession)] = overlaps(f, 50)
rbps = sorted({k[0] for k in H0})
O0 = pd.DataFrame({t: np.any([v for k, v in H0.items() if k[0] == t], axis=0) for t in rbps}, index=P.index)
O50 = pd.DataFrame({t: np.any([v for k, v in H50.items() if k[0] == t], axis=0) for t in rbps}, index=P.index)
O0.astype(int).to_csv(d.OUT / "d01_site_rbp_overlap.tsv.gz", sep="\t", compression="gzip")
anyo = O0.any(axis=1).astype(float); any50 = O50.any(axis=1).astype(float); nrbp = O0.sum(axis=1).astype(float)
res = {}
for k in ("R172", "R420"):
    res[k] = {"any_rbp": d.set_test(anyo, T, k, M[k]), "any_rbp_pm50": d.set_test(any50, T, k, M[k]), "n_rbps": d.set_test(nrbp, T, k, M[k]),
              "any_rbp_Alu": d.set_test(anyo.where(T.alu.reindex(anyo.index)), T, k, M[k]),
              "any_rbp_nonAlu": d.set_test(anyo.where(~T.alu.reindex(anyo.index).astype(bool)), T, k, M[k])}
log("D_set_tests", res)
# per-RBP (R172 primary), RBPs with >= 3 overlapping set sites; BH
E = d.v.COHORTS["GSE40419"][1]
cpm = pd.read_parquet(E / "log2cpm.parquet"); genes = pd.read_csv(E / "genes.tsv", sep="\t"); cov = pd.read_csv(E / "covariates.tsv", sep="\t").set_index("sample")
lu = cov[(cov.cohort == "GSE40419")]; gmap = genes.drop_duplicates("gene_name").set_index("gene_name").gene_id
per = []
for k in ("R172", "R420"):
    setsites = T.index[T[k]]
    for t in rbps:
        nset = int(O0.loc[O0.index.intersection(setsites), t].sum())
        if nset < 3: continue
        tt = d.set_test(O0[t].astype(float), T, k, M[k])
        ex = {}
        for g in ("tumor", "normal"):
            smp = [s for s in lu.index[lu.tumor_normal == g] if s in cpm.columns]
            ex[g] = float(cpm.loc[gmap[t], smp].median()) if t in gmap.index else np.nan
        per.append({"set": k, "rbp": t, "n_set_overlap": nset, "frac_set": tt["observed"], "frac_matched": tt["null_mean"], "p": tt["p_two_sided"],
                    "log2cpm_LUAD_tumour": ex["tumor"], "log2cpm_LUAD_normal": ex["normal"],
                    "expressed_lung": bool(np.nanmin([ex["tumor"], ex["normal"]]) >= 3)})
PR = pd.DataFrame(per)
for k in ("R172", "R420"):
    m = PR.set == k; PR.loc[m, "fdr"] = ss.false_discovery_control(PR.loc[m, "p"].to_numpy())
PR.sort_values(["set", "p"]).to_csv(d.OUT / "d01_per_rbp.tsv", sep="\t", index=False)
log("D_per_rbp", {k: {"tested": int((PR.set == k).sum()), "fdr_lt_0.05": int(((PR.set == k) & (PR.fdr < 0.05)).sum()),
                      "enriched": PR[(PR.set == k) & (PR.fdr < 0.05) & (PR.frac_set > PR.frac_matched)].rbp.tolist(),
                      "depleted": PR[(PR.set == k) & (PR.fdr < 0.05) & (PR.frac_set < PR.frac_matched)].rbp.tolist()} for k in ("R172", "R420")})
log("not_done", {"motif_scan": "not performed (Alu-dense context; eCLIP used as direct binding evidence)",
                 "rna_stability": "no stability dataset local; no claim", "cell_lines": "eCLIP in K562/HepG2, not lung"})
log.save()
r = res["R172"]["any_rbp"]
d.ledger("D", "P", "d01_eclip.py", "done", f"R172 any-RBP {r['observed']:.3f} vs {r['null_mean']:.3f} p={r['p_two_sided']:.3g}; per-RBP FDR<0.05 R172 {log.d['D_per_rbp']['R172']['fdr_lt_0.05']}",
         "d01_*", started=t0)
