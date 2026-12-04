#!/usr/bin/env python3
"""D-063 amendment A1: gene-weighted sensitivity of the primary set tests (A site-level rho, B, C, D)."""
import numpy as np, pandas as pd
import dlib as d

log = d.Log("e00"); t0 = d.now()
T = d.site_table()
M = {k: pd.read_csv(d.OUT / f"a00_matched_{k}.tsv.gz", sep="\t") for k in ("R172", "R420")}
B = pd.read_csv(d.OUT / "b01_site_mirna.tsv.gz", sep="\t", index_col=0)
C = pd.read_csv(d.OUT / "c01_site_structure.tsv.gz", sep="\t", index_col=0)
O = pd.read_csv(d.OUT / "d01_site_rbp_overlap.tsv.gz", sep="\t", index_col=0)
A = {c: pd.read_csv(d.OUT / f"a01_site_{c}.tsv.gz", sep="\t", index_col=0) for c in d.COHORTS}
V = {"B_any_change": B.any_change.astype(float), "C_ppaired_ref_100": C.ppaired_ref_100, "C_ddG_ens_100": C.ddG_ens_100, "C_inverted_alu_2kb": C.inverted_alu_2kb, "D_any_rbp": O.any(axis=1).astype(float)}
for t in ("DROSHA", "PABPC4", "QKI", "SUB1", "UPF1"):
    if t in O.columns: V[f"D_{t}"] = O[t].astype(float)
for c in d.COHORTS: V[f"A_rho_{c}"] = A[c].rho
res = {k: {nm: d.set_test_weighted(v, T, k, M[k]) for nm, v in V.items()} for k in ("R172", "R420")}
log("A1_gene_weighted", res)
log.save()
d.ledger("A1", "S (amendment A1)", "e00_gene_weighted.py", "done",
         "; ".join(f"{nm} {r['observed']:.3f} vs {r['null_mean']:.3f} p={r['p_two_sided']:.3g}" for nm, r in res["R172"].items()), "e00_log.json", started=t0)
