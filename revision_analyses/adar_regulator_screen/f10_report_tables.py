#!/usr/bin/env python3
"""D-059: markdown candidate tables for the TF screening report (generated from the result tables)."""
import numpy as np, pandas as pd
import flib as f

T = pd.read_csv(f.OUT / "f05_tf_candidate_table.tsv", sep="\t")
L = pd.read_csv(f.OUT / "f06_regulator_editing.tsv", sep="\t")
V = pd.read_csv(f.OUT / "f03_celltype_validation.tsv.gz", sep="\t")
NICE = {"fibroblast_stromal": "fibroblast", "smooth_muscle_pericyte": "SMC/pericyte", "AT2_like": "AT2-like", "other_epithelial": "other epith.", "T_NK": "T/NK",
        "B_cells": "B", "T_cells": "T", "NK_cells": "NK"}


def cts(r):
    s = V[(V.target == r.target) & (V.tf == r.tf) & V.supports]
    return ", ".join(sorted({("" if d == "GSE308103" else "131907:") + NICE.get(c, c) for d, c in zip(s.dataset, s.celltype)})) or "none"


def ev(r):
    out = []
    if r.collectri: out.append("CollecTRI")
    if r.trrust: out.append("TRRUST")
    if r.R2_chip: out.append("ENCODE ChIP" + (" (ubiquitous binder)" if r.ubiquitous_flag else ""))
    elif not r.R2_assayed: out.append("ChIP not assayed")
    if r.R3_motif: out.append("motif")
    elif not r.R3_has_motif: out.append("no JASPAR motif")
    if r.R4_concordant: out.append("regulon activity concordant")
    return "; ".join(out) or "none"


def link(r):
    g = L[(L.gene == r.tf) & (L.target == r.target)]
    if g.empty: return "not tested (not Tier 1-2 or IFN set)"
    k = lambda lk, d: g[(g.link == lk) & (g.data == d)]
    a = k("L1", "TCGA-LUAD tumours (REDIportal AEI)"); b = k("L3", "GSE87340 pairs")
    s = []
    if len(a): s.append(f"AEI TCGA β {a.beta.iloc[0]:.2f} (P {a.p.iloc[0]:.2g})")
    if len(b): s.append(f"decreases GSE87340 β {b.beta.iloc[0]:.2f} (P {b.p.iloc[0]:.2g})")
    return "; ".join(s)


def lim(r):
    s = []
    if not r.replicated: s.append("not replicated in bulk")
    if r.tier == "Tier 3" and not r.disc_candidate: s.append("database edge only; no expression support")
    if r.R2_chip and r.ubiquitous_flag: s.append("ChIP binder of >30% promoters")
    if (r.celltypes_support_ePC3 if pd.notna(r.celltypes_support_ePC3) else 0) < r.celltypes_support / 2: s.append("cell-type support weakens with expression PCs")
    s.append("correlational")
    return "; ".join(s)


rows = []
for g in ("ADAR", "ADARB1", "ADARB2"):
    sub = T[(T.target == g) & ((T.tier.isin(["Tier 1", "Tier 2"])) | (g != "ADAR") | T.is_ifn_set)].sort_values("rank_within_target")
    for r in sub.itertuples():
        rows.append(f"| {g} | {r.tf} | {r.tier}{' (IFN set)' if r.is_ifn_set else ''} | {r.direction_TN} (TCGA log2FC {r.tf_TN_log2fc:+.2f}) | "
                    f"β {r.disc_beta:+.2f}, FDR {r.disc_fdr:.2g}; validation β {r.meta_beta:+.2f} (q {r.meta_q_candidates:.2g})" .replace("q nan", "q n/a") +
                    f" | {cts(r)} | {ev(r)} | {'yes' if r.replicated else 'no'} | {link(r)} | {lim(r)} |")
hdr = ("| Target | TF | Tier | Expression change, tumour vs normal | Association with target (discovery; validation) | Cell types supporting (GSE308103 unless marked) | "
       "Regulatory evidence | Bulk replication | Editing links | Main limitations |\n|---|---|---|---|---|---|---|---|---|---|")
(f.OUT / "f10_candidate_table.md").write_text(hdr + "\n" + "\n".join(rows) + "\n")
print(len(rows), "rows")
