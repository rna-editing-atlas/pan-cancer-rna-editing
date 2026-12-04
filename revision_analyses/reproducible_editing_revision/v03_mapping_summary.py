#!/usr/bin/env python3
"""Summarise the mapping-ambiguity check (v02): per site, the fraction of its 14 windows (7 offsets x reference/edited
base) that align uniquely (NH = 1) to their own origin. ambiguous = < 50% unique-to-origin windows."""
from pathlib import Path
import pandas as pd, numpy as np
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/reproducible_editing_revision"; R49 = ROOT / "results/adjustment_reassessment"
W = Path("scratch/revision_2026-11-18/mapping")
rec = {}
for l in open(W / "win_Aligned.out.sam"):
    if l[0] == "@": continue
    f = l.split("\t"); q = f[0]; flag = int(f[1])
    if flag & 256: continue
    sid, start, kind = q.split("|"); nh = next((int(x[5:]) for x in f[11:] if x.startswith("NH:i:")), 0)
    ok = (not flag & 4) and nh == 1 and f[2] == sid.split(":")[0] and abs(int(f[3]) - int(start)) <= 5
    rec[q] = (sid, kind, ok, nh if not flag & 4 else 0)
df = pd.DataFrame(rec.values(), columns=["site_id", "kind", "unique_to_origin", "nh"])
g = df.groupby("site_id").agg(windows=("kind", "size"), frac_unique_to_origin=("unique_to_origin", "mean"), max_nh=("nh", "max"),
                               frac_unique_edited=("unique_to_origin", lambda x: x[df.loc[x.index, "kind"] == "alt"].mean()))
g["mapping_ambiguous"] = g.frac_unique_to_origin < 0.5
g.to_csv(OUT / "v03_mapping_ambiguity.tsv", sep="\t")
T = pd.read_csv(R49 / "candidate_assessment_C1.tsv.gz", sep="\t", index_col=0); T2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
sets = {"C1 candidates": T[T.in_C1_unadj_sig].index, "C1 replicated": T[T.in_C1_unadj_sig & T.M0v_val_class.isin(["strong", "fdr"])].index,
        "Shortlist A": T[T.shortlist == "A"].index, "Shortlist C": pd.Index(T2[T2.shortlist_C].site_id.unique()),
        "LUAD decreases": pd.Index(T2[(T2.cancer == "LUAD") & (T2.disc_effect < 0)].site_id), "Representative + references": pd.Index(pd.read_csv(OUT / "v01_representative_reliability.tsv", sep="\t").site_id)}
rows = [{"set": k, "sites": len(ix), "ambiguous": int(g.reindex(ix).mapping_ambiguous.sum()), "median_frac_unique": float(g.reindex(ix).frac_unique_to_origin.median()),
         "any_window_multimapping": int((g.reindex(ix).max_nh > 1).sum())} for k, ix in sets.items()]
S = pd.DataFrame(rows); S.to_csv(OUT / "v03_mapping_summary.tsv", sep="\t", index=False); print(S.to_string(index=False))
rep = pd.read_csv(OUT / "v01_representative_reliability.tsv", sep="\t").site_id
print(g.reindex(rep).to_string())
amb = g[g.mapping_ambiguous].index
print("ambiguous shortlist A:", T.loc[T.index.intersection(amb).intersection(T[T.shortlist == "A"].index), "gene_name"].tolist())
