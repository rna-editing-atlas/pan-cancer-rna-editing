#!/usr/bin/env python3
"""ENCODE eCLIP overlap for replicated editing candidates (supporting annotation only; D-040).
Peaks: merged-replicate eCLIP peak files (GRCh38, K562 and HepG2) listed in external/encode_eclip/manifest.tsv
(MD5-verified here). Overlap criterion: the edited position lies inside a peak on the same strand (window = 0), and,
as a sensitivity variant, within +/-50 nt of a peak. Candidate sets: replicated cis sites, cis shortlist, the 39-site set.
Background: all sites tested for host-gene coupling, restricted to the same genomic region class (3'UTR), because RBP
occupancy differs by region. Outputs: per-RBP enrichment (Fisher exact, BH) and a per-candidate RBP list.
Overlap is NOT evidence that editing alters binding; HepG2/K562 are not the tissues analysed.
"""
import gzip, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parents[2]; D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(REPO / "data")))
E = D / "external/encode_eclip"; T = REPO / "results/tables"; OUT = T / "audit"
man = pd.read_csv(E / "manifest.tsv", sep="\t")
bad = [r.accession for r in man.itertuples() if not (E / f"{r.accession}.bed.gz").exists() or hashlib.md5((E / f"{r.accession}.bed.gz").read_bytes()).hexdigest() != r.md5]
print("files", len(man), "md5 failures", len(bad), bad[:5])
man = man[~man.accession.isin(bad)]

ann = pd.read_csv(D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "chrom", "pos", "region", "gene_name"]).set_index("site_id")
cis_all = pd.read_csv(T / "discovery/cis_host_coupling_all.tsv.gz", sep="\t", usecols=["site_id"]).site_id.unique()
sets = {"cis_replicated": set(pd.read_csv(T / "validation/cis_replicated_sites.tsv", sep="\t").site_id),
        "cis_shortlist": set(pd.read_csv(T / "discovery/cis_host_coupling_shortlist.tsv", sep="\t").site_id),
        "S_TN_39": set(pd.read_csv(T / "discovery/pancancer_editing_tn_adjusted_shared.tsv", sep="\t").site_id)}
allc = set().union(*sets.values())
uni = ann.loc[ann.index.intersection(set(cis_all) | allc)].copy()
uni["strand"] = uni.index.str.split(":").str[2]
uni = uni[uni.strand.isin(["+", "-"])]
print("universe sites", len(uni), uni.region.value_counts().to_dict())
grp = {k: (g.index.to_numpy(), g.pos.to_numpy()) for k, g in uni.groupby(["chrom", "strand"])}
pos_index = {s: i for i, s in enumerate(uni.index)}
H0 = np.zeros((len(man), len(uni)), bool); H50 = np.zeros_like(H0)
for fi, r in enumerate(man.itertuples()):
    pk = pd.read_csv(E / f"{r.accession}.bed.gz", sep="\t", header=None, usecols=[0, 1, 2, 5], names=["chrom", "start", "end", "strand"])
    for (ch, st), p in pk.groupby(["chrom", "strand"]):
        if (ch, st) not in grp:
            continue
        ids, pos = grp[(ch, st)]; p = p.sort_values("start"); s0 = p.start.to_numpy(); e0 = np.maximum.accumulate(p.end.to_numpy())
        for w, H in ((0, H0), (50, H50)):
            j = np.searchsorted(s0 - w, pos - 1, side="right") - 1          # last peak starting at or before the (0-based) position
            hit = (j >= 0) & (e0[np.clip(j, 0, len(e0) - 1)] + w > pos - 1)
            H[fi, [pos_index[i] for i in ids[hit]]] = True
man = man.reset_index(drop=True); man["label"] = man.target + "_" + man.cell
rows = []
for region in ("UTR3", "all"):
    U = np.ones(len(uni), bool) if region == "all" else (uni.region == region).to_numpy()
    for sname, sset in sets.items():
        cand = uni.index.isin(sset) & U; bg = U & ~uni.index.isin(allc)
        for w, H in ((0, H0), (50, H50)):
            anyc = H[:, cand].any(0); anyb = H[:, bg].any(0)
            o, p = stats.fisher_exact([[anyc.sum(), (~anyc).sum()], [anyb.sum(), (~anyb).sum()]])
            rows.append({"region": region, "set": sname, "window": w, "rbp": "ANY", "cand_hit": int(anyc.sum()), "cand_n": int(cand.sum()), "bg_hit": int(anyb.sum()), "bg_n": int(bg.sum()),
                         "cand_frac": anyc.mean() if cand.sum() else np.nan, "bg_frac": anyb.mean(), "odds_ratio": o, "p": p})
            for fi in range(len(man)):
                a_, b_ = int(H[fi, cand].sum()), int(H[fi, bg].sum())
                if a_ == 0:
                    continue
                o, p = stats.fisher_exact([[a_, cand.sum() - a_], [b_, bg.sum() - b_]], alternative="greater")
                rows.append({"region": region, "set": sname, "window": w, "rbp": man.label[fi], "cand_hit": a_, "cand_n": int(cand.sum()), "bg_hit": b_, "bg_n": int(bg.sum()),
                             "cand_frac": a_ / cand.sum(), "bg_frac": b_ / bg.sum(), "odds_ratio": o, "p": p})
R = pd.DataFrame(rows); R["fdr"] = np.nan
for k, g in R[R.rbp != "ANY"].groupby(["region", "set", "window"]):
    R.loc[g.index, "fdr"] = multipletests(g.p, method="fdr_bh")[1]
R.to_csv(OUT / "eclip_enrichment.tsv", sep="\t", index=False)
ci = np.where(uni.index.isin(allc))[0]
per = pd.DataFrame({"site_id": uni.index[ci], "gene_name": uni.gene_name.to_numpy()[ci], "region": uni.region.to_numpy()[ci],
                    "sets": [";".join(k for k, v in sets.items() if s in v) for s in uni.index[ci]],
                    "n_rbp_exact": H0[:, ci].sum(0), "rbps_exact": [";".join(sorted(man.label[H0[:, i]])) for i in ci],
                    "n_rbp_50nt": H50[:, ci].sum(0), "rbps_50nt": [";".join(sorted(man.label[H50[:, i]])) for i in ci]})
per.sort_values("n_rbp_exact", ascending=False).to_csv(OUT / "eclip_candidate_sites.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R[R.rbp == "ANY"].round(4).to_string(index=False))
print(R[(R.rbp != "ANY") & (R.fdr < 0.1)].sort_values("p").head(15).round(4).to_string(index=False))
print(per[per.gene_name.astype(str).str.contains("FAM118A|APOL1|FLNA|CTSS")].sort_values("gene_name")[["gene_name", "site_id", "n_rbp_exact", "rbps_exact", "n_rbp_50nt"]].to_string(index=False)[:3000])
