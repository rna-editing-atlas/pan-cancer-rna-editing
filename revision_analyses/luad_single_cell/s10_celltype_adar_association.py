#!/usr/bin/env python3
"""D-058 E4 (amendment B8, post hoc exploratory): across Maynard cell groups, does decrease-site editing track ADARB1 / ADAR expression?"""
import glob
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/luad_single_cell"
D = "data/intermediate/luad_singlecell_2026-11-20/maynard"
cells = pd.read_csv(OUT / "s06_cells_tier1.tsv", sep="\t", index_col=0); cells = cells[cells.qc_pass]
e3 = pd.read_csv(OUT / "e3_adar_expression_tier1.tsv", sep="\t"); e3 = e3[e3.cells >= 10]
fz = pd.read_csv(OUT / "s00_frozen_sites.tsv", sep="\t").set_index("site_id"); st = pd.read_csv(OUT / "s01_all_sites.tsv", sep="\t").set_index("site_id")
ex = pd.read_csv(OUT / "e2_site_exclusions_tier1_dd.tsv", sep="\t"); exk = set(zip(ex.patient, ex.site_id))
SETS = {"dec591": set(fz.index[fz.set == "decrease"]), "B0": set(st.index[st.set == "B0"]), "inc467": set(fz.index[fz.set == "increase"])}
c = pd.concat([pd.read_csv(f, sep="\t", usecols=["site_id", "cell", "A_dd", "G_dd"]) for f in glob.glob(D + "/*/site_counts.tsv.gz") if "TEST" not in f])
c = c[c.cell.isin(cells.index)].join(cells[["patient", "tissue", "group"]], on="cell")
c = c[[(p, s) not in exk for p, s in zip(c.patient, c.site_id)]]
g = c.groupby(["patient", "tissue", "group", "site_id"]).agg(A=("A_dd", "sum"), G=("G_dd", "sum"), n=("cell", "nunique")).reset_index()
g = g[(g.A + g.G >= 10) & (g.n >= 3)]
rows = []
for (p, t), h in e3.groupby(["patient", "tissue"]):
    grps = [x for x in h.group if x not in ("unassigned",)]
    if len(grps) < 4: continue
    for sn, ss in SETS.items():
        sub = g[(g.patient == p) & (g.tissue == t) & g.group.isin(grps) & g.site_id.isin(ss)]
        common = set.intersection(*[set(sub[sub.group == x].site_id) for x in grps])
        if len(common) < 10: rows.append({"patient": p, "tissue": t, "set": sn, "n_groups": len(grps), "common_sites": len(common)}); continue
        s2 = sub[sub.site_id.isin(common)].groupby("group")[["A", "G"]].sum(); idx = s2.G / (s2.A + s2.G)
        hh = h.set_index("group").loc[grps]
        for gene in ("ADARB1", "ADAR"):
            rows.append({"patient": p, "tissue": t, "set": sn, "gene": gene, "n_groups": len(grps), "common_sites": len(common),
                         "rho": stats.spearmanr(hh[f"{gene}_cpm"], idx.loc[grps])[0], **{f"idx_{x}": idx[x] for x in grps}, **{f"{gene}_{x}": hh.loc[x, f"{gene}_cpm"] for x in grps}})
R = pd.DataFrame(rows); R.to_csv(OUT / "e4_celltype_adar_association.tsv", sep="\t", index=False)
summ = []
for sn in SETS:
    for gene in ("ADARB1", "ADAR"):
        u = R[(R.set == sn) & (R.get("gene") == gene) & R.rho.notna()] if "gene" in R else R.iloc[0:0]
        if not len(u): continue
        rng = np.random.default_rng(20261120); b = [np.mean(rng.choice(u.rho.to_numpy(), len(u))) for _ in range(1000)]
        summ.append({"set": sn, "gene": gene, "units": len(u), "mean_rho": float(u.rho.mean()), "min_rho": float(u.rho.min()), "max_rho": float(u.rho.max()),
                     "boot_ci_low": float(np.percentile(b, 2.5)), "boot_ci_high": float(np.percentile(b, 97.5))})
S = pd.DataFrame(summ); S.to_csv(OUT / "e4_celltype_adar_association_summary.tsv", sep="\t", index=False)
print(R[["patient", "tissue", "set", "gene", "n_groups", "common_sites", "rho"]].round(3).to_string()); print(S.round(3).to_string())
