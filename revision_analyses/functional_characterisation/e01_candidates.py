#!/usr/bin/env python3
"""D-063 Workstream E (plan §6): integrated, evidence-classed candidate table for the R172 sites.
Base ranking: D-062 C4 (n05, 163 eligible). Adds A-D evidence. Evidence classes: 1 direct experimental, 2 independently
replicated observational, 3 computational prediction / non-lung binding overlap, 4 biological hypothesis, 5 unsupported.
Every R172 site carries the replicated decrease (class 2); 'convergent functional evidence' (amendment A4) requires >= 2
evidence types BEYOND the replicated decrease, at least one of class 1 or 2."""
import numpy as np, pandas as pd
import dlib as d

log = d.Log("e01"); t0 = d.now()
T = d.site_table()
C4 = pd.read_csv(d.D62 / "n05_C4_ranked_R172_eligible.tsv", sep="\t").set_index("site_id")
ev = pd.read_csv(d.D62 / "n03_C2_site_evidence.tsv.gz", sep="\t", index_col=0)
pri = pd.read_csv(d.D62 / "n06_prior_overlap_per_site.tsv.gz", sep="\t", index_col=0)
B = pd.read_csv(d.OUT / "b01_site_mirna.tsv.gz", sep="\t", index_col=0)
Bc = pd.read_csv(d.OUT / "b01_R172_candidates.tsv", sep="\t", index_col=0)
C = pd.read_csv(d.OUT / "c01_site_structure.tsv.gz", sep="\t", index_col=0)
O = pd.read_csv(d.OUT / "d01_site_rbp_overlap.tsv.gz", sep="\t", index_col=0)
PR = pd.read_csv(d.OUT / "d01_per_rbp.tsv", sep="\t"); enr = set(PR[(PR.set == "R172") & (PR.fdr < 0.05) & (PR.frac_set > PR.frac_matched)].rbp)
GA = pd.read_csv(d.OUT / "a01_gene_R172_GSE40419.tsv", sep="\t").set_index("gene_id")
RP = pd.read_csv(d.OUT / "a01_replication_R172.tsv", sep="\t").set_index("gene_id") if (d.OUT / "a01_replication_R172.tsv").stat().st_size > 5 else pd.DataFrame()
R = T[T.R172].copy()
R["gene_id0"] = R.gene_id1.str.split(".").str[0]
X = pd.DataFrame(index=R.index)
X["gene"] = R.gene; X["region"] = R.region; X["repeat"] = R.repeat_class; X["recoding_aa"] = R.vep_Amino_acids.where(R.recoding.astype(str) == "True", "")
X["rank_D062"] = C4["rank"].reindex(X.index); X["score_D062"] = C4.score.reindex(X.index)
for c in ("effect_discovery", "effect_GSE87340", "effect_GSE140343", "frac_pairs_lower_GSE87340", "frac_pairs_lower_GSE140343", "mean_level_N_GSE140343", "median_cov_GSE140343", "in_D061_panel"):
    X[c] = C4[c].reindex(X.index)
X["adar_evidence_D062"] = ev.evidence_class.reindex(X.index)
X["adar2_experimental"] = ev.adar2_experimental.reindex(X.index).fillna(False).astype(bool)
X["A_gene_rho_discovery"] = GA.rho.reindex(R.gene_id0).to_numpy(); X["A_gene_fdr_discovery"] = GA.fdr.reindex(R.gene_id0).to_numpy()
X["A_replicated_both"] = RP.replicated_both.reindex(R.gene_id0).fillna(False).to_numpy() if len(RP) else False
X["B_mirna_change"] = B.any_change.reindex(X.index)
X["B_gain"] = Bc.gain_mirnas.reindex(X.index).fillna(""); X["B_loss"] = Bc.loss_mirnas.reindex(X.index).fillna("")
X["B_conserved_change"] = B.any_conserved_change.reindex(X.index)
X["C_ppaired_ref_100"] = C.ppaired_ref_100.reindex(X.index); X["C_partner_ref_100"] = C.partner_ref_100.reindex(X.index)
X["C_ddG_ens_100"] = C.ddG_ens_100.reindex(X.index); X["C_inverted_alu_2kb"] = C.inverted_alu_2kb.reindex(X.index)
ov = O.reindex(X.index).fillna(0).astype(int)
X["D_eclip_rbps"] = ov.apply(lambda r: ";".join(sorted(c for c in ov.columns if r[c])), axis=1)
X["D_enriched_rbp_overlap"] = X.D_eclip_rbps.apply(lambda s: ";".join(sorted(set(s.split(";")) & enr)) if s else "")
pcols = [c for c in pri.columns if "L1_" in c and ("sig" in c or "q" in c.lower())][:2]
X["published_TCGA_L1"] = pri[pcols[0]].reindex(X.index) if pcols else np.nan

PUB_FUNCTION = {"COPA": "COPA I164V editing switches COPA function in hepatocellular carcinoma (Song 2021)"}


def classes(r):
    e = {"replicated decrease (2 cohorts)": 2}
    if r.adar2_experimental: e["ADAR2>ADAR1 overexpression substrate (HEK293)"] = 1
    if r.gene in PUB_FUNCTION and r.recoding_aa: e["published functional study (other cancer type)"] = 1
    if bool(r.A_replicated_both): e["replicated editing-expression association"] = 2
    if r.B_mirna_change == 1: e["predicted miRNA site change" + (" (conserved family)" if r.B_conserved_change == 1 else "")] = 3
    if r.D_enriched_rbp_overlap: e["eCLIP overlap, enriched RBP (non-lung cell lines)"] = 3
    if r.recoding_aa and not (r.gene in PUB_FUNCTION): e["recoding (consequence untested)"] = 4
    beyond = {k: v for k, v in e.items() if not k.startswith("replicated decrease")}
    conv = len(beyond) >= 2 and any(v <= 2 for v in beyond.values())
    return "; ".join(f"{k} [class {v}]" for k, v in e.items()), len(beyond), conv


cl = X.apply(classes, axis=1, result_type="expand"); X["evidence"] = cl[0]; X["n_evidence_beyond_decrease"] = cl[1]; X["convergent_evidence"] = cl[2]
X = X.sort_values(["convergent_evidence", "n_evidence_beyond_decrease", "score_D062"], ascending=[False, False, False])
X.insert(0, "rank_D063", np.arange(1, len(X) + 1))
X.to_csv(d.OUT / "e01_integrated_candidates_R172.tsv", sep="\t")
focus = ["COPA", "FLNB", "COG3", "GIPC1", "FMOD", "SRP9", "NIBAN1", "CFD", "EIF2AK2", "GTF2H3", "MDM4"]
F = X[X.gene.isin(focus)][["rank_D063", "rank_D062", "gene", "region", "recoding_aa", "effect_GSE87340", "effect_GSE140343", "evidence", "convergent_evidence", "in_D061_panel"]]
log("focus_candidates", F.reset_index().to_dict("records"))
log("convergent_evidence", X[X.convergent_evidence].gene.tolist())
log("top15", X.head(15)[["gene", "region", "recoding_aa", "n_evidence_beyond_decrease", "convergent_evidence"]].reset_index().to_dict("records"))
# SRP9 region check (GENCODE v50 / VEP)
srp = T[(T.gene == "SRP9") & (T.R172 | T.R420)][["region", "vep_Consequence", "vep_Amino_acids", "repeat_class"]]
log("SRP9_annotation", srp.reset_index().to_dict("records"))
log("panel_D061_not_in_R172", ["GTF2H3", "MDM4"])
log.save()
d.ledger("E", "P", "e01_candidates.py", "done", f"convergent evidence (not LUAD functional evidence): {X.convergent_evidence.sum()}; top3 {X.head(3).gene.tolist()}", "e01_integrated_candidates_R172.tsv", started=t0)
