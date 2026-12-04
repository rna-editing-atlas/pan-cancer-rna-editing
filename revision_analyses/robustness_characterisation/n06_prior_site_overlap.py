#!/usr/bin/env python3
"""D-062 Workstream A site-level overlap (plan §2.3-2.4, amendment A4). D-056 harmonisation rules unchanged
(specification in revision_analyses/luad_prior_site_comparison/p01_prior_site_comparison.py §4): lift hg19->GRCh38 (UCSC chain),
reference-base gate >=95% (forward-strand base A for '+', T for '-'; or the list's genomic reference allele), exact chromosome +
1-based position + strand match. Lists that fail their gate are reported and not interpreted. Descriptive only (no new family).
Lists: L1 Sharpnack 2018 (TCGA LUAD; reused D-056 lifted table), L4 CAeditome DifferentialResults LUAD (TCGA, hg38), L5 Peng 2017
Table S5/S4 (24 Chinese LUAD patients; per-patient hypo/hyper calls), L6 Chen KJ 2023 s004 (GSE40419 reuse; gains; NON-independent),
L7 Li Z 2026 VPS41 site, REDIportal v3 (catalogue). Also CAeditome ADARInformation LUAD (ADAR1/ADAR2 correlation; indirect, C2)."""
import re
import numpy as np, pandas as pd, pysam
from pyliftover import LiftOver
from scipy import stats as ss
import nlib as n
from nlib import fu

log = n.Log("n06"); t0 = n.now()
X = n.D / "external/prior_sites_2026-11-26"
FA = pysam.FastaFile(str(n.D / "reference/genome/GRCh38.gencode_v50.primary.fa"))
LO = LiftOver(str(n.D / "reference/ucsc_liftover/hg19ToHg38.over.chain.gz"))
T = pd.read_csv(n.OUT / "n00_candidate_sets.tsv.gz", sep="\t", index_col=0)
BG = pd.read_csv(n.V61 / "T1_background_effects.tsv.gz", sep="\t", index_col=0).index
PCT = pd.read_csv(n.ROOT / "results/adjustment_reassessment/r01_per_cancer_tests.tsv.gz", sep="\t")
ELIG = set(PCT[PCT.cancer == "LUAD"].site_id)                                       # LUAD-eligible discovery universe
key = lambda sid: ":".join(sid.split(":")[:3])                                       # chrom:pos:strand
SETS = {"R172": T.index[T.in_R172], "R420": T.index[T.in_R420], "D591": T.index[T.in_D591], "I467": T.index[T.candidate == "increase"],
        "background_testable": BG}
KEYS = {k: pd.Index([key(s) for s in v]) for k, v in SETS.items()}


def base(c, p):
    try: return FA.fetch(c, p - 1, p).upper()
    except Exception: return "N"


def lift(c, p1, s):
    r = LO.convert_coordinate(c, int(p1) - 1)
    if not r or len(r) > 1 or r[0][0] != c: return None
    c2, p0, o, _ = r[0]; return c2, p0 + 1, (s if o == "+" else {"+": "-", "-": "+"}.get(s, s))


def gate(df, tag):
    exp = np.where(df.strand == "+", "A", np.where(df.strand == "-", "T", "?"))
    got = np.array([base(c, p) for c, p in zip(df.chrom, df.pos)]); ok = got == exp
    frac = float(ok.mean()) if len(ok) else np.nan
    log(f"gate_{tag}", {"sites": int(len(ok)), "ref_base_pass": int(ok.sum()), "fraction": frac, "passes_95": bool(frac >= 0.95)})
    return df[ok].copy(), frac >= 0.95


rows, per_site = [], pd.DataFrame(index=T.index[T.in_D591 | (T.candidate == "increase")])

# ---------------------------------------------------------------- L1 Sharpnack 2018 (independent TCGA cohort; D-056 lifted table reused)
L1 = pd.read_csv(n.ROOT / "results/luad_prior_site_comparison/prior_sites/p01_luad_candidates_vs_L1.tsv", sep="\t").set_index("site_id")
per_site["L1_status"] = L1.L1_status.reindex(per_site.index); per_site["L1_diff"] = L1.L1_diff.reindex(per_site.index); per_site["L1_sig"] = L1.L1_sig.reindex(per_site.index)
for k in ("R172", "R420", "D591"):
    s = L1.reindex(SETS[k]); inu = s.L1_status.ne("not_in_L1") & s.L1_status.notna()
    sig = inu & s.L1_sig.fillna(False).astype(bool)
    agree = int((inu & (s.L1_diff < 0)).sum()); ci = ss.binomtest(agree, int(inu.sum())).proportion_ci(method="exact") if inu.sum() else None
    rows.append({"list": "L1 Sharpnack 2018 (TCGA LUAD; independent)", "set": k, "n": len(s), "in_list_universe": int(inu.sum()),
                 "list_significant_lower": int((sig & (s.L1_diff < 0)).sum()), "list_significant_higher": int((sig & (s.L1_diff > 0)).sum()),
                 "direction_agree_lower": agree, "agree_ci": [round(ci.low, 3), round(ci.high, 3)] if ci else None})

# ---------------------------------------------------------------- L4 CAeditome LUAD tumour vs normal (TCGA; hg38)
ca = pd.read_csv(X / "wu2023_caeditome/DifferentialResults.txt", sep="\t", na_values=["NA", "."])
ca = ca[ca.Cancer == "LUAD"].copy(); sp = ca.EditingInformation.str.split("_", expand=True)
ca["chrom"], ca["pos"], ca["strand"] = sp[0], sp[1].astype(int), sp[2]
log("L4_rows", {"LUAD_rows": len(ca), "with_P": int(ca.P.notna().sum()), "tumour_samples": ca.TumorSamples.mode().tolist(), "normal_samples": ca.NormalSamples.mode().tolist()})
ca, ok4 = gate(ca, "L4_CAeditome")
ca["k"] = ca.chrom + ":" + ca.pos.astype(str) + ":" + ca.strand
tested = ca[ca.P.notna()].copy(); tested["bh"] = fu.bh(tested.P.to_numpy()); tested["diff"] = tested.MeanTumor - tested.MeanNormal
tested = tested.drop_duplicates("k").set_index("k")
log("L4_tested", {"tested": len(tested), "bh_lt_0.05": int((tested.bh < 0.05).sum()), "lower": int(((tested.bh < 0.05) & (tested["diff"] < 0)).sum()),
                  "higher": int(((tested.bh < 0.05) & (tested["diff"] > 0)).sum())})
pk = pd.Index([key(s) for s in per_site.index])
per_site["L4_diff"] = tested["diff"].reindex(pk).to_numpy(); per_site["L4_bh"] = tested.bh.reindex(pk).to_numpy()
if ok4:
    for k in ("R172", "R420", "D591", "I467", "background_testable"):
        s = tested.reindex(KEYS[k]); inu = s.P.notna(); sig = inu & (s.bh < 0.05)
        exp_dir = 1 if k == "I467" else -1
        agree = int((inu & (np.sign(s["diff"]) == exp_dir)).sum()) if k != "background_testable" else int((inu & (s["diff"] < 0)).sum())
        ci = ss.binomtest(agree, int(inu.sum())).proportion_ci(method="exact") if inu.sum() else None
        rows.append({"list": "L4 CAeditome (TCGA LUAD; independent)", "set": k, "n": len(s), "in_list_universe": int(inu.sum()),
                     "list_significant_lower": int((sig & (s["diff"] < 0)).sum()), "list_significant_higher": int((sig & (s["diff"] > 0)).sum()),
                     "direction_agree_lower": agree, "agree_ci": [round(ci.low, 3), round(ci.high, 3)] if ci else None})

# ---------------------------------------------------------------- L5 Peng 2017 (per-patient hypo S5 / hyper S4; hg19)
def peng(sheet):
    d = pd.read_excel(X / "peng2017_luad_editome/extracted/oncotarget-08-11517-s002.xlsx", sheet_name=sheet, header=1)
    d = d[d["Editing type"].astype(str).str.replace(" ", "").isin(["A->G", "A>G", "AtoG"])].copy()
    d["strand"] = np.where(d["Referent allele"] == "A", "+", np.where(d["Referent allele"] == "T", "-", "?"))
    L = [lift(c, p, s) for c, p, s in zip(d.Chr, d.Start, d.strand)]
    d["ok"] = [x is not None for x in L]; d = d[d.ok].copy()
    d["chrom"], d["pos"], d["strand"] = [x[0] for x in L if x], [x[1] for x in L if x], [x[2] for x in L if x]
    return d
P5 = peng("Table S5"); P4 = peng("Table S4")
P5, ok5 = gate(P5, "L5_Peng_S5_hypo"); P4, ok4b = gate(P4, "L5_Peng_S4_hyper")
for d in (P5, P4): d["k"] = d.chrom + ":" + d.pos.astype(str) + ":" + d.strand
c5 = P5.groupby("k").size(); c4 = P4.groupby("k").size()
per_site["L5_hypo_patients"] = c5.reindex(pk).fillna(0).astype(int).to_numpy(); per_site["L5_hyper_patients"] = c4.reindex(pk).fillna(0).astype(int).to_numpy()
if ok5 and ok4b:
    for k in ("R172", "R420", "D591", "I467", "background_testable"):
        h = c5.reindex(KEYS[k]).fillna(0); y = c4.reindex(KEYS[k]).fillna(0)
        rows.append({"list": "L5 Peng 2017 (24 LUAD; per-patient calls; independent)", "set": k, "n": len(h),
                     "hypo_ge1_patient": int((h >= 1).sum()), "hypo_ge2_patients": int((h >= 2).sum()),
                     "hyper_ge1_patient": int((y >= 1).sum()), "hyper_ge2_patients": int((y >= 2).sum())})

# ---------------------------------------------------------------- L6 Chen KJ 2023 (GSE40419 reuse; gains only; NON-independent)
ch = pd.read_excel(X / "chen2023_rhoa_luad/extracted/MC-62-348-s004.xlsx", header=0)
ch.columns = [str(c).strip() for c in ch.columns]
ch["chr"] = "chr" + ch["chromosome"].astype(str); ch["strand"] = np.where(ch["base (DNA)"] == "A", "+", np.where(ch["base (DNA)"] == "T", "-", "?"))
L = [lift(c, p, s) for c, p, s in zip(ch.chr, ch["position (1-b)"], ch.strand)]; ch = ch[[x is not None for x in L]].copy()
ch["chrom"], ch["pos"], ch["strand"] = [x[0] for x in L if x], [x[1] for x in L if x], [x[2] for x in L if x]
ch, ok6 = gate(ch, "L6_Chen2023"); chk = set(ch.chrom + ":" + ch.pos.astype(str) + ":" + ch.strand)
per_site["L6_gain_listed"] = [k in chk for k in pk]
if ok6:
    for k in ("R172", "R420", "D591", "I467"):
        rows.append({"list": "L6 Chen KJ 2023 (GSE40419 reuse; tumour gains; NON-independent)", "set": k, "n": len(KEYS[k]),
                     "listed_as_tumour_gain": int(sum(x in chk for x in KEYS[k]))})

# ---------------------------------------------------------------- L7 Li Z 2026 VPS41 chr7:38764322 (GRCh38)
v = [s for s in ELIG if s.startswith("chr7:38764322:")]
cand = [s for s in T.index if s.startswith("chr7:38764322:")]
L7 = {"VPS41_in_LUAD_eligible_universe": v, "VPS41_in_candidates": cand,
      "VPS41_sets": {k: bool(len(cand) and cand[0] in set(SETS[k])) for k in ("R172", "R420", "D591")} if cand else None}
log("L7_VPS41", L7)

# ---------------------------------------------------------------- REDIportal (catalogue) summary from annotation
ANN = pd.read_csv(n.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "rediportal_known"]).set_index("site_id")
red = {k: [int(ANN.rediportal_known.reindex(v).fillna(False).astype(bool).sum()), len(v)] for k, v in SETS.items()}
log("REDIportal", red)

# ---------------------------------------------------------------- CAeditome ADAR correlation (indirect; C2 addition)
ai = pd.read_csv(X / "wu2023_caeditome/ADARInformation.txt", sep="\t", na_values=["."])
ai = ai[ai.Cancer == "LUAD"].copy(); sp = ai.RNAediting.str.split("_", expand=True); ai["k"] = sp[0] + ":" + sp[1] + ":" + sp[2]
ai = ai.drop_duplicates("k").set_index("k")
ad = []
for k in ("R172", "R420", "D591", "background_testable"):
    s = ai.reindex(KEYS[k])
    a2p = (s.ADAR2_CorR > 0).sum(); a1p = (s.ADAR1_CorR > 0).sum()
    ad.append({"set": k, "n": len(s), "listed": int(s.Cancer.notna().sum()), "ADAR2_correlated_positive": int(a2p), "ADAR1_correlated_positive": int(a1p)})
AD = pd.DataFrame(ad); AD.to_csv(n.OUT / "n06_caeditome_adar_correlation.tsv", sep="\t", index=False); log("CAeditome_ADAR", ad)

O = pd.DataFrame(rows); O.to_csv(n.OUT / "n06_prior_overlap_summary.tsv", sep="\t", index=False)
per_site = per_site.join(T[["gene_name", "candidate", "in_D591", "in_R420", "in_R172"]])
per_site["rediportal_known"] = ANN.rediportal_known.reindex(per_site.index).to_numpy()
per_site.to_csv(n.OUT / "n06_prior_overlap_per_site.tsv.gz", sep="\t", compression="gzip")
log("overlap", O.to_dict("records")); log.save()
n.ledger("N06", "A overlap (A4)", "n06_prior_site_overlap.py", "done", f"{len(O)} set x list rows; gates: L4 {ok4}, L5 {ok5 and ok4b}, L6 {ok6}",
         "n06_prior_overlap_summary.tsv; n06_prior_overlap_per_site.tsv.gz", started=t0)
