"""Coordinate-level comparison of LUAD decrease sites with published LUAD site lists.

Specification (frozen before this script was run): docs/manuscript/luad_revision_2026-11-20/analysis/
prior_site_comparison_specification.md (commit 3c24bef). Follow-up exploration; descriptive only.
Outputs: results/luad_prior_site_comparison/prior_sites/.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import pysam
from pyliftover import LiftOver
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[2]
D = Path("data")
X = D / "external/prior_luad_sites_2026-11-20"
OUT = ROOT / "results/luad_prior_site_comparison/prior_sites"; OUT.mkdir(parents=True, exist_ok=True)
FA = pysam.FastaFile(str(D / "reference/genome/GRCh38.gencode_v50.primary.fa"))
LO = LiftOver(str(D / "reference/ucsc_liftover/hg19ToHg38.over.chain.gz"))
R49 = ROOT / "results/adjustment_reassessment"; FU = ROOT / "results/replication_audit"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def lift(chrom, pos1, strand):
    """1-based hg19 single base -> (chrom, 1-based GRCh38 pos, strand, reason)."""
    r = LO.convert_coordinate(chrom, int(pos1) - 1)
    if not r: return None, None, None, "unmapped"
    if len(r) > 1: return None, None, None, "multiple"
    c, p0, o, _ = r[0]
    if c != chrom: return None, None, None, "other_chromosome"
    s = strand if o == "+" else {"+": "-", "-": "+"}.get(strand, strand)
    return c, p0 + 1, s, "ok"


def base(c, p1):
    try: return FA.fetch(c, p1 - 1, p1).upper()
    except Exception: return "N"


# ---------------- this study ----------------
c2 = pd.read_csv(R49 / "candidate_assessment_C2_cancer_specific.tsv.gz", sep="\t")
luad = c2[c2.cancer == "LUAD"].copy()
assert len(luad) == 1058 and (luad.disc_effect < 0).sum() == 591
v = pd.read_csv(FU / "a01_validation_C2_primary.tsv.gz", sep="\t")
v = v[(v.cancer == "LUAD") & (v.model == "M0")] if "model" in v else v[v.cancer == "LUAD"]
v = v.drop_duplicates("site_id").set_index("site_id")
luad["testable"] = luad.site_id.map(v.val_LUAD_n.ge(10)).fillna(False).astype(bool)
luad["replicated"] = luad.site_id.map(v.replicated).fillna(False).astype(bool)
dec = luad[luad.disc_effect < 0]
assert dec.testable.sum() == 318 and dec.replicated.sum() == 196, (dec.testable.sum(), dec.replicated.sum())
pc = pd.read_csv(R49 / "r01_per_cancer_tests.tsv.gz", sep="\t")
pcl = pc[pc.cancer == "LUAD"].set_index("site_id")
key = lambda c, p, s: f"{c}:{int(p)}:{s}"
sid = luad.site_id.str.split(":", expand=True)
luad["key"] = [key(a, b, c) for a, b, c in zip(sid[0], sid[1], sid[2])]
u = pcl.index.to_series().str.split(":", expand=True)
univ = pd.DataFrame({"site_id": pcl.index, "key": [key(a, b, c) for a, b, c in zip(u[0], u[1], u[2])],
                     "effect": pcl.effect.values, "fdr": pcl.fdr_within_cancer.values})
univ_pos = {(k.rsplit(":", 1)[0]) for k in univ.key}

# ---------------- L1: Sharpnack 2018 Table S3 ----------------
s = pd.read_excel(X / "sharpnack2018_mmc1_TableS3.xlsx")
stat_cols = ["LUAD edit t-statistic", "LUAD edit tumor mean", "LUAD edit normal mean", "LUAD edit p-value", "LUAD edit BH q-value"]
g = s.groupby("EDIT Name")[stat_cols].nunique(dropna=False)
assert (g <= 1).all().all(), "site-level statistics differ across rows of one site"
l1 = s.drop_duplicates("EDIT Name")[["EDIT Name"] + stat_cols].copy()
parts = l1["EDIT Name"].str.split("|", expand=True)
l1["chrom19"], l1["pos19"], l1["region"], l1["gene"], l1["strand19"], l1["repeat"] = parts[0], parts[1].astype(int), parts[2], parts[3], parts[4], parts[5]
l1["diff"] = l1["LUAD edit tumor mean"] - l1["LUAD edit normal mean"]
l1["sig"] = l1["LUAD edit BH q-value"] < 0.05
l1["dir"] = np.sign(l1["diff"])
# Implementation note (2026-11-20, after the first run): 898 L1 sites have no LUAD tumour-normal statistics (NaN).
# They were not tested in L1 and are excluded from the L1 universe ("tested" = non-missing q value); the first run
# counted them as matched-but-not-significant and as t/mean sign disagreements (NaN != NaN). Rules otherwise unchanged.
l1["tested"] = l1["LUAD edit BH q-value"].notna() & l1["diff"].notna()
tsign = np.sign(l1["LUAD edit t-statistic"])
sign_disagree = int(((tsign != l1["dir"]) & l1.tested).sum())
lifted = [lift(c, p, st) for c, p, st in zip(l1.chrom19, l1.pos19, l1.strand19)]
l1["chrom"], l1["pos"], l1["strand"], l1["lift"] = zip(*lifted)
audit = {"L1_rows": int(len(s)), "L1_sites": int(len(l1)), "L1_sites_with_tumour_normal_test": int(l1.tested.sum()), "L1_sig_q05": int(l1.sig.sum()),
         "L1_sig_down": int((l1.sig & (l1.dir < 0)).sum()), "L1_sig_up": int((l1.sig & (l1.dir > 0)).sum()),
         "L1_t_vs_meandiff_sign_disagreements": sign_disagree,
         "L1_lift": l1["lift"].value_counts().to_dict(), "L1_strand_values": l1.strand19.value_counts().to_dict()}
ok = l1["lift"] == "ok"
exp = l1.strand.map({"+": "A", "-": "T"})


def conv_pass(shift):
    b = [base(c, p + shift) if o else "N" for c, p, o in zip(l1.chrom, l1.pos.fillna(0).astype(int), ok)]
    return (pd.Series(b, index=l1.index) == exp) & ok


passes = {sh: int(conv_pass(sh).sum()) for sh in (0, -1, 1)}
audit["L1_convention_pass_by_shift"] = passes
audit["L1_lifted"] = int(ok.sum())
frac0 = passes[0] / ok.sum()
audit["L1_convention_pass_fraction_shift0"] = round(float(frac0), 4)
gate_conv = frac0 >= 0.95
l1["base_ok"] = conv_pass(0)
audit["L1_lifted_base_ok_untested_excluded"] = int((l1.base_ok & ~l1.tested).sum())
l1u = l1[l1.base_ok & l1.tested].copy()
l1u["key"] = [key(c, p, st) for c, p, st in zip(l1u.chrom, l1u.pos.astype(int), l1u.strand)]
audit["L1_usable"] = int(len(l1u))

# ---------------- L3 controls (Han 2015) ----------------
h = pd.read_excel(X / "han2015_mmc3_TableS3.xlsx", sheet_name="Summary", header=1)
h = h[h.iloc[:, 0].astype(str).str.startswith("chr")]
ctrl = {}
for name in h.iloc[:, 0]:
    c, p, reg, gene, st = name.split("|")[:5]
    if gene not in ("COPA", "COG3", "AZIN1"): continue
    lc, lp, ls, why = lift(c, int(p), st)
    k = key(lc, lp, ls) if why == "ok" else None
    mine = luad[luad.key == k].site_id.tolist() if k else []
    inall = k in set(univ.key) if k else False
    ctrl[gene] = {"hg19": name, "grch38": k, "base": base(lc, lp) if k else None, "lift": why,
                  "in_LUAD_candidates": mine, "in_LUAD_eligible_universe": bool(inall)}
# expected sites of this study (from candidate table)
exp_ctrl = {g_: luad[luad.gene_name.astype(str).str.contains(rf"\b{g_}\b") & luad.recoding.astype(str).str.lower().isin(["true", "1", "yes"])].site_id.tolist() for g_ in ("COPA", "COG3")}
audit["L3_controls"] = ctrl; audit["this_study_recoding_COPA_COG3"] = exp_ctrl
gate_ctrl = all(ctrl.get(g_, {}).get("in_LUAD_candidates") for g_ in ("COPA", "COG3"))
audit["gate_convention"] = bool(gate_conv); audit["gate_controls"] = bool(gate_ctrl)

# ---------------- matching ----------------
l1k = l1u.set_index("key")
l1pos = {k.rsplit(":", 1)[0]: k for k in l1u.key}


def summarise(df, label):
    m = df[df.key.isin(l1k.index)]
    opp = df[~df.key.isin(l1k.index) & df.key.map(lambda k: k.rsplit(":", 1)[0] in l1pos)]
    ours = np.sign(m.disc_effect.values); theirs = l1k.loc[m.key, "dir"].values; sig = l1k.loc[m.key, "sig"].values
    agree = int((ours == theirs).sum()); n = int(len(m))
    ci = binomtest(agree, n).proportion_ci() if n else None
    return {"set": label, "n": int(len(df)), "in_L1_universe": n, "opposite_strand_position_match": int(len(opp)),
            "L1_sig": int(sig.sum()), "L1_sig_same_direction": int(((ours == theirs) & sig).sum()),
            "L1_sig_opposite_direction": int(((ours != theirs) & sig).sum()),
            "direction_agree_all_matched": agree, "direction_agree_fraction": round(agree / n, 3) if n else None,
            "agree_ci95_low": round(ci.low, 3) if n else None, "agree_ci95_high": round(ci.high, 3) if n else None}


inc = luad[luad.disc_effect > 0]
dec = luad[luad.disc_effect < 0]
rows = [summarise(dec, "LUAD decreases (591)"), summarise(dec[dec.testable], "testable decreases (318)"),
        summarise(dec[dec.replicated], "replicated decreases (196)"), summarise(inc, "LUAD increases (467)"),
        summarise(inc[inc.replicated], "replicated increases")]
summ = pd.DataFrame(rows)
summ.to_csv(OUT / "p01_overlap_summary.tsv", sep="\t", index=False)

# reverse view: L1 significant sites in this study's LUAD-eligible universe
uk = univ.set_index("key")
rv = []
for lab, sub in (("L1 significant decreases", l1u[l1u.sig & (l1u.dir < 0)]), ("L1 significant increases", l1u[l1u.sig & (l1u.dir > 0)]),
                 ("L1 all usable tested sites", l1u)):
    m = sub[sub.key.isin(uk.index)]
    ours = np.sign(uk.loc[m.key, "effect"].values); theirs = m.dir.values
    sig_ours = uk.loc[m.key, "fdr"].values < 0.05
    agree = int((ours == theirs).sum()); n = len(m)
    ci = binomtest(agree, n).proportion_ci() if n else None
    rv.append({"set": lab, "n": int(len(sub)), "in_LUAD_eligible_universe": int(n), "our_sign_agrees": agree,
               "agree_fraction": round(agree / n, 3) if n else None, "agree_ci95_low": round(ci.low, 3) if n else None,
               "agree_ci95_high": round(ci.high, 3) if n else None, "our_fdr05": int(sig_ours.sum()),
               "our_fdr05_same_direction": int((sig_ours & (ours == theirs)).sum()),
               "in_LUAD_candidates_591_decreases": int(m.key.isin(set(dec.key)).sum()),
               "in_LUAD_candidates_467_increases": int(m.key.isin(set(inc.key)).sum())})
pd.DataFrame(rv).to_csv(OUT / "p01_reverse_view.tsv", sep="\t", index=False)

# per-site table for the 591 decreases (+ increases) with L1 fields
cols = ["site_id", "gene_name", "region", "repeat_class", "recoding", "vep_Amino_acids", "disc_effect", "disc_dfrac", "testable", "replicated", "val_effect", "key"]
per = luad[cols].copy()
per["direction"] = np.where(per.disc_effect < 0, "decrease", "increase")
j = l1k[["EDIT Name", "LUAD edit tumor mean", "LUAD edit normal mean", "diff", "LUAD edit t-statistic", "LUAD edit BH q-value", "sig"]]
j.columns = ["L1_name_hg19", "L1_tumour_mean", "L1_normal_mean", "L1_diff", "L1_t", "L1_bh_q", "L1_sig"]
per = per.join(j, on="key"); per["L1_sig"] = per.L1_sig.fillna(False).astype(bool)
per["L1_status"] = np.select([per.L1_bh_q.isna(), per.L1_sig & (np.sign(per.L1_diff) == np.sign(per.disc_effect)),
                              per.L1_sig], ["not_in_L1", "L1_sig_same_direction", "L1_sig_opposite_direction"], "in_L1_not_sig")
per.drop(columns="key").sort_values(["direction", "site_id"]).to_csv(OUT / "p01_luad_candidates_vs_L1.tsv", sep="\t", index=False)

# ---------------- L2: Chan 2023 Table S1 (6 sites, hg19, no strand) ----------------
l2 = [("chr1", 225974568, "SRP9"), ("chr1", 62628525, "INADL"), ("chr11", 117073797, "TAGLN"), ("chr12", 69160465, "SLC35E3"),
      ("chr3", 93715457, "ARL13B"), ("chr5", 50037702, "PARP8")]
l2r = []
for c, p, gname in l2:
    r = LO.convert_coordinate(c, p - 1)
    lp = r[0][1] + 1 if r and len(r) == 1 else None
    pos = f"{c}:{lp}" if lp else None
    l2r.append({"gene": gname, "hg19": f"{c}:{p}", "grch38": pos, "base": base(c, lp) if lp else None,
                "in_LUAD_eligible_universe": bool(pos in univ_pos) if pos else False,
                "in_LUAD_candidates": luad[luad.key.str.rsplit(":", n=1).str[0] == pos].site_id.tolist() if pos else []})
audit["L2"] = l2r

# gene-level orientation only
audit["gene_overlap_591_vs_L1_sig_down_genes"] = int(len(set(dec.gene_name.dropna().astype(str)) & set(l1u[l1u.sig & (l1u.dir < 0)].gene)))
audit["interpretable"] = bool(gate_conv and gate_ctrl)
(OUT / "p01_audit.json").write_text(json.dumps(audit, indent=1, default=str))
print(json.dumps(audit, indent=1, default=str)); print(summ.to_string()); print(pd.DataFrame(rv).to_string())
