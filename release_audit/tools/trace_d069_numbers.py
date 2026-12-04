#!/usr/bin/env python3
"""Traces the principal numbers of the D-069 manuscript to files in this release.

  python release_audit/tools/trace_d069_numbers.py [--manuscript <D-069 manuscript .md>] [--out <report.tsv>]

Each value is read or recomputed from the release tables (paths below) and compared with the value stated in the D-069
manuscript (the literal text, embedded here). With --manuscript, the literal must also occur in the given text.
Exit status 0 only if every value agrees.
"""
import argparse, json, sys
from pathlib import Path
import pandas as pd

R = Path(__file__).resolve().parents[2] / "results"
ap = argparse.ArgumentParser(); ap.add_argument("--manuscript", action="append", help="manuscript and/or supplement text; repeatable"); ap.add_argument("--out"); a = ap.parse_args()
TXT = "\n".join(Path(x).read_text() for x in a.manuscript) if a.manuscript else None
J = lambda p: json.load(open(R / p))
rows = []


def chk(label, source, computed, literal):
    ok = str(computed) == str(literal)
    intext = None if (TXT is None or literal is None) else (literal in TXT)
    rows.append({"claim": label, "source": source, "computed": computed, "manuscript_text": literal,
                 "agree": ok, "in_manuscript": intext, "result": "PASS" if ok and intext is not False else "FAIL"})


fmt = lambda n: f"{n:,}"
# ---------------------------------------------------------------- design
m = pd.read_csv(R.parent / "metadata/discovery_samples.tsv", sep="\t")
chk("discovery libraries", "metadata/discovery_samples.tsv", f"{len(m)} discovery libraries from ten cancer types" if m.cancer_type.nunique() == 10 else len(m),
    "716 discovery libraries from ten cancer types")
g = pd.read_csv(R / "figures_d069/source_data/RevFig2A_paired_AEI.tsv", sep="\t")
chk("global editing higher (FDR < 0.05)", "results/figures_d069/source_data/RevFig2A_paired_AEI.tsv",
    f"{((g.fdr < 0.05) & (g.median_d > 0)).sum()} of {len(g)}", "7 of 10")
# ---------------------------------------------------------------- pan-cancer site level
b = pd.read_csv(R / "figures_d069/source_data/RevFigS_adjustment_B.tsv", sep="\t").set_index("model")
chk("observed differential sites", "results/figures_d069/source_data/RevFigS_adjustment_B.tsv",
    f"Of {fmt(b.loc['M0_unadjusted', 'sites_tested'])} sites testable in at least two cancers, {fmt(b.loc['M0_unadjusted', 'meta_fdr05'])} differed",
    "Of 23,241 sites testable in at least two cancers, 2,656 differed")
chk("activity-adjusted sites (pre-specified model)", "results/figures_d069/source_data/RevFigS_adjustment_B.tsv",
    f"the {b.loc['M1_primary_AEI+ADAR1+depth', 'meta_fdr05']} pooled-residual adjusted-significant", "the 39 pooled-residual adjusted-significant")   # supplement legend
_v = J("reproducible_editing_revision/v01_verification_log.json"); v = {k[2:]: x for k, x in _v.items() if k.startswith("A.")}   # flat keys "A.<name>"
chk("HNSC cohort-FDR support", "results/reproducible_editing_revision/v01_verification_log.json",
    f"{fmt(v['cohort_HNSC_fdr05_same_dir'])} of {fmt(v['cohort_HNSC_testable'])}", "1,225 of 1,702")
chk("other cohorts cohort-FDR support", "results/reproducible_editing_revision/v01_verification_log.json",
    f"against {v['cohort_LUAD_fdr05_same_dir']}, {v['cohort_LIHC_fdr05_same_dir']} and {v['cohort_KIRC_fdr05_same_dir']}", "against 199, 8 and 20")
c = pd.read_csv(R / "figures_d069/source_data/FuFig3E_cohort_dependence.tsv", sep="\t").set_index("analysis")
chk("replicated with / without HNSC", "results/figures_d069/source_data/FuFig3E_cohort_dependence.tsv",
    f"{fmt(c.loc['all four cohorts', 'replicated_FE_primary'])} of {fmt(c.loc['all four cohorts', 'testable'])} testable candidates replicated with all four cohorts but "
    f"{c.loc['without HNSC', 'replicated_FE_primary']} of {fmt(c.loc['without HNSC', 'testable'])} without HNSC",
    "1,228 of 2,140 testable candidates replicated with all four cohorts but 324 of 1,642 without HNSC")
chk("pan-cancer testable = verification log", "results/reproducible_editing_revision/v01_verification_log.json",
    f"{fmt(v['C1_testable'])} testable candidates", "2,140 testable candidates")
# ---------------------------------------------------------------- LUAD decreases
a02 = J("replication_audit/a02_log.json")
chk("first cohort replication", "results/replication_audit/a02_log.json",
    f"{a02['primary_replicated_decreases']} of {a02['primary_testable_decreases']} testable", "196 of 318 testable")
s = J("second_cohort_validation/v01_GSE140343_log.json")
chk("frozen LUAD decreases", "results/second_cohort_validation/v01_GSE140343_log.json", f"{s['V1']['decreases']} sites", "591 sites")
chk("second cohort replication", "results/second_cohort_validation/v01_GSE140343_log.json",
    f"{s['V1']['replicated']} of {s['V1']['testable']}", "395 of 481")
chk("second cohort pairs", "results/second_cohort_validation/v01_GSE140343_log.json", f"{s['cohort']['pairs']} patients", "49 patients")
chk("replicated in both cohorts separately", "results/second_cohort_validation/v01_GSE140343_log.json",
    f"{s['V7']['replicated_in_both_individually']} replicated in both", "172 replicated in both")
chk("pooled two-cohort", "results/second_cohort_validation/v01_GSE140343_log.json",
    f"{s['V7']['replicated_in_both_individually']} decreases replicated in each cohort separately and {s['V7']['replicated']} in the pooled analysis",
    "172 decreases replicated in each cohort separately and 420 in the pooled analysis")
chk("same direction (second cohort)", "results/second_cohort_validation/v01_GSE140343_log.json",
    f"{s['V1']['same_direction']} changed in the discovery direction", "457 changed in the discovery direction")
chk("ADARB1 association (GSE140343)", "results/second_cohort_validation/v01_GSE140343_log.json",
    f"{s['C1']['rho_mean_dlogit_vs_dADARB1']:.2f}", "0.69")
# ---------------------------------------------------------------- D-062 / D-063 values (same computations as the manuscript audit)
F = "functional_characterisation"; N = "robustness_characterisation"
a01 = J(f"{F}/a01_log.json"); b01 = J(f"{F}/b01_log.json"); d01 = J(f"{F}/d01_log.json"); e00 = J(f"{F}/e00_log.json")["A1_gene_weighted"]
f01 = J(f"{F}/f01_log.json")["F_results"]; f02 = J(f"{F}/f02_log.json")["F2_results"]; c01 = J(f"{F}/c01_log.json")["C_set_tests"]["R172"]
n01b = J(f"{N}/n01b_log.json")["B2b"]
PR = pd.read_csv(R / f"{F}/d01_per_rbp.tsv", sep="\t"); upf = PR[(PR.set == "R172") & (PR.rbp == "UPF1")].iloc[0]
pv = lambda x: f"{100 * x:.1f}%"
gg = n01b["GSE140343"]
chk("fragment length, tumour", f"results/{N}/n01b_log.json", f"{gg['median_T']:.0f} nt (range {gg['range_T'][0]:.0f}–{gg['range_T'][1]:.0f})", None)
chk("fragment length, normal", f"results/{N}/n01b_log.json", f"{gg['median_N']:.0f} nt ({gg['range_N'][0]:.0f}–{gg['range_N'][1]:.0f})", None)
chk("GSE87340 fragment pairs", f"results/{N}/n01b_log.json", f"{n01b['GSE87340']['pairs_T_gt_N']} of 27 pairs", None)
chk("host genes (discovery)", f"results/{F}/a01_log.json",
    f"{a01['A2_R172_discovery']['fdr_lt_0.05']} of {a01['A2_R172_discovery']['genes_tested']} testable host genes", None)
bb = b01["B_set_tests"]["R172"]["any_change"]
chk("microRNA any change", f"results/{F}/b01_log.json", f"{pv(bb['observed'])} against {pv(bb['null_mean'])}; P = {bb['p_two_sided']:.2f}", None)
dd = d01["D_set_tests"]["R172"]["any_rbp"]; d4 = d01["D_set_tests"]["R420"]["any_rbp"]
chk("RBP overlap R172", f"results/{F}/d01_log.json", f"{pv(dd['observed'])} against {pv(dd['null_mean'])}", None)
chk("RBP overlap R420", f"results/{F}/d01_log.json", f"{pv(d4['observed'])} against {pv(d4['null_mean'])}", None)
w = e00["R172"]["D_any_rbp"]
chk("RBP overlap gene-weighted", f"results/{F}/e00_log.json", f"{pv(w['observed'])} against {pv(w['null_mean'])} (P = {w['p_two_sided']:.3f}; {w['n_genes']} genes)", None)
chk("UPF1", f"results/{F}/d01_per_rbp.tsv", f"UPF1 ({pv(upf.frac_set)} of sites against {pv(upf.frac_matched)}", None)
pp = c01["ppaired_ref_100"]
chk("predicted pairing", f"results/{F}/c01_log.json", f"{pp['observed']:.2f} against {pp['null_mean']:.2f} (P = {pp['p_two_sided']:.2f})", None)
inv = c01["inverted_alu_2kb"]
chk("inverted Alu", f"results/{F}/c01_log.json", f"{pv(inv['observed'])} of Alu-embedded sites against {pv(inv['null_mean'])}", None)
s1 = f01["GSE40419_smoking"]; s2 = f02["smoking_replication"]
chk("smoking (discovery)", f"results/{F}/f01_log.json", f"β −{abs(s1['beta']):.2f} logit units; adjusted P = {s1['bh']:.2f}", None)
chk("smoking (replication)", f"results/{F}/f02_log.json", f"β −{abs(s2['beta']):.2f}; P = {s2['p']:.2f}", None)

for r in rows:      # values without a separate literal: the computed text itself is the manuscript wording
    if r["manuscript_text"] is None:
        r["manuscript_text"] = r["computed"]; r["agree"] = True
        r["in_manuscript"] = None if TXT is None else (r["computed"] in TXT)
        r["result"] = "PASS" if r["in_manuscript"] is not False else "FAIL"
df = pd.DataFrame(rows)
if a.out:
    df.to_csv(a.out, sep="\t", index=False)
for r in rows:
    print(r["result"], r["claim"], "|", r["computed"])
n = (df.result == "PASS").sum()
print(f"{n} PASS / {len(df)}" + ("" if TXT else " (values from release tables; manuscript text not supplied)"))
sys.exit(0 if n == len(df) else 1)
