#!/usr/bin/env python3
"""D-058 S00: freeze the D-057 LUAD site sets (coordinates + replication flags) BEFORE any single-cell outcome is read.
Reuses the D-057 qlib (and through it the D-051 fu_lib) unchanged; asserts the D-057 R1 gate (318 testable, 196 replicated)."""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "revision_analyses/luad_robustness"))
import qlib as q
from qlib import fu, CAND, DECM, LU, rep, cstats
OUT = ROOT / "results/luad_single_cell"; OUT.mkdir(parents=True, exist_ok=True)
co = fu.Cohort("validation", "LUAD", sites=list(CAND.index))
r = rep(cstats(co, "M0")).reindex(CAND.index)
testable = (r.val_cohorts_testable > 0).to_numpy(); repl = r.replicated.to_numpy().astype(bool)
assert int((testable & DECM).sum()) == 318 and int((repl & DECM).sum()) == 196, "D-057 R1 gate failed"
ids = CAND.index.to_series()
parts = ids.str.split(":", expand=True)
df = pd.DataFrame({"site_id": ids.values, "chrom": parts[0].values, "pos_1based": parts[1].astype(int).values,
                   "strand": parts[2].values, "change": parts[3].values,
                   "set": np.where(DECM, "decrease", "increase"), "val_testable": testable, "replicated_P": repl})
for c in ["gene_name", "region", "repeat_class", "rediportal_known", "disc_effect", "disc_pairs", "val_effect", "disc_mean_level_tumour", "disc_mean_level_normal"]:
    df[c] = LU[c].reindex(CAND.index).values
assert (LU.chrom.reindex(CAND.index).values == df.chrom.values).all() and (LU.pos.reindex(CAND.index).values == df.pos_1based.values).all()
df["genome_build"] = "GRCh38 (GENCODE v50, chr names); 1-based; strand = transcribed strand; change = reference(+)-strand base change (A>G for '+', T>C for '-')"
import pysam
fa = pysam.FastaFile(str(ROOT / "data/reference/genome/GRCh38.gencode_v50.primary.fa"))
df["ref_base_plus"] = [fa.fetch(c, p - 1, p).upper() for c, p in zip(df.chrom, df.pos_1based)]
assert ((df.strand == "+") == (df.ref_base_plus == "A")).all() and ((df.strand == "-") == (df.ref_base_plus == "T")).all(), "reference base check failed"
df.to_csv(OUT / "s00_frozen_sites.tsv", sep="\t", index=False)
h = hashlib.sha256(open(OUT / "s00_frozen_sites.tsv", "rb").read()).hexdigest()
summ = {"frozen_at_kst": time.strftime("%Y-%m-%d %H:%M:%S"), "sha256": h, "n_total": len(df),
        "decrease": int(DECM.sum()), "decrease_testable": int((testable & DECM).sum()), "decrease_replicated": int((repl & DECM).sum()),
        "increase": int((~DECM).sum()), "increase_testable": int((testable & ~DECM).sum()), "increase_replicated": int((repl & ~DECM).sum()),
        "strand_counts": df.strand.value_counts().to_dict(), "change_counts": df.change.value_counts().to_dict()}
json.dump(summ, open(OUT / "s00_freeze.json", "w"), indent=1); print(json.dumps(summ, indent=1))
