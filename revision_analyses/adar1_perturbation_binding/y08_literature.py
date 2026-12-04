#!/usr/bin/env python3
"""y08: candidate-specific literature check, F11R (Almeric et al., Funct Integr Genomics 2025; PMC12085317; spec §9).
Table S3 (supplementary DOCX, MOESM3) lists 7 F11R editing positions on hg19 (Annotatr hg19); Table S2 gives the F11R
RT-PCR primers. Positions are lifted with the UCSC chain (unique conversion required); primers are placed by exact
search of GRCh38 (+/- strand) around F11R. Output: y08_literature_F11R.tsv, y08_literature_summary.json."""
import json, subprocess, zipfile, re
import pandas as pd
from pyliftover import LiftOver
from ylib import OUT, EXT, D, SIF

lit = EXT / "literature_F11R"
xml = zipfile.ZipFile(lit / "10142_2025_1611_MOESM3_ESM.docx").read("word/document.xml").decode()
txt = re.sub(r"<[^>]+>", " ", re.sub(r"</w:p>", "\n", xml))
f11r = list(dict.fromkeys(int(p) for p in re.findall(r"chr1:(1609\d{5})", txt)))   # document repeats positions in a later table
prim = dict(re.findall(r"(F11R_[FR])\s+([ACGT]{15,})", re.sub(r"\s+", " ", txt)))
assert len(f11r) == 7 and set(prim) == {"F11R_F", "F11R_R"}, (f11r, prim)
lo = LiftOver(str(D / "reference/ucsc_liftover/hg19ToHg38.over.chain.gz"))
U = pd.read_csv(OUT / "y00_universe_U.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "C1", "S1", "SA", "REP", "gene_name"])
L = pd.read_csv(OUT / "y00_universe_L.tsv.gz", sep="\t", index_col=0, usecols=["site_id", "L_inc", "L_dec"])
rows = []
for p in f11r:
    r = lo.convert_coordinate("chr1", p - 1)
    uniq = len(r) == 1 and r[0][0] == "chr1"
    h38 = r[0][1] + 1 if uniq else None
    sid = f"chr1:{h38}:-:T>C" if uniq else None          # F11R is on the minus strand: A>G on transcript = T>C on +
    rows.append({"hg19_position": p, "liftover_unique": uniq, "hg38_position": h38, "hg38_site_id": sid if sid in U.index or sid in L.index else None,
                 "in_universe_U": sid in U.index, "in_universe_L": sid in L.index,
                 "C1": bool(U.C1.get(sid, False)), "S1": bool(U.S1.get(sid, False)), "SA": bool(U.SA.get(sid, False)), "REP": bool(U.REP.get(sid, False)),
                 "LUAD_candidate": bool(L.L_inc.get(sid, False) or L.L_dec.get(sid, False)), "source": "Almeric 2025 Table S3 (hg19)"})
T = pd.DataFrame(rows)
fa = D / "reference/genome/GRCh38.gencode_v50.primary.fa"; a0, a1 = 160985000, 161005000
seq = "".join(subprocess.run(["apptainer", "exec", "-B", str(D), SIF, "samtools", "faidx", str(fa), f"chr1:{a0}-{a1}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper()
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
hits = {}
for n, q in prim.items():
    h = [(a0 + i, "+") for i in range(len(seq)) if seq.startswith(q, i)] + [(a0 + i, "-") for i in range(len(seq)) if seq.startswith(rc(q), i)]
    assert len(h) == 1, (n, h); hits[n] = (h[0][0], h[0][0] + len(q) - 1, h[0][1])
amp = (min(v[0] for v in hits.values()), max(v[1] for v in hits.values()))
T["inside_rtpcr_amplicon_hg38"] = T.hg38_position.between(*amp)
T.to_csv(OUT / "y08_literature_F11R.tsv", sep="\t", index=False)
summ = {"primers_hg38": {k: list(v) for k, v in hits.items()}, "amplicon_hg38": f"chr1:{amp[0]}-{amp[1]}", "amplicon_length": amp[1] - amp[0] + 1,
        "sites": len(T), "liftover_unique": int(T.liftover_unique.sum()), "exact_match_to_project_sites": T.hg38_site_id.dropna().tolist(),
        "evidence_levels": {"exact_same_editing_coordinate": T.hg38_site_id.dropna().tolist(),
                            "note": "RIP-PCR used oligo-dT cDNA (transcript-level); ADAR1 knockdown lowered F11R editing in MCF7 (per-site values not reported in text)"}}
json.dump(summ, open(OUT / "y08_literature_summary.json", "w"), indent=1)
print(T.to_string()); print(json.dumps(summ, indent=1))
