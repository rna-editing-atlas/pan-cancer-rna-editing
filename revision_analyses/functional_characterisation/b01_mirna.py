#!/usr/bin/env python3
"""D-063 Workstream B (plan §3): canonical miRNA site gain/loss created by A->I (approximated as A->G) at 3'UTR sites.
miRNAs: miRBase mature human sequences; 'MirGeneDB-supported' if the seed (nt 2-8) matches a MirGeneDB 2.1 mature seed;
'expressed' if median RPM >= 10 in TCGA-LUAD primary tumours (-01) or solid normals (-11) (Xena legacy miRNA_HiSeq_gene,
log2(RPM+1)). Conservation: TargetScan 8 'Family Conservation?' >= 2 (broadly conserved) by MIMAT accession.
Not available: miRTarBase (TLS failure from this host), AGO-CLIP (no small processed file) -> recorded."""
import numpy as np, pandas as pd
import dlib as d

log = d.Log("b01"); t0 = d.now()
T = d.site_table()
FL = 10
# ---- miRNA catalogue
seqs = {}; name = None
for line in open(d.EXT / "mirbase_mature.fa"):
    if line.startswith(">"):
        f = line[1:].split(); name = (f[0], f[1]) if f[0].startswith("hsa-") else None
    elif name: seqs[name] = line.strip().upper().replace("T", "U")
mir = pd.DataFrame([(k[0], k[1], s) for k, s in seqs.items()], columns=["mirna", "mimat", "seq"])
mgdb = set()
for line in open(d.v.D / "external/mirna/mirgenedb_hsa_mature.fa"):
    if not line.startswith(">"): mgdb.add(line.strip().upper().replace("T", "U")[1:8])
mir["seed"] = mir.seq.str[1:8]; mir["mirgenedb"] = mir.seed.isin(mgdb)
X = pd.read_csv(d.EXT / "TCGA.LUAD.miRNA_HiSeq_gene.gz", sep="\t", index_col=0)
tum = [c for c in X.columns if c.endswith("-01")]; nor = [c for c in X.columns if c.endswith("-11")]
rpm = (2 ** X.fillna(0) - 1)
mir["rpm_med_T"] = rpm[tum].median(1).reindex(mir.mimat).to_numpy(); mir["rpm_med_N"] = rpm[nor].median(1).reindex(mir.mimat).to_numpy()
mir["expressed"] = (mir.rpm_med_T.fillna(0) >= 10) | (mir.rpm_med_N.fillna(0) >= 10)
TS = pd.read_csv(d.EXT / "miR_Family_Info.txt", sep="\t"); TS = TS[TS["Species ID"] == 9606]
cons = TS.set_index("MiRBase Accession")["Family Conservation?"]; cons = cons[~cons.index.duplicated()]
mir["ts_conservation"] = cons.reindex(mir.mimat).to_numpy(); mir["conserved"] = mir.ts_conservation >= 2
log("mirna_catalogue", {"miRBase_hsa_mature": len(mir), "tcga_tumours": len(tum), "tcga_normals": len(nor),
                        "expressed": int(mir.expressed.sum()), "expressed_mirgenedb": int((mir.expressed & mir.mirgenedb).sum()),
                        "expressed_conserved": int((mir.expressed & mir.conserved).sum())})
mir.to_csv(d.OUT / "b01_mirna_catalogue.tsv", sep="\t", index=False)
USE = mir[mir.expressed & mir.mirgenedb].copy()


def rc(s): return s[::-1].translate(str.maketrans("ACGU", "UGCA"))


fam = USE.groupby("seed").agg(mirnas=("mirna", lambda x: ",".join(sorted(x))), conserved=("conserved", "any"),
                              rpm=("rpm_med_T", "max")).reset_index()
fam["m8"] = fam.seed  # seed = nt 2-8
SITES = {}  # seed -> list of (type, rank, motif)
for s in fam.seed:
    c7m8 = rc(s); c6 = rc(s[:6])
    SITES[s] = [("8mer", 3, c7m8 + "A"), ("7mer-m8", 2, c7m8), ("7mer-A1", 1, c6 + "A")]


def best_types(w, centre):
    """For each seed family: best canonical site type whose match covers the centre position. Returns dict seed->rank."""
    out = {}
    for s, lst in SITES.items():
        best = 0
        for _, rk, motif in lst:
            L = len(motif); st = w.find(motif, max(0, centre - L + 1))
            while st != -1 and st <= centre:
                if st + L - 1 >= centre: best = max(best, rk); break
                st = w.find(motif, st + 1)
        if best: out[s] = best
    return out


elig = T[(T.reg5 == "UTR3") & (T.dist_to_exon_boundary_nt.fillna(0).abs() >= FL)]
rows = []; bad = 0
for sid in elig.index:
    w, cidx = d.oriented_window(sid, FL); w = w.replace("T", "U")
    if w[cidx] != "A": bad += 1; continue
    we = w[:cidx] + "G" + w[cidx + 1:]
    bu = best_types(w, cidx); be = best_types(we, cidx)
    gain = [s for s in be if be[s] > bu.get(s, 0) and bu.get(s, 0) == 0]
    loss = [s for s in bu if bu[s] > be.get(s, 0) and be.get(s, 0) == 0]
    down = [s for s in bu if 0 < be.get(s, 0) < bu[s]]
    rows.append({"site_id": sid, "window_ref": w, "n_gain": len(gain), "n_loss": len(loss), "n_type_change": len(down),
                 "any_change": int(bool(gain or loss)), "gain_seeds": ",".join(gain), "loss_seeds": ",".join(loss),
                 "gain_conserved": int(any(fam.set_index("seed").conserved.get(s, False) for s in gain)),
                 "loss_conserved": int(any(fam.set_index("seed").conserved.get(s, False) for s in loss))})
B = pd.DataFrame(rows).set_index("site_id")
log("orientation_gate", {"eligible": len(elig), "ref_not_A": bad})
assert bad == 0, "orientation gate failed"
B["any_conserved_change"] = ((B.gain_conserved + B.loss_conserved) > 0).astype(int)
_has = lambda s: s.reindex(B.index).astype(str).str.strip().replace({"nan": "", "-": "", "0": "", "None": ""}).ne("")
B["sa2_seed_change"] = (_has(T.UTR3_seed_sites_gained) | _has(T.UTR3_seed_sites_lost)).astype(int)   # SA2 list incl. 6mer (cross-check)
B.to_csv(d.OUT / "b01_site_mirna.tsv.gz", sep="\t", compression="gzip")
res = {}
for k in ("R172", "R420"):
    M = pd.read_csv(d.OUT / f"a00_matched_{k}.tsv.gz", sep="\t")
    res[k] = {}
    for col in ("any_change", "n_gain", "n_loss", "any_conserved_change", "sa2_seed_change"):
        vals = B[col].astype(float)
        res[k][col] = d.set_test(vals, T, k, M)
    sub = B[B.index.isin(T.index[T[k]])]
    res[k]["set_sites_with_gain"] = int((sub.n_gain > 0).sum()); res[k]["set_sites_with_loss"] = int((sub.n_loss > 0).sum())
    res[k]["eligible_set_sites"] = len(sub)
log("B_set_tests", res)
# candidate list: R172 sites with a conserved, expressed miRNA site change
fi = fam.set_index("seed")
cand = B[B.index.isin(T.index[T.R172]) & (B.any_change == 1)].copy()
cand["gene"] = T.gene.reindex(cand.index)
cand["gain_mirnas"] = cand.gain_seeds.apply(lambda x: ";".join(fi.mirnas.get(s, "") for s in x.split(",") if s))
cand["loss_mirnas"] = cand.loss_seeds.apply(lambda x: ";".join(fi.mirnas.get(s, "") for s in x.split(",") if s))
cand.drop(columns=["window_ref"]).to_csv(d.OUT / "b01_R172_candidates.tsv", sep="\t")
log("B_R172_candidates", {"sites": len(cand), "with_conserved": int(cand.any_conserved_change.sum()), "genes": sorted(cand.gene.unique().tolist())[:40]})
log("not_done", {"miRTarBase": "TLS handshake failure from analysis host (curl exit 35), 2026-11-26; not bypassed",
                 "AGO_CLIP": "no small processed AGO-CLIP peak file locally; POSTAR3 bulk unverified (D-0xx); not acquired",
                 "affinity_model": "site type used as affinity proxy; no biochemical (McGeary) model run"})
log.save()
d.ledger("B", "P", "b01_mirna.py", "done", f"R172 any_change {res['R172']['any_change']['observed']:.3f} vs {res['R172']['any_change']['null_mean']:.3f} p={res['R172']['any_change']['p_two_sided']:.3g}; "
         f"R420 {res['R420']['any_change']['observed']:.3f} vs {res['R420']['any_change']['null_mean']:.3f} p={res['R420']['any_change']['p_two_sided']:.3g}", "b01_*", started=t0)
