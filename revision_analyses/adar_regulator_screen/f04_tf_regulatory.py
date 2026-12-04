#!/usr/bin/env python3
"""D-059 Phase 2 regulatory evidence: R1 database (CollecTRI, TRRUST), R2 ENCODE ChIP clusters at promoters,
R3 JASPAR motif matches, R4 CollecTRI regulon activity (ULM; ADAR/ADARB1/ADARB2 removed from every regulon)."""
import gzip, re
import numpy as np, pandas as pd
import pysam
import flib as f

t0 = f.now(); log = f.Log("f04")
D1 = pd.read_csv(f.OUT / "f01_D1_discovery_tcga.tsv.gz", sep="\t")
TFS = sorted(set(D1.tf)); TG = f.TARGETS

# ---------------- R1 databases
co = pd.read_csv(f.TFR / "collectri_omnipath.tsv", sep="\t")
tr = pd.read_csv(f.TFR / "trrust_rawdata.human.tsv", sep="\t", header=None, names=["tf", "target", "mode", "pmid"])
r1 = []
for g in TG:
    for t in sorted(set(co[co.target_genesymbol == g].source_genesymbol) | set(tr[tr.target == g].tf)):
        r1.append(dict(target=g, tf=t, collectri=bool(((co.source_genesymbol == t) & (co.target_genesymbol == g)).any()),
                       trrust=bool(((tr.tf == t) & (tr.target == g)).any()),
                       trrust_mode=";".join(tr[(tr.tf == t) & (tr.target == g)]["mode"]),
                       pmids=";".join(tr[(tr.tf == t) & (tr.target == g)].pmid.astype(str))))
R1 = pd.DataFrame(r1); log("R1", R1.to_dict("records"))

# ---------------- promoter windows (GENCODE v50, protein-coding transcripts; -1000/+500 around TSS)
rows = []
with gzip.open(f.D / "reference/gencode_v50/gencode.v50.primary.sorted.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "transcript" or 'transcript_type "protein_coding"' not in p[8]:
            continue
        gname = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
        tss = int(p[3]) if p[6] == "+" else int(p[4])
        s, e = (tss - 1000, tss + 500) if p[6] == "+" else (tss - 500, tss + 1000)
        rows.append((p[0], max(0, s - 1), e, gname, p[6]))
P = pd.DataFrame(rows, columns=["chrom", "start", "end", "gene", "strand"]).drop_duplicates()
log("promoter_windows", {"genes": int(P.gene.nunique()), "windows": len(P), **{g: int((P.gene == g).sum()) for g in TG}})

# ---------------- R2 ENCODE TF ChIP clusters
E = pd.read_csv(f.TFR / "encRegTfbsClustered.txt.gz", sep="\t", header=None,
                names=["bin", "chrom", "start", "end", "tf", "score", "expCount", "expNums", "expScores"], usecols=range(9))
src = pd.read_csv(f.TFR / "encRegTfbsClusteredSources.txt.gz", sep="\t", header=None)
srcmap = dict(zip(src[0], src[2].str.split("+").str[0]))
log("ENCODE", {"clusters": len(E), "tfs": int(E.tf.nunique())})
bound_genes = {}       # tf -> set of genes whose promoter window overlaps a cluster of tf
tg_hits = []
for chrom, Pc in P.groupby("chrom"):
    Ec = E[E.chrom == chrom]
    if Ec.empty:
        continue
    o = np.argsort(Ec.start.to_numpy()); es = Ec.start.to_numpy()[o]; ee = Ec.end.to_numpy()[o]; et = Ec.tf.to_numpy()[o]; en = Ec.expNums.to_numpy()[o]
    maxlen = int((ee - es).max())
    for s, e, gname in zip(Pc.start, Pc.end, Pc.gene):
        lo = np.searchsorted(es, s - maxlen); hi = np.searchsorted(es, e)
        idx = np.arange(lo, hi); idx = idx[(ee[idx] > s) & (es[idx] < e)]
        for i in idx:
            bound_genes.setdefault(et[i], set()).add(gname)
            if gname in TG:
                cells = sorted({srcmap.get(int(x), "?") for x in str(en[i]).split(",") if x != ""})
                tg_hits.append(dict(target=gname, tf=et[i], chrom=chrom, start=int(es[i]), end=int(ee[i]), cell_types=";".join(cells)))
npc = P.gene.nunique()
R2 = pd.DataFrame(tg_hits).drop_duplicates()
R2s = R2.groupby(["target", "tf"]).agg(clusters=("start", "nunique"), cell_types=("cell_types", lambda s: ";".join(sorted(set(";".join(s).split(";")))))).reset_index()
R2s["frac_all_promoters_bound"] = [len(bound_genes.get(t, ())) / npc for t in R2s.tf]
R2s["ubiquitous_flag"] = R2s.frac_all_promoters_bound > 0.30
encode_tfs = sorted(E.tf.unique())
log("R2", {g: int((R2s.target == g).sum()) for g in TG})

# ---------------- R3 JASPAR motifs
fa = pysam.FastaFile(str(next((f.D / "reference/genome").glob("*.fa"))))
mot = []; cur = None
for line in open(f.TFR / "JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"):
    if line.startswith(">"):
        mid, name = line[1:].split()[:2]; cur = dict(id=mid, name=name, m=[]); mot.append(cur)
    elif line.strip():
        cur["m"].append([float(x) for x in re.findall(r"[-\d.]+", line.split("[", 1)[1])])
comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def pthresh(lo, bg, p=1e-4, res=100):
    """score threshold for P(score >= thr) <= p under iid background bg, by exact convolution of integer-scaled scores."""
    S = np.round(lo * res).astype(int); mn = S.min(1); off = -mn.sum()
    dist = np.zeros(1); dist[0] = 1.0; base = 0
    for i in range(S.shape[0]):
        lo_i = S[i] - S[i].min(); width = lo_i.max() + 1
        nd = np.zeros(len(dist) + width - 1)
        for b in range(4):
            nd[lo_i[b]:lo_i[b] + len(dist)] += dist * bg[b]
        dist = nd; base += S[i].min()
    tail = np.cumsum(dist[::-1])[::-1]
    k = np.argmax(tail <= p) if (tail <= p).any() else len(dist) - 1
    return (k + base) / res


r3 = []
for g in TG:
    Pg = P[P.gene == g]
    seqs = [fa.fetch(c, int(s), int(e)).upper() for c, s, e in zip(Pg.chrom, Pg.start, Pg.end)]
    allseq = "".join(seqs); bg = np.array([allseq.count(b) for b in "ACGT"], float) + 1; bg /= bg.sum()
    enc = {"A": 0, "C": 1, "G": 2, "T": 3}
    for M_ in mot:
        pfm = np.array(M_["m"]).T + 0.8 * bg       # positions x 4, pseudocount
        ppm = pfm / pfm.sum(1, keepdims=True); lo = np.log2(ppm / bg)
        thr = pthresh(lo, bg)
        L = lo.shape[0]; best = -np.inf; nhit = 0
        rc = lo[::-1, ::-1]
        for sq in set(seqs):
            a = np.array([enc.get(c, -1) for c in sq])
            if len(a) < L:
                continue
            W = np.lib.stride_tricks.sliding_window_view(a, L)
            ok = (W >= 0).all(1)
            Wc = np.where(W < 0, 0, W)
            sf = lo[np.arange(L), Wc].sum(1); sr = rc[np.arange(L), Wc].sum(1)
            sc = np.where(ok, np.maximum(sf, sr), -np.inf)
            best = max(best, sc.max()); nhit += int((sc >= thr).sum())
        for tfname in M_["name"].upper().split("::"):
            r3.append(dict(target=g, tf=tfname, motif=M_["id"], motif_name=M_["name"], threshold=thr, best=best, hits=nhit))
R3 = pd.DataFrame(r3)
R3s = R3.groupby(["target", "tf"]).agg(motif_hits=("hits", "sum"), motifs=("motif", lambda s: ";".join(sorted(set(s))))).reset_index()
R3s["motif_match"] = R3s.motif_hits > 0
jaspar_tfs = sorted(set(R3.tf))
log("R3", {g: {"tfs_with_motif": int(((R3s.target == g)).sum()), "with_match": int(((R3s.target == g) & R3s.motif_match).sum())} for g in TG})

# ---------------- R4 regulon activity (ULM) in TCGA tumours
C, Lx, lib = f.load_tcga_luad()
cov = pd.read_csv(f.OUT / "f01_tcga_covariates.tsv", sep="\t", index_col=0)
pcs = pd.read_csv(f.OUT / "f01_tcga_expression_pcs.tsv", sep="\t", index_col=0)
cc = pcs.index.tolist()
cpm = np.power(2.0, Lx[cc]) - 1
EG = cpm.index[(cpm >= 1).mean(1) >= 0.20]
Y = Lx.loc[EG, cc]; Yz = Y.sub(Y.mean(1), axis=0).div(Y.std(1).replace(0, 1), axis=0)
genes = Yz.index; gidx = {g: i for i, g in enumerate(genes)}
co["mor"] = np.where(co.consensus_inhibition & ~co.consensus_stimulation, -1.0, 1.0)
reg = co[~co.target_genesymbol.isin(TG)]
act = {}; nt = {}
Ym = Yz.to_numpy()
for t, sub in reg.groupby("source_genesymbol"):
    w = np.zeros(len(genes))
    for tg_, m_ in zip(sub.target_genesymbol, sub.mor):
        if tg_ in gidx:
            w[gidx[tg_]] = m_
    k = int((w != 0).sum())
    if k < 10:
        continue
    wc = w - w.mean(); sxx = (wc ** 2).sum()
    yc = Ym - Ym.mean(0)
    b = wc @ yc / sxx
    resid = yc - np.outer(wc, b)
    se = np.sqrt((resid ** 2).sum(0) / (len(w) - 2) / sxx)
    act[t] = b / se; nt[t] = k
A = pd.DataFrame(act, index=cc)
base = cov.loc[cc, ["purity"] + list(f.SIG) + ["log10_lib", "sex", "age"]].to_numpy(float)
Z = np.column_stack([base, pcs.iloc[:, :10].to_numpy()])
r4 = []
for g in TG:
    y = Lx.loc[g, cc].to_numpy(float)
    for t in A.columns:
        b, se, p, n = f.ols_hc3(y, A[t].to_numpy(), Z)
        b0, _, p0, _ = f.ols_hc3(y, A[t].to_numpy(), base)
        r4.append(dict(target=g, tf=t, regulon_targets=nt[t], act_beta=b, act_p=p, act_beta_K0=b0, act_p_K0=p0))
R4 = pd.DataFrame(r4)
for g in TG:
    m = R4.target == g; R4.loc[m, "act_fdr"] = f.bh(R4.loc[m, "act_p"])
A.to_csv(f.OUT / "f04_R4_tcga_regulon_activity.tsv.gz", sep="\t", compression="gzip")
log("R4", {"tfs_with_regulon_ge10": int(A.shape[1]), **{g: int(((R4.target == g) & (R4.act_fdr < 0.05)).sum()) for g in TG}})

# ---------------- assemble
M = D1[["target", "tf"]].copy()
M = M.merge(R1, on=["target", "tf"], how="left").merge(R2s, on=["target", "tf"], how="left").merge(R3s, on=["target", "tf"], how="left").merge(R4, on=["target", "tf"], how="left")
M["collectri"] = M.collectri.fillna(False).astype(bool); M["trrust"] = M.trrust.fillna(False).astype(bool)
M["R1_database"] = M.collectri | M.trrust
M["R2_chip"] = M.clusters.fillna(0) > 0
M["R2_assayed"] = M.tf.isin(encode_tfs)
M["R3_motif"] = M.motif_match.fillna(False).astype(bool)
M["R3_has_motif"] = M.tf.isin(jaspar_tfs)
M["R4_assessable"] = M.act_beta.notna()
M.to_csv(f.OUT / "f04_regulatory_evidence.tsv.gz", sep="\t", index=False, compression="gzip")
R2.to_csv(f.OUT / "f04_R2_encode_clusters_at_targets.tsv", sep="\t", index=False)
R3.to_csv(f.OUT / "f04_R3_jaspar_scan.tsv.gz", sep="\t", index=False, compression="gzip")
log("coverage", {"tfs": len(TFS), "encode_assayed": int(M.drop_duplicates("tf").R2_assayed.sum()), "jaspar_motif": int(M.drop_duplicates("tf").R3_has_motif.sum()),
                 "regulon_ge10": int(M.drop_duplicates("tf").R4_assessable.sum())})
log.save()
f.ledger("F04", "Phase 2 regulatory evidence R1-R4", "f04_tf_regulatory.py", "done",
         f"R1 edges {len(R1)}; R2 TF-target pairs {len(R2s)}; R3 matches {int(R3s.motif_match.sum())}; R4 regulons {A.shape[1]}",
         "f04_regulatory_evidence.tsv.gz; f04_R2_*; f04_R3_*; f04_R4_*", started=t0)
