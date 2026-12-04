#!/usr/bin/env python3
"""D-062 C3: gene-level GO enrichment of genes hosting replicated decreases, against the GSE140343-testable editing-site universe,
with a stratified site-level permutation null (plan §4 C3). Gene assignment: single-gene sites only (multi-gene sites excluded and
counted). Strata: repeat (Alu / non-Alu) x region (CDS / UTR3 / intron / other) x normal-level decile x coverage decile.
Secondary (descriptive): unmatched gene-level Fisher test. Cell-type marker context (descriptive, same null)."""
import gzip, re, sys, warnings
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats as ss
import nlib as n
from nlib import v, fu, CAND, DECM

warnings.simplefilter("ignore", RuntimeWarning)
log = n.Log("n04"); t0 = n.now(); B = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
GO = n.D / "external/go_2026-11-26"
T = pd.read_csv(n.OUT / "n00_candidate_sets.tsv.gz", sep="\t", index_col=0)

# ------------------------------------------------------------------ testable universe and strata (GSE140343)
co0 = v.CohortData("GSE140343", sites=list(CAND.index)); U = list(co0.universe); del co0
co = v.CohortData("GSE140343", sites=U)
st = fu.stats_m0(co.dy()); st.index = co.sites; ok = (st.n >= fu.N_MIN).to_numpy()
ANN = pd.read_csv(n.D / "processed/annotation/discovery_sites.annot.tsv.gz", sep="\t", usecols=["site_id", "region", "repeat_class", "gene_name"]).set_index("site_id")
a = ANN.reindex(co.sites)
F = pd.DataFrame({"site_id": co.sites, "level_N": np.nanmean(np.where(co.mn, co.ln, np.nan), 1),
                  "cov": np.nanmedian(np.where((co.ct > 0) & (co.cn > 0), (co.ct + co.cn) / 2, np.nan), 1),
                  "rep": np.where(a.repeat_class.to_numpy() == "Alu", "Alu", "nonAlu"),
                  "reg": np.where(np.isin(a.region.to_numpy(), ["CDS", "UTR3", "intron"]), a.region.to_numpy(), "other"),
                  "gene": a.gene_name.to_numpy()})[ok].reset_index(drop=True)
del co
for c, q in (("level_N", "dl"), ("cov", "dc")):
    e = np.nanquantile(F[c], np.linspace(0, 1, 11)); F[q] = np.clip(np.searchsorted(e, F[c], side="right") - 1, 0, 9)
F["stratum"] = F.rep + "|" + F.reg + "|" + F.dl.astype(str) + "|" + F.dc.astype(str)
multi = F.gene.isna() | F.gene.fillna("").str.contains(";")
log("universe", {"testable_sites": len(F), "excluded_multi_or_no_gene": int(multi.sum())})
F = F[~multi].reset_index(drop=True)
genes = pd.Index(sorted(F.gene.unique())); gi = genes.get_indexer(F.gene)
log("universe_genes", len(genes))

# ------------------------------------------------------------------ GO (GAF + obo, true-path over is_a and part_of)
par, ns, name = {}, {}, {}
cur = None
for line in open(GO / "go-basic.obo"):
    line = line.strip()
    if line == "[Term]": cur = {"is_obsolete": False, "par": []}
    elif line.startswith("[") : cur = None
    elif cur is not None and line.startswith("id: "): cur["id"] = line[4:]
    elif cur is not None and line.startswith("name: "): cur["name"] = line[6:]
    elif cur is not None and line.startswith("namespace: "): cur["ns"] = line[11:]
    elif cur is not None and line.startswith("is_a: "): cur["par"].append(line[6:16])
    elif cur is not None and line.startswith("relationship: part_of "): cur["par"].append(line[22:32])
    elif cur is not None and line == "is_obsolete: true": cur["is_obsolete"] = True
    if cur is not None and "id" in cur and line == "":
        pass
    if cur is not None and "ns" in cur and "id" in cur:
        par[cur["id"]] = cur["par"]; ns[cur["id"]] = cur["ns"]; name[cur["id"]] = cur.get("name", "")
anc_cache = {}
def anc(t):
    if t in anc_cache: return anc_cache[t]
    s = {t}
    for p in par.get(t, []):
        if ns.get(p) == ns.get(t): s |= anc(p)
    anc_cache[t] = s; return s
sys.setrecursionlimit(10000)
ann = {}
with gzip.open(GO / "goa_human.gaf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("!"): continue
        f = line.rstrip("\n").split("\t")
        if "NOT" in f[3] or f[8] not in ("P", "F") or f[2] not in genes: continue
        ann.setdefault(f[2], set()).update(anc(f[4]))
log("genes_with_GO", len(ann))
term_genes = {}
for g, ts in ann.items():
    for t in ts: term_genes.setdefault(t, set()).add(g)
terms = [t for t, gs in term_genes.items() if ns.get(t) in ("biological_process", "molecular_function") and 10 <= len(gs) <= 500]
TM = sp.lil_matrix((len(genes), len(terms)), dtype=np.int32)
for j, t in enumerate(terms):
    for g in term_genes[t]: TM[genes.get_loc(g), j] = 1
TM = TM.tocsc(); log("terms_tested", {"BP": sum(ns[t] == "biological_process" for t in terms), "MF": sum(ns[t] == "molecular_function" for t in terms)})

# ------------------------------------------------------------------ observed sets and stratified permutation null
strata = F.stratum.to_numpy(); pools = {s: np.where(strata == s)[0] for s in np.unique(strata)}
rng = np.random.default_rng(n.SEED)
def analyse(tag, pos_ids):
    pos = np.where(F.site_id.isin(pos_ids))[0]
    obs_g = np.zeros(len(genes), bool); obs_g[gi[pos]] = True
    obs = np.asarray(TM.T @ obs_g.astype(np.int32)).ravel()
    cnt = pd.Series(strata[pos]).value_counts()
    null = np.zeros((B, len(terms)), np.int32); ng = np.zeros(B, int); chunk = 500
    for b0 in range(0, B, chunk):
        bb = min(chunk, B - b0); rows, cols = [], []
        for s, c in cnt.items():
            pl = pools[s]
            pick = pl[np.argsort(rng.random((bb, len(pl))), axis=1)[:, :c]] if c < len(pl) else np.tile(pl, (bb, 1))
            rows.append(np.repeat(np.arange(bb), pick.shape[1])); cols.append(gi[pick].ravel())
        G = sp.csr_matrix((np.ones(sum(len(r) for r in rows), np.int32), (np.concatenate(rows), np.concatenate(cols))), shape=(bb, len(genes)))
        G.data[:] = 1; G.sum_duplicates(); G.data[:] = 1
        ng[b0:b0 + bb] = np.asarray(G.sum(1)).ravel()
        null[b0:b0 + bb] = (G @ TM).toarray()
    p = ((null >= obs).sum(0) + 1) / (B + 1)
    R = pd.DataFrame({"term": terms, "name": [name[t] for t in terms], "ontology": [ns[t] for t in terms],
                      "universe_genes": np.asarray(TM.sum(0)).ravel(), "set_genes_in_term": obs, "null_mean": null.mean(0),
                      "fold_vs_null": obs / np.maximum(null.mean(0), 1e-9), "p_perm": p})
    R["bh_perm"] = np.nan
    for o in R.ontology.unique():
        k = R.ontology == o; R.loc[k, "bh_perm"] = fu.bh(R.loc[k, "p_perm"].to_numpy())
    # secondary: unmatched gene-level Fisher (hypergeometric upper tail)
    M_, N_ = len(genes), int(obs_g.sum())
    R["p_fisher_unmatched"] = ss.hypergeom.sf(obs - 1, M_, R.universe_genes, N_)
    R["bh_fisher_unmatched"] = np.nan
    for o in R.ontology.unique():
        k = R.ontology == o; R.loc[k, "bh_fisher_unmatched"] = fu.bh(R.loc[k, "p_fisher_unmatched"].to_numpy())
    R = R.sort_values("p_perm"); R.to_csv(n.OUT / f"n04_C3_GO_{tag}.tsv.gz", sep="\t", index=False, compression="gzip")
    # bias diagnostic: testable sites per gene, positive vs other universe genes
    spg = F.groupby("gene").size()
    diag = {"set_sites_in_universe": len(pos), "set_genes": N_, "null_genes_median": float(np.median(ng)), "null_genes_ci": np.percentile(ng, [2.5, 97.5]).tolist(),
            "p_fewer_or_equal_genes_than_null": float(((ng <= N_).sum() + 1) / (B + 1)),
            "sites_per_gene_positive_median": float(spg.reindex(genes[obs_g]).median()), "sites_per_gene_other_median": float(spg.reindex(genes[~obs_g]).median()),
            "terms_bh_perm_lt_0.05": int((R.bh_perm < 0.05).sum()), "terms_bh_fisher_unmatched_lt_0.05": int((R.bh_fisher_unmatched < 0.05).sum()),
            "top10_perm": R.head(10)[["term", "name", "set_genes_in_term", "null_mean", "p_perm", "bh_perm"]].round(5).to_dict("records")}
    return diag, null, obs_g

res = {}
for tag in ("R420", "R172"):
    res[tag], _, og = analyse(tag, T.index[T[f"in_{tag}"]]); log(f"C3_{tag}", res[tag])

# ------------------------------------------------------------------ cell-type marker context (descriptive; D-057/D-061 signature genes)
SIG = {"endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN", "capillary endothelial": "CA4 HPGD", "AT1": "AGER RTKN2 CLIC5 EMP2", "AT2": "SFTPC SFTPA1 SFTPA2 SFTPD LAMP3",
       "fibroblast": "COL1A1 COL1A2 DCN LUM PDGFRA", "smooth muscle/pericyte": "ACTA2 MYH11 DES CNN1 RGS5", "macrophage": "CD68 CD163 MARCO C1QA C1QB",
       "lymphocyte": "PTPRC CD3E MS4A1 CD79A NKG7 GZMB"}
pos420 = set(F.gene[F.site_id.isin(T.index[T.in_R420])])
res["celltype_marker_host_genes"] = {k: {"markers_in_universe": [g for g in s.split() if g in genes], "markers_hosting_R420": [g for g in s.split() if g in pos420]}
                                     for k, s in SIG.items()}
log("celltype_markers", res["celltype_marker_host_genes"])
log.save()
n.ledger("N04", "C3", "n04_c3_enrichment.py", "done",
         f"B={B}; R420 terms BH_perm<0.05: {res['R420']['terms_bh_perm_lt_0.05']} (unmatched Fisher {res['R420']['terms_bh_fisher_unmatched_lt_0.05']}); "
         f"R172: {res['R172']['terms_bh_perm_lt_0.05']} ({res['R172']['terms_bh_fisher_unmatched_lt_0.05']})", "n04_C3_GO_*.tsv.gz", started=t0)
