#!/usr/bin/env python3
"""D-063 Workstream C (plan §4): local RNA structure with ViennaRNA (A->G approximates inosine).
Sites: R420 + matched background of R172 and R420. Windows +-50/100/200 nt (transcript-oriented genomic, contiguity assumed).
Long-range: inverted Alu partner within 2,000 nt (hg38 RepeatMasker Alu BED). Clusters: >=3 R172 sites within 500 nt."""
import os, sys
sys.path[:0] = [p for p in [__import__("os").environ.get("VIENNARNA_SITE")] if p]   # optional site dir of the ViennaRNA 2.8.0 Python bindings
import numpy as np, pandas as pd, pysam
from multiprocessing import Pool
import RNA
import dlib as d

log = d.Log("c01"); t0 = d.now()
T = d.site_table()
M = {k: pd.read_csv(d.OUT / f"a00_matched_{k}.tsv.gz", sep="\t") for k in ("R172", "R420")}
sites = sorted(set(T.index[T.R420]) | set(M["R172"].bg_site) | set(M["R420"].bg_site))
FLANKS = (50, 100, 200)
md = RNA.md(); md.temperature = 37.0


def fold_metrics(seq, c):
    fc = RNA.fold_compound(seq, md)
    s, mfe = fc.mfe(); fc.exp_params_rescale(mfe); _, ens = fc.pf()
    bpp = fc.bpp(); i = c + 1; n = len(seq)
    pp = sum(bpp[min(i, j)][max(i, j)] for j in range(1, n + 1) if j != i)
    pt = RNA.ptable(s); partner = pt[i]
    pb = seq[partner - 1] if partner > 0 else "."
    return mfe, ens, float(pp), pb


def work(sid):
    out = {"site_id": sid}
    try:
        for fl in FLANKS:
            w, c = d.oriented_window(sid, fl); w = w.replace("T", "U")
            if w[c] != "A": out["ref_not_A"] = True; return out
            e = w[:c] + "G" + w[c + 1:]
            m0, g0, p0, b0 = fold_metrics(w, c); m1, g1, p1, _ = fold_metrics(e, c)
            out.update({f"mfe_ref_{fl}": m0, f"ens_ref_{fl}": g0, f"ppaired_ref_{fl}": p0, f"partner_ref_{fl}": b0,
                        f"mfe_ed_{fl}": m1, f"ens_ed_{fl}": g1, f"ppaired_ed_{fl}": p1, f"ddG_ens_{fl}": g1 - g0, f"ddG_mfe_{fl}": m1 - m0})
        w, c = d.oriented_window(sid, 200); w = w.replace("T", "U")
        up = RNA.pfl_fold_up(w, 1, 150, 100); out["plfold_unpaired"] = float(up[c + 1][1])
    except Exception as ex:                                           # pragma: no cover
        out["error"] = repr(ex)
    return out


if __name__ == "__main__":
    log("viennarna", RNA.__version__); log("n_sites", len(sites))
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))) as pool:
        rows = pool.map(work, sites, chunksize=50)
    S = pd.DataFrame(rows).set_index("site_id")
    log("errors", int(S.get("error", pd.Series(dtype=object)).notna().sum())); log("ref_not_A", int(S.get("ref_not_A", pd.Series(dtype=object)).notna().sum()))
    # exon-boundary flag for exonic sites
    dist = T.dist_to_exon_boundary_nt.reindex(S.index).abs()
    for fl in FLANKS:
        S[f"boundary_within_{fl}"] = (T.reg5.reindex(S.index).isin(["UTR3", "CDS", "exon_nc"])) & (dist < fl)
        S[f"partnerC_{fl}"] = (S[f"partner_ref_{fl}"] == "C").astype(float)
        S[f"partnerU_{fl}"] = (S[f"partner_ref_{fl}"] == "U").astype(float)
    # long-range inverted Alu
    tb = pysam.TabixFile(str(d.REF / "ucsc_hg38/hg38.alu.bed.gz"))
    inv = {}
    for sid in S.index:
        chrom, pos, strand, _ = sid.split(":"); pos = int(pos)
        if not T.at[sid, "alu"]: inv[sid] = np.nan; continue
        recs = [r.split("\t") for r in tb.fetch(chrom, max(0, pos - 2300), pos + 2300)]
        host = [r for r in recs if int(r[1]) < pos <= int(r[2])]
        if not host: inv[sid] = np.nan; continue
        hs = host[0][4]; hb = (int(host[0][1]), int(host[0][2]))
        part = [r for r in recs if r[4] != hs and (int(r[1]), int(r[2])) != hb and
                min(abs(int(r[1]) - pos), abs(int(r[2]) - pos)) <= 2000 and int(r[2]) - int(r[1]) >= 100]
        inv[sid] = float(len(part) > 0)
    S["inverted_alu_2kb"] = pd.Series(inv)
    S.to_csv(d.OUT / "c01_site_structure.tsv.gz", sep="\t", compression="gzip")
    res = {}
    for k in ("R172", "R420"):
        res[k] = {}
        for fl in FLANKS:
            for col in (f"ppaired_ref_{fl}", f"partnerC_{fl}", f"ddG_ens_{fl}"):
                res[k][col] = d.set_test(S[col], T, k, M[k])
            # sensitivity excluding boundary-crossing windows
            keep = ~S[f"boundary_within_{fl}"]
            res[k][f"ppaired_ref_{fl}_noboundary"] = d.set_test(S[f"ppaired_ref_{fl}"].where(keep), T, k, M[k])
        res[k]["plfold_unpaired"] = d.set_test(S.plfold_unpaired, T, k, M[k])
        res[k]["inverted_alu_2kb"] = d.set_test(S.inverted_alu_2kb, T, k, M[k])
        res[k]["partnerU_100"] = d.set_test(S.partnerU_100, T, k, M[k])
    log("C_set_tests", res)
    # clusters: >=3 R172 sites within 500 nt (same chrom/strand)
    R = T[T.R172].copy(); R["chrom_"] = R.index.str.split(":").str[0]; R["pos_"] = R.index.str.split(":").str[1].astype(int)
    R["str_"] = R.index.str.split(":").str[2]
    clusters = []
    for (ch, st), g in R.groupby(["chrom_", "str_"]):
        p = g.sort_values("pos_"); arr = p.pos_.to_numpy(); ids = p.index.to_numpy(); i = 0
        while i < len(arr):
            j = i
            while j + 1 < len(arr) and arr[j + 1] - arr[i] <= 500: j += 1
            if j - i + 1 >= 3: clusters.append((ch, st, ids[i:j + 1])); i = j + 1
            else: i += 1
    rng = np.random.default_rng(d.SEED); crow = []
    for ch, st, ids in clusters:
        ps = [int(x.split(":")[1]) for x in ids]; a, b = min(ps) - 100, max(ps) + 100
        seq = d.fetch(ch, a - 1, b); offs = [p - a for p in ps]
        if st == "-": seq = d.revcomp(seq); offs = [len(seq) - 1 - o for o in offs]
        seq = seq.replace("T", "U")
        if any(seq[o] != "A" for o in offs): crow.append({"cluster": ids[0], "error": "ref_not_A"}); continue
        lv = np.nan_to_num(T.level_N140.reindex(ids).to_numpy(), nan=0.0)

        def ens(edits):
            s = list(seq)
            for o, e in zip(offs, edits):
                if e: s[o] = "G"
            fc = RNA.fold_compound("".join(s), md); _, m = fc.mfe(); fc.exp_params_rescale(m); return fc.pf()[1]
        g0 = ens([0] * len(offs)); g1 = ens([1] * len(offs))
        sto = [ens(rng.random(len(offs)) < lv) - g0 for _ in range(200)]
        crow.append({"cluster": f"{ch}:{a}-{b}:{st}", "gene": T.gene.get(ids[0]), "n_sites": len(ids), "length": len(seq),
                     "ens_unedited": g0, "ddG_fully_edited": g1 - g0, "ddG_observed_levels_median": float(np.median(sto)),
                     "ddG_observed_levels_q05": float(np.quantile(sto, 0.05)), "ddG_observed_levels_q95": float(np.quantile(sto, 0.95)),
                     "mean_level_normal": float(lv.mean())})
    C = pd.DataFrame(crow); C.to_csv(d.OUT / "c01_clusters.tsv", sep="\t", index=False)
    log("C_clusters", {"n": len(C), "genes": C.get("gene", pd.Series(dtype=object)).tolist()})
    log.save()
    r = res["R172"]
    d.ledger("C", "P", "c01_structure.py", "done",
             f"R172 ppaired100 {r['ppaired_ref_100']['observed']:.3f} vs {r['ppaired_ref_100']['null_mean']:.3f} p={r['ppaired_ref_100']['p_two_sided']:.3g}; "
             f"partnerC100 {r['partnerC_100']['observed']:.3f} vs {r['partnerC_100']['null_mean']:.3f} p={r['partnerC_100']['p_two_sided']:.3g}; "
             f"ddG100 p={r['ddG_ens_100']['p_two_sided']:.3g}; invAlu {r['inverted_alu_2kb']['observed']:.3f} vs {r['inverted_alu_2kb']['null_mean']:.3f}; clusters {len(C)}",
             "c01_*", started=t0)
