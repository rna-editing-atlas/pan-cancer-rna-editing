#!/usr/bin/env python3
"""Cohort-level candidate site construction for SA1.

For every sample: parse REDItools3 genome-wide discovery output (strand-agnostic genomic counts),
keep positions with per-sample evidence, assign the transcribed strand from GENCODE v50
strand-unique genes (D-011), and derive the transcribed substitution type. Site-level filters are
computed once on the union and joined back. Outputs (in <outdir>):

  sample_calls.tsv.gz   long table: one row per (sample, site) with per-sample evidence + flags
  sites_union.tsv.gz    one row per candidate site (all 12 types) with annotations + filter flags
  hc_ag_sites.bed       union of high-confidence A>G sites (0-based BED, name=site_id, strand)
  qc_spectrum.tsv       per-sample substitution spectrum / A>G enrichment / motif QC

Thresholds live in config/editing_params.json (copied into the run) and are echoed into the outputs.
Usage: candidates.py --params editing_params.json --samples samples.tsv --out DIR
  samples.tsv columns: sample, discovery (reditools .txt.gz), sj (STAR SJ.out.tab), jacusa (.out.gz)
"""
import argparse, gzip, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pysam

COMP = str.maketrans("ACGT", "TGCA")
BASES = np.array(list("ACGT"))
PRIMARY = [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]]


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- interval helpers
class Intervals:
    """Per-chromosome sorted, merged intervals with an optional label; point lookup via searchsorted."""

    def __init__(self, df, label_col=None):
        self.d = {}
        for c, g in df.groupby("chrom", sort=False):
            g = g.sort_values("start")
            self.d[c] = (g["start"].to_numpy(np.int64), g["end"].to_numpy(np.int64),
                         g[label_col].to_numpy() if label_col else None)

    def lookup(self, chrom, pos0, default=None):
        """pos0: 0-based positions (np array). Returns label (or True) for containing interval."""
        out = np.full(len(pos0), default, dtype=object)
        if chrom not in self.d:
            return out
        s, e, lab = self.d[chrom]
        i = np.searchsorted(s, pos0, side="right") - 1
        ok = (i >= 0)
        ok[ok] = pos0[ok] < e[i[ok]]
        # intervals may overlap (not merged): check the previous few too
        for back in (1, 2, 3):
            j = i - back
            miss = (~ok) & (j >= 0)
            if not miss.any():
                break
            hit = np.zeros(len(pos0), bool)
            hit[miss] = pos0[miss] < e[j[miss]]
            i = np.where(hit, j, i); ok |= hit
        out[ok] = lab[i[ok]] if lab is not None else True
        return out


def read_bed(path, names, usecols=None):
    return pd.read_csv(path, sep="\t", header=None, names=names, usecols=usecols,
                       compression="infer", dtype={"chrom": str}, low_memory=False)


# ---------------------------------------------------------------- per-sample parsing
def parse_discovery(path, prm):
    cols = ["chrom", "pos", "ref", "strand_col", "cov", "meanq", "bc"]
    rows = []
    for ch in pd.read_csv(path, sep="\t", usecols=[0, 1, 2, 3, 4, 5, 6], names=cols, header=0,
                          chunksize=2_000_000, dtype={"chrom": str}, compression="gzip"):
        ch = ch[ch.chrom.isin(PRIMARY)]
        ch["ref"] = ch["ref"].str.upper()
        ch = ch[ch.ref.isin(list("ACGT"))]
        bc = np.array(ch["bc"].str.strip("[]").str.split(",").tolist(), dtype=np.int64)
        refi = ch["ref"].map({"A": 0, "C": 1, "G": 2, "T": 3}).to_numpy()
        refn = bc[np.arange(len(bc)), refi]
        alt_counts = bc.copy(); alt_counts[np.arange(len(bc)), refi] = -1
        order = np.argsort(-alt_counts, axis=1)
        alti = order[:, 0]
        altn = alt_counts[np.arange(len(bc)), alti]
        alt2n = np.maximum(alt_counts[np.arange(len(bc)), order[:, 1]], 0)
        cov = bc.sum(1)
        keep = (cov >= prm["min_cov"]) & (altn >= prm["min_alt_reads"])
        sub = pd.DataFrame({"chrom": ch["chrom"].to_numpy()[keep], "pos": ch["pos"].to_numpy()[keep],
                            "gref": ch["ref"].to_numpy()[keep], "galt": BASES[alti[keep]],
                            "cov": cov[keep], "ref_n": refn[keep], "alt_n": altn[keep],
                            "alt2_n": alt2n[keep]})
        rows.append(sub)
    d = pd.concat(rows, ignore_index=True)
    d["freq"] = d.alt_n / (d.ref_n + d.alt_n)
    return d


CHR_CODE = {c: i for i, c in enumerate(PRIMARY)}


def site_key(chrom, pos):
    return pd.Series(chrom).map(CHR_CODE).fillna(-1).to_numpy(np.int64) * 10**10 + np.asarray(pos, dtype=np.int64)


def parse_jacusa(path):
    """JACUSA2 call-1 BED6-generic: contig start end name score strand bases11 info filter ref → sorted int keys."""
    if path is None or not Path(path).exists():
        return None
    j = pd.read_csv(path, sep="\t", comment="#", header=None, usecols=[0, 2], names=["chrom", "pos"],
                    dtype={"chrom": str}, compression="gzip")
    return np.unique(site_key(j.chrom, j.pos))


def junction_intervals(sj_paths, flank, min_reads):
    parts = []
    for p in sj_paths:
        sj = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2, 6], names=["chrom", "istart", "iend", "uniq"],
                         dtype={"chrom": str})
        sj = sj[sj.uniq >= min_reads]
        # intron is [istart, iend] 1-based; flag intronic bases within `flank` of each boundary
        a = pd.DataFrame({"chrom": sj.chrom, "start": sj.istart - 1, "end": sj.istart - 1 + flank})
        b = pd.DataFrame({"chrom": sj.chrom, "start": sj.iend - flank, "end": sj.iend})
        parts += [a, b]
    j = pd.concat(parts).drop_duplicates()
    return Intervals(j)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--params", required=True); ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--evidence_dir", help="stage-1 per-sample evidence parquet dir (candidates_sample.py); skips parsing")
    a = ap.parse_args()
    prm = json.load(open(a.params))
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    ss = pd.read_csv(a.samples, sep="\t")

    per, jac = [], {}
    for r in ss.itertuples():
        if a.evidence_dir:
            d = pd.read_parquet(Path(a.evidence_dir) / f"{r.sample}.evidence.parquet")
            d["chrom"] = d["chrom"].astype(str); d["gref"] = d["gref"].astype(str); d["galt"] = d["galt"].astype(str)
            d["freq"] = d.alt_n / (d.ref_n + d.alt_n)
        else:
            log("parse", r.sample)
            d = parse_discovery(r.discovery, prm)
        d.insert(0, "sample", r.sample)
        per.append(d)
        jac[r.sample] = parse_jacusa(getattr(r, "jacusa", None))
    calls = pd.concat(per, ignore_index=True)
    log("sample-level evidence rows", len(calls))

    # ---------------- union site annotation (sample independent)
    sites = calls[["chrom", "pos", "gref", "galt"]].drop_duplicates().reset_index(drop=True)
    log("union sites", len(sites))
    su = read_bed(prm["strand_unique_bed"], ["chrom", "start", "end", "strand"])
    sa = read_bed(prm["strand_ambiguous_bed"], ["chrom", "start", "end"])
    rep = read_bed(prm["repeats_bed"], ["chrom", "start", "end", "name", "rstrand", "rep_class", "rep_family"])
    rep["label"] = np.where(rep.rep_family == "Alu", "Alu",
                    np.where(rep.rep_class.isin(["Simple_repeat", "Simple_repeat_TRF", "Low_complexity"]),
                             "simple", "repeat_other"))
    I_su, I_sa = Intervals(su, "strand"), Intervals(sa)
    I_alu = Intervals(rep[rep.label == "Alu"], "label")
    I_simple = Intervals(rep[rep.label == "simple"], "label")
    I_rep = Intervals(rep[rep.label == "repeat_other"], "rep_class")
    hv = read_bed(prm["hypervariable_bed"], ["chrom", "start", "end", "name", "gtype"])
    I_hv = Intervals(hv, "name")
    I_sj = junction_intervals(ss["sj"].tolist(), prm["splice_flank"], prm["splice_min_unique_reads"])
    dbsnp = pysam.TabixFile(prm["dbsnp_common_vcf"])
    dbsnp_all = pysam.TabixFile(prm["dbsnp_all_vcf"])
    bitmap = None
    if prm.get("dbsnp_bitmap") and Path(prm["dbsnp_bitmap"]).exists():   # D-025: O(1) membership
        bitmap = np.load(prm["dbsnp_bitmap"])
        log("dbSNP bitmap loaded")
    chrmap = dict(l.split("\t")[::-1] for l in open(prm["dbsnp_chrmap"]).read().split("\n") if l)
    rediportal = pysam.TabixFile(prm["rediportal_sites"])
    fa = pysam.FastaFile(prm["genome_fasta"])

    ann = []
    for c, g in sites.groupby("chrom", sort=False):
        p0 = g.pos.to_numpy(np.int64) - 1
        st = I_su.lookup(c, p0, ".")
        amb = I_sa.lookup(c, p0, False)
        alu = I_alu.lookup(c, p0, None)
        simple = I_simple.lookup(c, p0, None)
        repo = I_rep.lookup(c, p0, None)
        near_sj = I_sj.lookup(c, p0, False)
        hyperv = I_hv.lookup(c, p0, None)
        # common SNP membership (any common SNV at the position)
        snp_pos = set()
        lo, hi = int(p0.min()), int(p0.max()) + 1
        try:
            for rec in dbsnp.fetch(c, lo, hi):
                snp_pos.add(int(rec.split("\t", 2)[1]))
        except ValueError:
            pass
        common = np.array([int(x) in snp_pos for x in g.pos], bool)
        # REDIportal v3 known A-to-I sites (strand kept for strand-aware matching)
        rp = {}
        try:
            for rec in rediportal.fetch(c, lo, hi):
                f = rec.split("\t"); rp[int(f[1])] = f[2]
        except ValueError:
            pass
        rp_strand = np.array([rp.get(int(x), "") for x in g.pos], dtype=object)
        # ANY dbSNP b157 SNV at the position (flag for all sites; filter scope set by params, D-013)
        nc = chrmap.get(c)
        is_alu = (alu == "Alu")
        any_snp = np.zeros(len(g), bool)
        if bitmap is not None and c in bitmap.files:
            bits = np.unpackbits(bitmap[c])
            any_snp = bits[g.pos.to_numpy()].astype(bool)
        elif nc is not None:
            for i, x in enumerate(g.pos.to_numpy()):
                try:
                    for rec in dbsnp_all.fetch(nc, int(x) - 1, int(x)):
                        f = rec.split("\t", 8)
                        if int(f[1]) == int(x) and "VC=SNV" in f[7]:
                            any_snp[i] = True; break
                except ValueError:
                    pass
        seq = fa.fetch(c)  # whole chromosome string (primary chrs only)
        k = prm["homopolymer_len"]
        m1, p1, homo = [], [], []
        for pos in p0:
            m1.append(seq[pos - 1].upper() if pos > 0 else "N")
            p1.append(seq[pos + 1].upper() if pos + 1 < len(seq) else "N")
            win = seq[max(0, pos - k + 1): pos + k].upper()
            run = best = 1
            for i in range(1, len(win)):
                run = run + 1 if win[i] == win[i - 1] and win[i] != "N" else 1
                best = max(best, run)
            homo.append(best >= k)
        gg = g.copy()
        gg["strand"] = st
        gg["strand_status"] = np.where(st != ".", "resolved", np.where(amb.astype(bool), "ambiguous_antisense", "intergenic_or_unannotated"))
        gg["repeat_class"] = np.where(alu == "Alu", "Alu", np.where(repo != None, "repetitive_nonAlu", np.where(simple != None, "simple_repeat", "nonrepetitive")))  # noqa: E711
        gg["in_simple_repeat"] = simple != None  # noqa: E711
        gg["near_splice"] = near_sj.astype(bool)
        gg["hypervariable_locus"] = hyperv != None  # noqa: E711  (IG/TR genes, HLA: SHM / V(D)J / polymorphism)
        gg["common_snp"] = common
        gg["dbsnp_any"] = any_snp
        gg["rediportal_strand"] = rp_strand
        gg["homopolymer"] = homo
        gg["g_m1"], gg["g_p1"] = m1, p1
        ann.append(gg)
    sites = pd.concat(ann, ignore_index=True)
    plus = sites.strand == "+"
    minus = sites.strand == "-"
    tr = lambda s: s.str.translate(COMP)
    sites["tref"] = np.where(plus, sites.gref, np.where(minus, tr(sites.gref), "."))
    sites["talt"] = np.where(plus, sites.galt, np.where(minus, tr(sites.galt), "."))
    sites["ttype"] = np.where(sites.strand != ".", sites.tref + sites.talt, ".")
    sites["t_m1"] = np.where(plus, sites.g_m1, np.where(minus, tr(sites.g_p1), "."))
    sites["t_p1"] = np.where(plus, sites.g_p1, np.where(minus, tr(sites.g_m1), "."))
    gt = sites.gref + sites.galt
    rc = tr(sites.gref) + tr(sites.galt)
    sites["gtype_collapsed"] = np.where(gt < rc, gt + "/" + rc, rc + "/" + gt)
    nonalu = sites.repeat_class != "Alu"
    sites["rediportal_known"] = (sites.rediportal_strand != "") & ((sites.strand == ".") | (sites.rediportal_strand == sites.strand))
    sites["site_filter"] = "PASS"
    for flag, cond in [("hypervariable_locus", sites.hypervariable_locus),
                       ("common_snp", sites.common_snp),
                       ("dbsnp_any", (nonalu | (prm["dbsnp_any_scope"] == "all")) & sites.dbsnp_any & ~sites.rediportal_known),
                       ("simple_repeat", nonalu & sites.in_simple_repeat),
                       ("homopolymer", nonalu & sites.homopolymer),
                       ("near_splice", nonalu & sites.near_splice)]:
        sites.loc[cond & (sites.site_filter == "PASS"), "site_filter"] = flag
    sites["site_id"] = sites.chrom + ":" + sites.pos.astype(str) + ":" + np.where(sites.strand == ".", "u", sites.strand) + ":" + sites.gref + ">" + sites.galt

    # ---------------- join back to per-sample calls and classify
    calls = calls.merge(sites[["chrom", "pos", "gref", "galt", "site_id", "strand", "ttype", "repeat_class", "site_filter", "t_m1", "t_p1", "gtype_collapsed", "rediportal_known"]],
                        on=["chrom", "pos", "gref", "galt"], how="left")
    calls["multiallelic"] = calls.alt2_n >= prm["max_second_alt_reads"] + 1
    keys = site_key(calls.chrom, calls.pos); sup = np.zeros(len(calls), bool)
    for smp, g in calls.groupby("sample").indices.items():
        if jac.get(smp) is not None:
            sup[g] = np.isin(keys[g], jac[smp], assume_unique=False)
    calls["jacusa_support"] = sup
    minf = np.where(calls.repeat_class == "Alu", prm["min_freq_alu"], prm["min_freq_nonalu"])
    need_jac = (calls.repeat_class != "Alu") & prm["nonalu_require_jacusa"]
    calls["hc"] = ((calls.site_filter == "PASS") & (~calls.multiallelic) & (calls.freq >= minf)
                   & (~need_jac | calls.jacusa_support))
    calls.to_csv(out / "sample_calls.tsv.gz", sep="\t", index=False, compression="gzip")
    sites.to_csv(out / "sites_union.tsv.gz", sep="\t", index=False, compression="gzip")

    hc_ag = calls[calls.hc & (calls.ttype == "AG")]
    u = sites[sites.site_id.isin(hc_ag.site_id.unique())][["chrom", "pos", "site_id", "strand"]].copy()
    u["start"] = u.pos - 1
    u[["chrom", "start", "pos", "site_id", "strand"]].assign(score=0)[["chrom", "start", "pos", "site_id", "score", "strand"]] \
        .sort_values(["chrom", "start"]).to_csv(out / "hc_ag_sites.bed", sep="\t", header=False, index=False)

    # ---------------- per-sample QC spectrum
    q = []
    for s, g in calls[calls.hc].groupby("sample"):
        res = g[g.ttype != "."]
        n = len(res); nag = int((res.ttype == "AG").sum())
        alu = res[res.repeat_class == "Alu"]; na = res[res.repeat_class != "Alu"]
        ag = res[res.ttype == "AG"]
        rec = {"sample": s, "hc_sites_all_types": len(g), "hc_strand_resolved": n,
               "hc_unresolved_strand": int((g.ttype == ".").sum()),
               "hc_AG_sites": nag, "AG_fraction_all_hc_sites": nag / n if n else np.nan,
               "AG_fraction_alu_hc_sites": (alu.ttype == "AG").mean() if len(alu) else np.nan,
               "AG_fraction_nonalu_hc_sites": (na.ttype == "AG").mean() if len(na) else np.nan,
               "alu_fraction_of_AG_sites": (ag.repeat_class == "Alu").mean() if len(ag) else np.nan,
               "AG_sites_alu": int((ag.repeat_class == "Alu").sum()),
               "AG_sites_repetitive_nonAlu": int((ag.repeat_class == "repetitive_nonAlu").sum()),
               "AG_sites_nonrepetitive": int((ag.repeat_class.isin(["nonrepetitive", "simple_repeat"])).sum()),
               "adar_motif_minus1_G_frac": (ag.t_m1 == "G").mean() if len(ag) else np.nan,
               "adar_motif_plus1_G_frac": (ag.t_p1 == "G").mean() if len(ag) else np.nan,
               "caller_concordance_alu_hc": ag[ag.repeat_class == "Alu"].jacusa_support.mean() if len(ag) else np.nan,
               "rediportal_overlap_AG_sites": ag.rediportal_known.mean() if len(ag) else np.nan,
               "rediportal_overlap_AG_alu": ag[ag.repeat_class == "Alu"].rediportal_known.mean() if len(ag) else np.nan,
               "rediportal_overlap_AG_nonalu": ag[ag.repeat_class != "Alu"].rediportal_known.mean() if (ag.repeat_class != "Alu").any() else np.nan}
        for t in ["AG", "TC", "CT", "GA", "AC", "AT", "CA", "CG", "GC", "GT", "TA", "TG"]:
            rec[f"n_{t}"] = int((res.ttype == t).sum())
        unres = g[g.ttype == "."]
        for t, c in unres.gtype_collapsed.value_counts().items():
            rec[f"unres_{t}"] = int(c)
        q.append(rec)
    pd.DataFrame(q).to_csv(out / "qc_spectrum.tsv", sep="\t", index=False)
    json.dump(prm, open(out / "params_used.json", "w"), indent=1)
    log("HC A>G union sites", len(u))


if __name__ == "__main__":
    main()
