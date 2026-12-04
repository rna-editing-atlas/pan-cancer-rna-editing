#!/usr/bin/env python3
"""SA1 QC evaluation against config/qc_gates.tsv (PASS/WARN/FAIL), machine-readable.

Inputs: --sa1_dir (main.nf outdir: align/ strand/ aei/), --cohort_dir (cohort.nf outdir: candidates/
matrix/), --sheet (sample sheet with tumor_normal/role), --out DIR.
Outputs: sample_metrics.tsv (one row per sample, all metrics), gate_results.tsv (long: sample, gate,
metric, value, status), control_results.tsv (ADAR1-KO vs WT), cohort_results.tsv (outliers, T/N coverage).
Gates whose metric is not applicable are reported as NA (never silently PASS).
"""
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--sa1_dir", required=True); ap.add_argument("--cohort_dir", required=True)
ap.add_argument("--sheet", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--gates", default=str(Path(__file__).resolve().parents[3] / "config/qc_gates.tsv"))
a = ap.parse_args()
sa1, coh, out = Path(a.sa1_dir), Path(a.cohort_dir), Path(a.out); out.mkdir(parents=True, exist_ok=True)
sheet = pd.read_csv(a.sheet, sep="\t")


def star_final(p):
    d = {}
    for line in open(p):
        if "|" in line:
            k, v = [x.strip() for x in line.split("|", 1)]
            d[k] = v
    return {"input_read_pairs": int(d["Number of input reads"]),
            "star_unique_mapped_pct": float(d["Uniquely mapped reads %"].rstrip("%")),
            "star_multi_mapped_pct": float(d["% of reads mapped to multiple loci"].rstrip("%")),
            "star_mismatch_rate_pct": float(d["Mismatch rate per base, %"].rstrip("%"))}


def flag_pairs(p):
    first = open(p).readline()
    return int(first.split()[0]) // 2


def markdup(p):
    t = open(p).read()
    g = lambda k: int(re.search(rf"^{k}: (\d+)", t, re.M).group(1))
    try:  # samtools >= 1.14 reports DUPLICATE PAIR (reads) + DUPLICATE SINGLE
        return (g("DUPLICATE PAIR") + g("DUPLICATE SINGLE")) / max(g("READ"), 1)
    except AttributeError:
        return np.nan


rows = []
for s in sheet.sample_id:
    r = {"sample": s}
    f = sa1 / "align" / f"{s}.Log.final.out"
    if f.exists():
        r.update(star_final(f))
    f = sa1 / "align" / f"{s}.flagstat.final.txt"
    r["usable_read_pairs_after_filters"] = flag_pairs(f) if f.exists() else np.nan
    f = sa1 / "align" / f"{s}.markdup.txt"
    r["duplicate_fraction"] = markdup(f) if f.exists() else np.nan
    f = sa1 / "strand" / f"{s}.strand.tsv"
    if f.exists():
        st = pd.read_csv(f, sep="\t").iloc[0]
        r["frac_antisense"], r["library_type"] = st.frac_antisense, st.library_type
    f = sa1 / "aei" / f"{s}.aei.tsv"
    if f.exists():
        ae = pd.read_csv(f, sep="\t").set_index("type")["index_pct"]
        r["AEI_pct"] = ae.get("A2G"); r["aei_signal_to_noise"] = ae.get("AEI_SNR")
        r["AEI_T2C_pct"] = ae.get("T2C")
    rows.append(r)
m = pd.DataFrame(rows)
q = coh / "candidates" / "qc_spectrum.tsv"
if q.exists():
    m = m.merge(pd.read_csv(q, sep="\t"), on="sample", how="left")
ms = coh / "matrix" / "matrix_summary.tsv"
if ms.exists():
    mm = pd.read_csv(ms, sep="\t").rename(columns={"sites": "matrix_sites"})
    m = m.merge(mm, on="sample", how="left")
m = m.merge(sheet[["sample_id", "cancer_type", "tumor_normal", "role", "patient_id"]].rename(columns={"sample_id": "sample"}), on="sample", how="left")
m["hc_AG_per_1e6_pairs"] = m.get("hc_AG_sites", np.nan) / (m.usable_read_pairs_after_filters / 1e6)
m.to_csv(out / "sample_metrics.tsv", sep="\t", index=False)


def band(v, spec):
    """spec like '>=0.80' '0.60-0.80' '<0.60' 'abs<=3'."""
    if pd.isna(v):
        return False
    spec = spec.strip()
    if spec.startswith("abs"):
        v = abs(v); spec = spec[3:]
    mm = re.fullmatch(r"(>=|<=|>|<)\s*([-\d.e]+)", spec)
    if mm:
        op, x = mm.group(1), float(mm.group(2))
        return {">=": v >= x, "<=": v <= x, ">": v > x, "<": v < x}[op]
    mm = re.fullmatch(r"([-\d.e]+)\s*-\s*([-\d.e]+)", spec)
    if mm:
        return float(mm.group(1)) <= v <= float(mm.group(2))
    return False


gates = pd.read_csv(a.gates, sep="\t")
res = []
metric_col = {"Q01": "usable_read_pairs_after_filters", "Q02": "star_unique_mapped_pct", "Q03": "duplicate_fraction",
              "Q05": "AG_fraction_all_hc_sites", "Q06": "AG_fraction_alu_hc_sites", "Q07": "AG_fraction_nonalu_hc_sites",
              "Q08": "alu_fraction_of_AG_sites", "Q09": "rediportal_overlap_AG_sites", "Q10": "aei_signal_to_noise",
              "Q11": "adar_motif_minus1_G_frac", "Q14": "caller_concordance_alu_hc"}
for _, g in gates[gates.level == "sample"].iterrows():
    for _, r in m.iterrows():
        if g.gate_id == "Q04":
            v = r.get("frac_antisense"); lt = r.get("library_type")
            st = "NA" if pd.isna(v) else ("PASS" if lt in ("FR", "RF", "UNSTRANDED") else "WARN")
            res.append({"sample": r["sample"], "gate": "Q04", "metric": "strand_inference", "value": v, "status": st}); continue
        col = metric_col.get(g.gate_id)
        if col is None or col not in m:
            continue
        v = r.get(col)
        if g.gate_id == "Q11" and (pd.isna(r.get("hc_AG_sites")) or r.get("hc_AG_sites", 0) < 500):
            res.append({"sample": r["sample"], "gate": g.gate_id, "metric": col, "value": v, "status": "NA(<500 AG sites)"}); continue
        pas = str(g["pass"]).replace("fracG(-1)", ""); war = str(g["warn"]).replace("fracG(-1)", "")
        st = "NA" if pd.isna(v) else ("PASS" if band(v, pas) else ("WARN" if band(v, war) else "FAIL"))
        if r.get("role", "").startswith("ADAR1-KO") or r.get("tumor_normal") == "control_adar1ko":
            st = f"{st}(KO-control: expected low editing)"
        res.append({"sample": r["sample"], "gate": g.gate_id, "metric": col, "value": v, "status": st})
res = pd.DataFrame(res); res.to_csv(out / "gate_results.tsv", sep="\t", index=False)

ctl = []
wt = m[m.tumor_normal == "control_wt"]; ko = m[m.tumor_normal == "control_adar1ko"]
if len(wt) and len(ko):
    w, k = wt.iloc[0], ko.iloc[0]
    for gid, col in (("Q12", "AEI_pct"), ("Q13", "hc_AG_per_1e6_pairs")):
        ratio = k[col] / w[col] if w[col] else np.nan
        st = "PASS" if ratio <= 0.30 else ("WARN" if ratio <= 0.60 else "FAIL")
        ctl.append({"gate": gid, "metric": col, "wt": w[col], "ko": k[col], "ratio_ko_wt": ratio, "status": st})
    # non-A>G mismatches must NOT collapse (specificity of the KO effect)
    nonag = [c for c in m.columns if re.fullmatch(r"n_(AC|AT|CA|CG|CT|GA|GC|GT|TA|TG|TC)", c)]
    if nonag:
        wn = w[nonag].sum() / (w.usable_read_pairs_after_filters / 1e6); kn = k[nonag].sum() / (k.usable_read_pairs_after_filters / 1e6)
        ctl.append({"gate": "Q13b", "metric": "non_AG_hc_sites_per_1e6_pairs", "wt": wn, "ko": kn, "ratio_ko_wt": kn / wn if wn else np.nan,
                    "status": "PASS" if (wn and kn / wn > 0.5) else "WARN"})
pd.DataFrame(ctl).to_csv(out / "control_results.tsv", sep="\t", index=False)

coh_rows = []
tum = m[m.tumor_normal.isin(["tumor", "normal"])]
for col in ("AEI_pct", "hc_AG_per_1e6_pairs"):
    x = np.log(tum[col].astype(float))
    med, mad = np.nanmedian(x), np.nanmedian(np.abs(x - np.nanmedian(x))) * 1.4826
    for s, v in zip(tum["sample"], x):
        z = (v - med) / mad if mad else np.nan
        coh_rows.append({"check": "Q15", "sample": s, "metric": f"robust_z_log_{col}", "value": z,
                         "status": "NA" if pd.isna(z) else ("PASS" if abs(z) <= 3 else ("WARN" if abs(z) <= 4 else "FAIL"))})
pd.DataFrame(coh_rows).to_csv(out / "cohort_results.tsv", sep="\t", index=False)
summ = res.assign(s=res.status.str.extract(r"^(PASS|WARN|FAIL|NA)")[0]).pivot_table(index="sample", columns="gate", values="s", aggfunc="first")
print(summ.to_string()); print(pd.DataFrame(ctl).to_string(index=False))
