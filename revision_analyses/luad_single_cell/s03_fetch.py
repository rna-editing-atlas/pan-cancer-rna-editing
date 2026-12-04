#!/usr/bin/env python3
"""D-058 S03: fetch Maynard runs (.sra) from NCBI ODP with MD5 verification (SDL locate API), 8 parallel single-stream curl
workers (host cap ~1.5 MB/s per curl process -> ~12.5 MB/s aggregate, the operations target). Pauses when unprocessed .sra on
disk exceed MAXGB. Usage: s03_fetch.py <tier> [MAXGB]"""
import sys, json, subprocess, time, hashlib, os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
SCR = Path("scratch/luad_singlecell_2026-11-20")
tier = int(sys.argv[1]); MAXGB = float(sys.argv[2]) if len(sys.argv) > 2 else 150
m = pd.read_csv(ROOT / "results/luad_single_cell/s02_maynard_manifest.tsv", sep="\t")
m = m[m.tier == tier]
LOG = SCR / f"fetch_tier{tier}.log"


def log(s):
    with open(LOG, "a") as f: f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + s + "\n")


def pending_gb():
    return sum(p.stat().st_size for p in (SCR / "sra").rglob("*.sra")) / 1e9 if (SCR / "sra").exists() else 0


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()


def fetch(row):
    acc, batch = row.run_accession, row.batch
    d = SCR / "sra" / batch; d.mkdir(parents=True, exist_ok=True)
    out = d / f"{acc}.sra"; ok = SCR / "done_fetch" / f"{acc}.ok"
    if ok.exists(): return "skip"
    while pending_gb() > MAXGB: time.sleep(60)
    for attempt in range(6):
        try:
            meta = json.loads(subprocess.run(["curl", "-sSf", "-m", "120", "--retry", "5",
                f"https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={acc}&location=s3.us-east-1"], capture_output=True, text=True, check=True).stdout)
            f = [x for r in meta["result"] for x in r.get("files", []) if x.get("type") == "sra"][0]
            url = [l["link"] for l in f["locations"] if l.get("service") == "s3"][0]; want = f["md5"]
            part = d / f"{acc}.sra.part"
            subprocess.run(["curl", "-sSf", "--retry", "8", "--retry-delay", "10", "--retry-all-errors", "-o", str(part), url], check=True)
            got = md5(part)
            if got != want: part.unlink(); log(f"MD5MISMATCH {acc} attempt {attempt}"); continue
            part.rename(out); ok.parent.mkdir(exist_ok=True); ok.write_text(f"{want}\t{out.stat().st_size}\t{time.strftime('%Y-%m-%dT%H:%M:%S')}\n")
            log(f"OK {acc} {batch} {out.stat().st_size}"); return "ok"
        except Exception as e:
            log(f"ERR {acc} attempt {attempt}: {e!r}"); time.sleep(30)
    log(f"FAILED {acc}"); return "failed"


log(f"START tier {tier}: {len(m)} runs")
with ThreadPoolExecutor(8) as ex: res = list(ex.map(fetch, m.itertuples()))
log(f"END tier {tier}: " + json.dumps(pd.Series(res).value_counts().to_dict()))
