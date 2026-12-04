"""D-059 shared helpers: paths, ledger, expression loaders, composition scores, regression utilities.

Plan: docs/manuscript/final_2026-11-22/analysis_plan_2026-11-22.md (committed 2807315 before any TF outcome).
"""
import csv, gzip, hashlib, json, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
D = Path(__import__("os").environ.get("EDITING_DATA_ROOT", str(ROOT / "data")))
EXT = D / "external"
TFR = EXT / "tf_regulation_2026-11-22"
OUT = ROOT / "results/adar_regulator_screen"; OUT.mkdir(parents=True, exist_ok=True)
DOC = ROOT / "provenance"
LEDGER = DOC / "run_ledger.tsv"
SC = Path("data/intermediate/luad_singlecell_2026-11-20")
SEED = 20261122
TARGETS = ["ADAR", "ADARB1", "ADARB2"]
IFN_SET = ["IRF1", "IRF2", "IRF3", "IRF7", "IRF9", "STAT1", "STAT2"]

# D-057 composition signatures (q03_composition_adar.py), copied verbatim
SIG = {"endothelial": "PECAM1 VWF CDH5 CLDN5 EMCN", "capillary endothelial": "CA4 HPGD", "AT1": "AGER RTKN2 CLIC5 EMP2",
       "AT2": "SFTPC SFTPA1 SFTPA2 SFTPD LAMP3", "fibroblast": "COL1A1 COL1A2 DCN LUM PDGFRA",
       "smooth muscle/pericyte": "ACTA2 MYH11 DES CNN1 RGS5", "macrophage": "CD68 CD163 MARCO C1QA C1QB",
       "lymphocyte": "PTPRC CD3E MS4A1 CD79A NKG7 GZMB", "lymphatic": "PROX1 LYVE1 CCL21",
       "ciliated/club": "FOXJ1 CAPS TPPP3 SCGB1A1 SCGB3A2", "proliferation": "MKI67 TOP2A CCNB1 BIRC5 CDK1"}
SIG = {k: v.split() for k, v in SIG.items()}


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def ledger(aid, label, script, status, result, outputs="", deviation="", started=None):
    new = not LEDGER.exists()
    with open(LEDGER, "a", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        if new:
            w.writerow(["id", "label", "started_kst", "finished_kst", "script", "status", "result", "outputs", "deviation"])
        w.writerow([aid, label, started or now(), now(), script, status, result, outputs, deviation])


class Log:
    def __init__(self, name):
        self.name = name; self.d = {"script": name, "started": now()}

    def __call__(self, k, v):
        self.d[k] = v; print(f"[{self.name}] {k}: {v}", flush=True)

    def save(self):
        self.d["finished"] = now()
        (OUT / f"{self.name}_log.json").write_text(json.dumps(self.d, indent=1, default=str))


# ------------------------------------------------------------------ genes
def gene_table():
    g = pd.read_csv(D / "processed/discovery/expression/genes.tsv", sep="\t")
    g["gid"] = g.gene_id.str.split(".").str[0]
    return g


def tf_universe():
    t = pd.read_csv(TFR / "DatabaseExtract_v_1.01.csv")
    t = t[t["Is TF?"] == "Yes"]
    return sorted(set(t["HGNC symbol"].dropna()))


# ------------------------------------------------------------------ expression
def log2cpm_from_counts(C, pc_mask):
    lib = C.loc[pc_mask].sum(0)
    return np.log2(C.div(lib, axis=1) * 1e6 + 1), lib


def load_tcga_luad():
    """TCGA-LUAD STAR counts (Xena log2(count+1)) -> protein-coding log2(CPM+1), gene symbols (GENCODE v50 names)."""
    X = pd.read_csv(EXT / "xena_gdc/TCGA-LUAD.star_counts.tsv.gz", sep="\t", index_col=0)
    C = np.round(np.power(2.0, X) - 1).clip(lower=0)
    C.index = C.index.str.split(".").str[0]
    C = C[~C.index.str.endswith("_PAR_Y")] if C.index.str.contains("_PAR_Y").any() else C
    C = C.groupby(level=0).sum()
    g = gene_table().drop_duplicates("gid").set_index("gid")
    C = C[C.index.isin(g.index)]
    pc = (g.loc[C.index, "gene_type"] == "protein_coding").to_numpy()
    C = C.loc[pc]; C.index = g.loc[C.index, "gene_name"].to_numpy()
    C = C.groupby(level=0).sum()
    L, lib = log2cpm_from_counts(C, np.ones(len(C), bool))
    return C, L, lib


def load_study(S):
    """study cohort expression (discovery = discovery GSE40419 etc; validation = validation GSE87340); protein-coding symbols."""
    E = D / f"processed/{S}/expression"
    C = pd.read_parquet(E / "counts.parquet"); cov = pd.read_csv(E / "covariates.tsv", sep="\t")
    g = pd.read_csv(E / "genes.tsv", sep="\t").set_index("gene_id")
    pc = (g.loc[C.index, "gene_type"] == "protein_coding").to_numpy()
    C = C.loc[pc]; C.index = g.loc[C.index, "gene_name"].to_numpy(); C = C.groupby(level=0).sum()
    L, lib = log2cpm_from_counts(C, np.ones(len(C), bool))
    return C, L, lib, cov


def signature_scores(L, samples):
    """mean log2CPM of each marker set, z-scored across the given samples."""
    out = {}
    for k, genes in SIG.items():
        gg = [x for x in genes if x in L.index]
        v = L.loc[gg, samples].mean(0)
        out[k] = (v - v.mean()) / v.std(ddof=0)
    return pd.DataFrame(out, index=samples)


def z(v):
    v = np.asarray(v, float); s = v.std(ddof=0)
    return (v - v.mean()) / s if s > 0 else v * 0


# ------------------------------------------------------------------ regression
def ols_hc3(y, x, Z):
    """y, x 1-D; Z covariate matrix (n,k) or None. Returns beta_x, se(HC3), p, n. y and x z-scored -> standardised beta."""
    y = z(y); x = z(x)
    X = np.column_stack([np.ones(len(y)), x] + ([Z] if Z is not None and Z.size else []))
    try:
        XtXi = np.linalg.pinv(X.T @ X)
    except np.linalg.LinAlgError:
        return np.nan, np.nan, np.nan, len(y)
    b = XtXi @ X.T @ y; e = y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    h = np.clip(h, 0, 0.999999)
    meat = (X * ((e / (1 - h)) ** 2)[:, None]).T @ X
    V = XtXi @ meat @ XtXi
    se = float(np.sqrt(max(V[1, 1], 0)))
    df = len(y) - X.shape[1]
    t = b[1] / se if se > 0 else np.nan
    p = float(2 * stats.t.sf(abs(t), df)) if np.isfinite(t) else np.nan
    return float(b[1]), se, p, len(y)


def partial_spearman(y, x, Z):
    R = stats.rankdata
    X = np.column_stack([np.ones(len(y))] + ([np.column_stack([R(Z[:, k]) for k in range(Z.shape[1])])] if Z is not None and Z.size else []))
    res = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
    a, b = res(R(y)), res(R(x))
    r = float(np.corrcoef(a, b)[0, 1])
    n = len(y); k = X.shape[1] - 1
    df = n - 2 - k
    t = r * np.sqrt(df / max(1e-12, 1 - r * r))
    return r, float(2 * stats.t.sf(abs(t), df))


def bh(p):
    p = np.asarray(p, float); out = np.full(p.shape, np.nan); m = np.isfinite(p)
    if m.sum():
        q = p[m]; o = np.argsort(q); r = q[o] * m.sum() / (np.arange(m.sum()) + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; tmp = np.empty_like(r); tmp[o] = np.minimum(r, 1); out[m] = tmp
    return out


def fe_meta(b, se):
    b = np.asarray(b, float); se = np.asarray(se, float); ok = np.isfinite(b) & np.isfinite(se) & (se > 0)
    if ok.sum() == 0:
        return np.nan, np.nan, np.nan
    w = 1 / se[ok] ** 2; m = (w * b[ok]).sum() / w.sum(); s = np.sqrt(1 / w.sum())
    return float(m), float(s), float(2 * stats.norm.sf(abs(m / s)))
