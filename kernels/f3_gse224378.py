# F3 batch B - GSE224447/GSE224378 (Zhang 2023 Nat Aging, heterochronic parabiosis, liver RNA-seq)
# Protocol: locked rules. Liver genesets + liver ref spans reused from stage 3.
# Arms (verified on GEO 2026-12-12): LT OldHet vs OldIso 3v3 (primary), ST_OldHet vs
# ST_OldIso 5v5 (primary, best powered), Rec 3v3 (secondary), young 3v3 (secondary),
# ST_Young 5v3 vs YoungIso (exploratory). No sex labels in sample names -> pooled
# control per arm. RNA n=3 arms meet the >=3 control threshold (df=2, batch A convention).
import os, json, time, re, sys, tarfile
import numpy as np
import pandas as pd
import requests

OUT = "/kaggle/working"
T0 = time.time()

def log(m):
    print(f"[{time.time()-T0:6.0f}s] {m}", flush=True)

IN = "/kaggle/input/dualaxis-stage4-inputs"
print("input mounts:", os.listdir("/kaggle/input") if os.path.exists("/kaggle/input") else "NO /kaggle/input", flush=True)
if os.path.exists(IN):
    print("dataset root:", os.listdir(IN), flush=True)
if not os.path.exists(os.path.join(IN, "dualaxis_bundle.py")):
    alt = None
    for root, dirs, files in os.walk("/kaggle/input"):
        if "dualaxis_bundle.py" in files:
            alt = root
            break
    if alt is None:
        raise SystemExit("dualaxis_bundle.py not found anywhere in /kaggle/input")
    IN = alt
sys.path.insert(0, IN)
from dualaxis_bundle import (norm_log, rank_score, register_delta, judge,
                             pA_one_sided, holm, cell_7_5, target_quadrant,
                             load_genesets)

GS_DIR = os.path.join(IN, "genesets_liver")
REF_SPANS = {"aging": 2833.0, "maturation": 5724.6, "functional_markers": 1357.7}

# ---- download & extract RAW tar (per-sample TXT, 127.7 Mb, verified on GEO) ----
# /kaggle/working gets packaged into every `kernels output` pull (128 MB at
# ~20-100 kB/s over the flaky local link -> do NOT keep raw data there).
# Use /tmp for the tar and extracted files; only summary/CSVs go to working.
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224378/suppl/GSE224378_RAW.tar"
TAR = "/tmp/GSE224378_RAW.tar"
if not os.path.exists(TAR):
    log(f"download {URL}")
    with requests.get(URL, stream=True, timeout=3600) as resp:
        resp.raise_for_status()
        with open(TAR, "wb") as fh:
            for c in resp.iter_content(1 << 20):
                fh.write(c)
log(f"tar size: {os.path.getsize(TAR)}")
EX = "/tmp/raw"
os.makedirs(EX, exist_ok=True)
with tarfile.open(TAR) as tf:
    members = tf.getmembers()
    log(f"tar members: {len(members)}; first: {[m.name for m in members[:5]]}")
    tf.extractall(EX)
# extract into a staging dir but do NOT keep after parsing; counts assembled below


files = sorted(os.listdir(EX))
log(f"extracted: {len(files)} files; e.g. {files[:5]}")

# GSM -> group mapping, embedded from the verified GSE224378 GEO sample table
# (2026-12-12 fetch; tar filenames carry only internal liver codes, no group labels)
GSM_GROUP = {
    "GSM7021458": "YoungIso", "GSM7021459": "YoungIso", "GSM7021460": "YoungIso",
    "GSM7021461": "YoungIsoRec", "GSM7021462": "YoungIsoRec", "GSM7021463": "YoungIsoRec",
    "GSM7021464": "YoungHet", "GSM7021465": "YoungHet", "GSM7021466": "YoungHet",
    "GSM7021467": "YoungHetRec", "GSM7021468": "YoungHetRec", "GSM7021469": "YoungHetRec",
    "GSM7585185": "OldIso", "GSM7585186": "OldIso", "GSM7585187": "OldIso",
    "GSM7585188": "OldIsoRec", "GSM7585189": "OldIsoRec", "GSM7585190": "OldIsoRec",
    "GSM7585191": "OldHet", "GSM7585192": "OldHet", "GSM7585193": "OldHet",
    "GSM7585194": "OldHetRec", "GSM7585195": "OldHetRec", "GSM7585196": "OldHetRec",
    "GSM7585197": "ST_OldHet", "GSM7585198": "ST_OldHet", "GSM7585199": "ST_OldHet",
    "GSM7585200": "ST_OldHet", "GSM7585201": "ST_OldHet",
    "GSM7585202": "ST_OldIso", "GSM7585203": "ST_OldIso", "GSM7585204": "ST_OldIso",
    "GSM7585205": "ST_OldIso", "GSM7585206": "ST_OldIso",
    "GSM7585207": "ST_YoungIso", "GSM7585208": "ST_YoungIso", "GSM7585209": "ST_YoungIso",
    "GSM7585210": "ST_YoungIso", "GSM7585211": "ST_YoungIso",
}

def group_of(fname):
    m = re.match(r"(GSM\d+)_", fname)
    if m and m.group(1) in GSM_GROUP:
        return GSM_GROUP[m.group(1)], m.group(1)
    return None, None

def load_counts_table(path):
    """Parse one per-sample TXT: featureCounts output (tab-sep, '#' comment lines,
    Geneid/Chr/Start/End/Strand/Length + one count column per bam)."""
    df = pd.read_csv(path, sep="\t", index_col=None, compression="infer",
                     comment="#")
    if df.shape[1] < 2:
        raise SystemExit(f"{path}: unexpected shape {df.shape}, cols={list(df.columns)[:6]}")
    num_cols = []
    for c in df.columns[1:]:
        v = pd.to_numeric(df[c], errors="coerce")
        if v.notna().sum() > 0.5 * len(df):
            num_cols.append(v.fillna(0))
    if not num_cols:
        raise SystemExit(f"{path}: no numeric column; head:\n{df.head(3)}")
    val = None
    for v in reversed(num_cols):  # prefer the last usable numeric column (the count)
        if float(v.sum()) > 0:
            val = v
            break
    if val is None:
        raise SystemExit(f"{path}: all numeric columns sum to 0; head:\n{df.head(3)}")
    return df.iloc[:, 0].astype(str), val

series = {}
gene_index = None
for f in files:
    p = os.path.join(EX, f)
    grp, rep = group_of(f)
    if grp is None:
        log(f"unparsed filename skipped: {f}")
        continue
    genes, vals = load_counts_table(p)
    if gene_index is None:
        gene_index = genes
    elif not genes.equals(gene_index):
        vals = vals.set_axis(genes.values)
    key = f"{grp}_{rep}"  # rep = GSM id -> unique per sample
    s = pd.Series(vals.values, index=genes.values)
    if s.index.duplicated().any():
        s = s.groupby(level=0).sum()  # aggregate duplicate gene ids within file
    series[key] = s
    log(f"{f} -> {key}: n={len(s)}, sum={vals.sum():.0f}")

cnt = pd.DataFrame(series).fillna(0)
log(f"assembled counts: {cnt.shape}")
EXPECT = {"OldIso": 3, "OldHet": 3, "OldIsoRec": 3, "OldHetRec": 3, "YoungIso": 3,
          "YoungIsoRec": 3, "YoungHet": 3, "YoungHetRec": 3,
          "ST_OldHet": 5, "ST_OldIso": 5, "ST_YoungIso": 5}
bad = {g: sum(c.startswith(g + "_") for c in cnt.columns) for g in EXPECT}
if len(cnt.columns) != 39 or any(bad[g] != n for g, n in EXPECT.items()):
    raise SystemExit(f"group counts mismatch vs GEO sample table: {bad}")

# Ensembl -> symbol if needed (batch A convention, mygene POST /v3/query)
if any(g.startswith("ENSMUSG") for g in cnt.index):
    def map_symbols(ids, batch=1000):
        out = {}
        for k in range(0, len(ids), batch):
            chunk = ids[k:k + batch]
            for attempt in range(5):
                try:
                    r = requests.post("https://mygene.info/v3/query",
                                      json={"q": chunk, "scopes": "ensembl.gene",
                                            "fields": "symbol", "species": "mouse"},
                                      timeout=120)
                    r.raise_for_status()
                    for hit in r.json():
                        q, sym = hit.get("query"), hit.get("symbol")
                        if q and sym:
                            out.setdefault(str(q), str(sym))
                    break
                except Exception as e:
                    log(f"mygene batch {k} attempt {attempt+1} failed: {e}")
                    time.sleep(5 * (attempt + 1))
            else:
                raise SystemExit(f"mygene batch {k} failed after retries")
            log(f"mygene mapped {k + len(chunk)}/{len(ids)}")
        return out
    sym_map = map_symbols(list(cnt.index))
    log(f"mapped {len(sym_map)}/{cnt.shape[0]} Ensembl IDs")
    cnt.index = [sym_map.get(g, g) for g in cnt.index]
    cnt = cnt.groupby(level=0).sum()
    log(f"after symbol aggregation: {cnt.shape}")

# ---- scoring ----
gs = load_genesets(GS_DIR)
genes = list(cnt.index)
cov = gs.coverage(genes)
log(f"coverage: {cov}")
if min(cov.values()) < 5:
    raise SystemExit(f"geneset coverage too low: {cov}")
mat_log = norm_log(cnt.values.astype(np.float32)).astype(np.float64)
S = {ax: rank_score(mat_log, genes, hi, lo) for ax, hi, lo in gs.axes()}
cols = list(cnt.columns)
sample_lookup = {c: i for i, c in enumerate(cols)}

ARMS = [
    ("OLD_LT",   "primary",   "OldHet",     "OldIso"),
    ("OLD_ST",   "primary",   "ST_OldHet",  "ST_OldIso"),
    ("OLD_REC",  "secondary", "OldHetRec",  "OldIsoRec"),
    ("YOUNG_LT", "secondary", "YoungHet",   "YoungIso"),
    ("YOUNG_REC","secondary", "YoungHetRec","YoungIsoRec"),
    ("ST_YOUNG", "exploratory", "ST_YoungIso", "YoungIso"),
]

def group_cols(grp):
    return sorted([c for c in cols if c.startswith(grp + "_")])

summary = {
    "dataset": "GSE224447/GSE224378", "tissue": "liver bulk RNA-seq",
    "ref_spans": REF_SPANS,
    "arms_note": ("heterochronic (Het, joined to young) vs isochronic (Iso, "
                  "age-matched control); LT=joined 1-3 months, ST=short-term, "
                  "Rec=after 2-month recovery"),
    "arms": {}, "coverage": cov,
}

for arm, tier, trt, ctrl in ARMS:
    trt_cols = group_cols(trt)
    ctrl_cols = group_cols(ctrl)
    if not trt_cols or len(ctrl_cols) < 3:
        log(f"skip {arm}: trt={len(trt_cols)} ctrl={len(ctrl_cols)}")
        continue
    reg = {ax: register_delta(np.asarray(S[ax])[[sample_lookup[c] for c in ctrl_cols]],
                              REF_SPANS[ax]) for ax in REF_SPANS}
    if any(reg[ax]["sigma0"] == 0 for ax in reg):
        log(f"{arm}: sigma0=0 -> outcome 3, insufficient")
        summary["arms"][arm] = {"tier": tier, "treated": trt_cols, "controls": ctrl_cols,
                                "samples": [], "quadrant": [], "target_hits": 0,
                                "deltaA_neg_sig": 0, "dM_within_bio": 0,
                                "cells_7_5_bio": {}, "note": "sigma0=0, insufficient"}
        continue
    rows, pA_raw = [], []
    for c in trt_cols:
        i = sample_lookup[c]
        row = {"sample": c}
        for ax, k in (("aging", "A"), ("maturation", "M"), ("functional_markers", "F")):
            delta = float(S[ax][i] - np.mean([S[ax][sample_lookup[x]] for x in ctrl_cols]))
            dec, hw, p2 = judge(delta, reg[ax]["sigma0"], reg[ax]["df"], reg[ax])
            row[f"score_{k}"] = float(S[ax][i])
            row[f"delta_{k}"] = delta
            row[f"dec_{k}"] = dec
            if k == "A":
                row["pA_one_sided"] = pA_one_sided(delta, reg[ax]["sigma0"], reg[ax]["df"])
                pA_raw.append(row["pA_one_sided"])
        rows.append(row)
    hol = holm(pA_raw)
    for r, h in zip(rows, hol):
        r["pA_holm"] = float(h)
    quad = []
    for r in rows:
        neg_sig = bool(r["pA_holm"] < 0.05 and r["delta_A"] < 0)
        cell = cell_7_5(r["dec_M"]["bio"] == "equivalent",
                        not (r["delta_F"] < 0 and r["dec_F"]["bio"] == "not_equivalent"))
        for d in ("noise", "mid", "bio"):
            dM_within = r["dec_M"][d] == "equivalent"
            dF_notdown = True if (r["dec_F"][d] == "equivalent" or
                                  (r["dec_F"][d] == "not_equivalent" and r["delta_F"] >= 0)) else \
                         (None if r["dec_F"][d] == "insufficient_power" else False)
            quad.append({
                "sample": r["sample"], "delta": d,
                "deltaA_negative_significant": neg_sig,
                "deltaA_raw_p": r["pA_one_sided"], "pA_holm": r["pA_holm"],
                "deltaM": r["dec_M"][d], "deltaF": r["dec_F"][d],
                "dM_within": dM_within, "dF_not_decreased": dF_notdown,
                "target_quadrant": False if dF_notdown is None else target_quadrant(neg_sig, dM_within, dF_notdown),
                "cell_7_5_bio": cell,
            })
    prim_rows = [q for q in quad if q["delta"] == "bio"]
    summary["arms"][arm] = {
        "tier": tier, "treated": trt_cols, "controls": ctrl_cols,
        "delta_registration": reg,
        "samples": [{k: (json.dumps(v, default=float) if isinstance(v, dict) else v)
                     for k, v in r.items()} for r in rows],
        "quadrant": quad,
        "target_hits": int(sum(1 for q in prim_rows if q["target_quadrant"])),
        "deltaA_neg_sig": int(sum(1 for q in prim_rows if q["deltaA_negative_significant"])),
        "dM_within_bio": int(sum(1 for q in prim_rows if q["dM_within"])),
        "cells_7_5_bio": {k: sum(1 for q in prim_rows if q["cell_7_5_bio"] == k)
                          for k in set(q["cell_7_5_bio"] for q in prim_rows)},
    }
    log(f"{arm}: hits={summary['arms'][arm]['target_hits']} "
        f"negSig={summary['arms'][arm]['deltaA_neg_sig']} "
        f"dMwithin={summary['arms'][arm]['dM_within_bio']}")
    os.makedirs(f"{OUT}/{arm}", exist_ok=True)
    pd.DataFrame(summary["arms"][arm]["samples"]).to_csv(f"{OUT}/{arm}/samples.csv", index=False)
    pd.DataFrame(summary["arms"][arm]["quadrant"]).to_csv(f"{OUT}/{arm}/quadrant.csv", index=False)

with open(f"{OUT}/f3_batchB_summary.json", "w") as fh:
    json.dump(summary, fh, indent=1)

# cleanup no longer strictly needed (raw data lives in /tmp), but keep tidy
import shutil
shutil.rmtree(EX, ignore_errors=True)
log("cleaned extracted files from /tmp")

tot_hit = sum(d["target_hits"] for d in summary["arms"].values())
tot_neg = sum(d["deltaA_neg_sig"] for d in summary["arms"].values())
log(f"DONE: target hits={tot_hit}, deltaA neg sig={tot_neg} across {len(summary['arms'])} arms")
