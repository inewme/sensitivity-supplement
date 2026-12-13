# F3 batch A - GSE131754 (Tyshkovskiy 2019, 8 lifespan-extending interventions, liver bulk)
# Protocol: locked rules (stage3_scan_protocol / framework_spec). Liver genesets and
# delta_bio spans reused from stage 3 liver arm (aging 2833 / mat 5724.6 / func 1357.7).
# Categories per user gate: pharm_diet = CR/RAP/ACA/EST/PROT/MR; genetic = GHRKO/SNELL
# (developmental-endocrine perturbations, reported separately, never read as
# intervention-induced maturation shifts). Controls stratified by age x sex (n=3, df=2).
import os, json, time, re, sys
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
from dualaxis_bundle import (norm_log, rank_score, loo_null, register_delta, judge,
                             pA_one_sided, holm, cell_7_5, target_quadrant,
                             load_genesets)

GS_DIR = os.path.join(IN, "genesets_liver")
REF_SPANS = {"aging": 2833.0, "maturation": 5724.6, "functional_markers": 1357.7}

# ---- download processed counts ----
# GSE131754 has exactly ONE supplementary file (verified on GEO accession page 2026-12-11):
# GSE131754_Interventions_assigned_reads.txt.gz = featureCounts per-gene assigned reads
# across all 78 samples -> this IS the counts matrix.
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131754"
KNOWN = f"{BASE}/suppl/GSE131754_Interventions_assigned_reads.txt.gz"
cand = None
try:
    r = requests.get(KNOWN, stream=True, timeout=300)
    if r.status_code == 200:
        cand = ("GSE131754_Interventions_assigned_reads.txt.gz", KNOWN)
        r.close()
    else:
        log(f"known file HTTP {r.status_code}; fall back to probing listing")
except Exception as e:
    log(f"known file fetch error {e}; fall back to probing listing")
if cand is None:
    SUP = f"{BASE}/supplementary/"
    r = requests.get(SUP, timeout=300)
    files = re.findall(r'href="([^"]+\.gz)"', r.text)
    log(f"supplementary files: {files}")
    pref = [f for f in files if f.endswith("_assigned_reads.txt.gz")]
    cand2 = pref or [f for f in files if f.endswith((".txt.gz", ".csv.gz"))]
    if not cand2:
        raise SystemExit(f"no counts-like file found in {files}")
    cand = (cand2[0], SUP + cand2[0])
fname, url = cand
path = f"/kaggle/working/{fname}"
if not os.path.exists(path):
    log(f"download {url}")
    with requests.get(url, stream=True, timeout=3600) as resp:
        resp.raise_for_status()
        with open(path, "wb") as fh:
            for c in resp.iter_content(1 << 20):
                fh.write(c)

cnt = pd.read_csv(path, sep="\t", index_col=0)
log(f"counts matrix: {cnt.shape}, first cols: {list(cnt.columns)[:5]}")
# ensure genes x samples
if cnt.shape[0] < cnt.shape[1]:
    cnt = cnt.T
cnt.columns = [str(c).strip() for c in cnt.columns]
log(f"orientation: genes={cnt.shape[0]} samples={cnt.shape[1]}")
cols = list(cnt.columns)
log(f"all sample columns: {cols}")
# fail fast if sample naming doesn't match GEO labels (TRT_SEX_REP)
PREFIXES = ["ACA_12m", "CR_12m", "CON_12m", "GHRKO_5m", "GHRCON_5m", "RAP_12m",
            "SNELL_5m", "SNELLCON_5m", "ACA_6m", "CR_6m", "RAP_6m", "PROT_6m",
            "EST_6m", "MRCON_14m", "MR_14m", "CON_6m"]
missing = [p for p in PREFIXES if not any(c.startswith(p) for c in cols)]
if missing:
    raise SystemExit(f"sample prefixes not found in counts columns: {missing}; cols={cols}")
# keep only genuine sample columns (TRT_SEX_REP); drop helper columns (e.g. Length)
pat = re.compile(r"^[A-Z]+_\d+m_(F|M)_\d+$")
keep = [c for c in cols if pat.match(c)]
if len(keep) < len(cols):
    log(f"dropping non-sample columns: {[c for c in cols if not pat.match(c)]}")
    cnt = cnt[keep]
    cols = keep
log(f"sample columns used: {len(cols)}")

# ---- scoring ----
# counts rows are Ensembl gene IDs; genesets use gene symbols (verified: coverage was
# 0 without mapping). Map via mygene.info (Kaggle internet), sum duplicate symbols
# (transcript/gene collisions), keep unmapped rows as-is (universe-consistent ranks).
gs0 = load_genesets(GS_DIR)
if not any(g.startswith("ENSMUSG") for g in cnt.index):
    raise SystemExit("expected Ensembl gene IDs as rownames but none found")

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
log(f"mapped {len(sym_map)}/{cnt.shape[0]} Ensembl IDs to symbols")
cnt.index = [sym_map.get(g, g) for g in cnt.index]
n_before = cnt.shape[0]
cnt = cnt.groupby(level=0).sum()
log(f"after symbol aggregation: {cnt.shape[0]} rows (was {n_before})")

gs = load_genesets(GS_DIR)
genes = list(cnt.index)
cov = gs.coverage(genes)
log(f"coverage: {cov}")
if min(cov.values()) < 5:
    raise SystemExit(f"geneset coverage too low after mapping: {cov}")

# sanity: coverage of each sex arm's controls must be >0 (fail fast before deltas)
mat_log = norm_log(cnt.values.astype(np.float32)).astype(np.float64)
S = {ax: rank_score(mat_log, genes, hi, lo)
     for ax, hi, lo in gs.axes()}
cols = list(cnt.columns)
sample_lookup = {c: i for i, c in enumerate(cols)}

ARMS = [
    ("CR_12m",   "pharm_diet", "CR_12m",   "CON_12m"),
    ("CR_6m",    "pharm_diet", "CR_6m",    "CON_6m"),
    ("RAP_12m",  "pharm_diet", "RAP_12m",  "CON_12m"),
    ("RAP_6m",   "pharm_diet", "RAP_6m",   "CON_6m"),
    ("ACA_12m",  "pharm_diet", "ACA_12m",  "CON_12m"),
    ("ACA_6m",   "pharm_diet", "ACA_6m",   "CON_6m"),
    ("EST_6m",   "pharm_diet", "EST_6m",   "CON_6m"),
    ("PROT_6m",  "pharm_diet", "PROT_6m",  "CON_6m"),
    ("MR_14m",   "pharm_diet", "MR_14m",   "MRCON_14m"),
    ("GHRKO_5m", "genetic",    "GHRKO_5m", "GHRCON_5m"),
    ("SNELL_5m", "genetic",    "SNELL_5m", "SNELLCON_5m"),
]
PRIMARY_ARMS = {"CR_12m", "RAP_12m", "ACA_12m"}  # 8-month interventions
SEXES = ("F", "M")

def samples_with_prefix(prefix):
    out = []
    for c in cols:
        m = re.match(rf"^{re.escape(prefix)}_{SEXES[0]}_(\d+)$|^{re.escape(prefix)}_{SEXES[1]}_(\d+)$", c)
        if m:
            out.append(c)
    return sorted(out)

summary = {
    "dataset": "GSE131754", "tissue": "liver bulk", "platform": "RNA-seq NovaSeq",
    "genesets": "stage2 liver (locked)", "ref_spans": REF_SPANS,
    "categories_note": ("genetic = GHRKO/Snell dwarf: developmental-endocrine perturbations; "
                        "their maturation trajectory is intrinsically altered and any delta_M "
                        "must NOT be read as intervention-induced (user gate 2026-12-11)"),
    "arms": {}, "coverage": cov,
}

import scipy.stats as st
for arm, cat, trt, ctrl in ARMS:
    trt_cols = samples_with_prefix(trt)
    ctrl_cols = samples_with_prefix(ctrl)
    if not trt_cols or not ctrl_cols:
        log(f"skip {arm}: trt={len(trt_cols)} ctrl={len(ctrl_cols)}")
        continue
    primary = arm in PRIMARY_ARMS
    arm_res = {"category": cat, "primary": primary,
               "treated": trt_cols, "controls": ctrl_cols,
               "sexes": {}}
    for sex in SEXES:
        t_cols = [c for c in trt_cols if f"_{sex}_" in c]
        c_cols = [c for c in ctrl_cols if f"_{sex}_" in c]
        if not t_cols or len(c_cols) < 3:
            continue
        reg = {ax: register_delta(np.asarray(S[ax])[[sample_lookup[c] for c in c_cols]],
                                  REF_SPANS[ax]) for ax in REF_SPANS}
        if any(reg[ax]["sigma0"] == 0 for ax in reg):
            log(f"{arm} {sex}: sigma0=0 in some axis -> scores degenerate, record as insufficient (outcome 3)")
            arm_res["sexes"][sex] = {"delta_registration": reg, "n_ctrl": len(c_cols),
                                     "n_trt": len(t_cols), "samples": [], "quadrant": [],
                                     "target_hits": 0, "deltaA_neg_sig": 0,
                                     "dM_within_bio": 0, "cells_7_5_bio": {},
                                     "note": "sigma0=0, insufficient (outcome 3)"}
            continue
        rows = []
        pA_raw = []
        for c in t_cols:
            i = sample_lookup[c]
            row = {"sample": c}
            for ax, k in (("aging", "A"), ("maturation", "M"), ("functional_markers", "F")):
                delta = float(S[ax][i] - np.mean([S[ax][sample_lookup[x]] for x in c_cols]))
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
        arm_res["sexes"][sex] = {
            "delta_registration": reg,
            "n_ctrl": len(c_cols), "n_trt": len(t_cols),
            "samples": [{k: (json.dumps(v, default=float) if isinstance(v, dict) else v)
                         for k, v in r.items()} for r in rows],
            "quadrant": quad,
            "target_hits": int(sum(1 for q in prim_rows if q["target_quadrant"])),
            "deltaA_neg_sig": int(sum(1 for q in prim_rows if q["deltaA_negative_significant"])),
            "dM_within_bio": int(sum(1 for q in prim_rows if q["dM_within"])),
            "cells_7_5_bio": {k: sum(1 for q in prim_rows if q["cell_7_5_bio"] == k)
                              for k in set(q["cell_7_5_bio"] for q in prim_rows)},
        }
        log(f"{arm} {sex}: hits={arm_res['sexes'][sex]['target_hits']} "
            f"negSig={arm_res['sexes'][sex]['deltaA_neg_sig']} "
            f"dMwithin={arm_res['sexes'][sex]['dM_within_bio']}")
    summary["arms"][arm] = arm_res
    # per-arm CSVs
    os.makedirs(f"{OUT}/{arm}", exist_ok=True)
    for sex, d in arm_res["sexes"].items():
        pd.DataFrame(d["samples"]).to_csv(f"{OUT}/{arm}/samples_{sex}.csv", index=False)
        pd.DataFrame(d["quadrant"]).to_csv(f"{OUT}/{arm}/quadrant_{sex}.csv", index=False)

with open(f"{OUT}/f3_gse131754_summary.json", "w") as fh:
    json.dump(summary, fh, indent=1)

tot_hit = sum(d["target_hits"] for a in summary["arms"].values() for d in a["sexes"].values())
tot_neg = sum(d["deltaA_neg_sig"] for a in summary["arms"].values() for d in a["sexes"].values())
log(f"DONE: target_quadrant hits={tot_hit}, deltaA neg sig={tot_neg} across {len(summary['arms'])} arms")
