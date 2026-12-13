# F5 batch D-2 - GSE54848 (HDF -> iPSC reprogramming timecourse, 450K, Ohnuki).
# Olova 2019 reported eAge decline on this data. All four clocks (horvath2013,
# skinandblood, bohlin, knight) are 450K-native.
# Baseline reference = day-0 fibroblasts (pre-reprogramming) instead of a
# separate control cohort. Output: per-sample dual-clock table, eAge/devAge vs
# day plots, quadrant vs day0. Plus: Hou 2026 D+Q accession check via eutils.
# Pipeline identical to D-1 v6 (pyaging 0.6.4 + numpy 2.0.2 + methylprep shim).
import subprocess, time, os, sys, json, re, tarfile, glob, shutil
T0 = time.time()

def log(m):
    print(f"[{time.time()-T0:6.0f}s] {m}", flush=True)

def run(cmd, allow_fail=False):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0 and not allow_fail:
        log(f"CMD FAIL rc={r.returncode}: {' '.join(map(str, cmd))}")
        print(r.stderr[-2000:], flush=True)
        raise SystemExit(1)
    return r

OUT = "/kaggle/working"
TMP = "/tmp/gse54848"
os.makedirs(TMP, exist_ok=True)

# ---------- env ----------
log("pip install pyaging")
run(["pip", "install", "-q", "pyaging"])
log("pip install methylprep")
run(["pip", "install", "-q", "methylprep"], allow_fail=True)
log("pin numpy==2.0.2")
run(["pip", "install", "-q", "numpy==2.0.2"])

import numpy as np
if not np.__version__.startswith("2.0"):
    os.execv(sys.executable, [sys.executable] + sys.argv)

import pandas as pd
if not hasattr(pd.DataFrame, "append"):
    def _df_append(self, other, ignore_index=False, verify_integrity=False,
                   sort=False, *args, **kwargs):
        if isinstance(other, pd.Series):
            other = other.to_frame().T
        elif isinstance(other, list):
            other = pd.DataFrame(other)
        return pd.concat([self, other], ignore_index=ignore_index)
    pd.DataFrame.append = _df_append
if not hasattr(pd.Series, "append"):
    def _s_append(self, other, ignore_index=False, verify_integrity=False, *args, **kwargs):
        return pd.concat([self, other], ignore_index=ignore_index)
    pd.Series.append = _s_append

import pyaging as pg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
log(f"pyaging {getattr(pg, '__version__', 'unknown')} under numpy {np.__version__}")

# ---------- 1. GEO acquisition ----------
# Diagnose first: series root may 404 (wrong bucket/accession) or lack a
# series matrix (some submissions only have per-platform matrix files).
GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54848/"
import urllib.request

def fetch(url, dest):
    r = run(["wget", "-q", url, "-O", dest], allow_fail=True)
    if r.returncode != 0:
        raise RuntimeError(f"wget rc={r.returncode} for {url}")
    return dest

def http_get(url):
    return urllib.request.urlopen(url, timeout=60).read().decode()

log("probe series root")
try:
    root = http_get(GEO_URL)
    log("root OK: " + str(re.findall(r'href="([^"]+)"', root)))
except Exception as e:
    log(f"series root unreachable: {e}")
    raise SystemExit(1)

samples = None
log("attempt 1: series matrix")
try:
    fetch(GEO_URL + "matrix/GSE54848_series_matrix.txt.gz", os.path.join(TMP, "sm.txt.gz"))
    run(["gunzip", "-f", os.path.join(TMP, "sm.txt.gz")])
    sm_txt = open(os.path.join(TMP, "sm.txt")).read()
    raw_meta = {}
    for l in sm_txt.splitlines():
        if l.startswith("!Sample_"):
            key, *vals = l.rstrip("\n").split("\t")
            vals = [v.strip('"') for v in vals]
            if key in raw_meta:
                i = 2
                while f"{key}_{i}" in raw_meta:
                    i += 1
                raw_meta[f"{key}_{i}"] = vals
            else:
                raw_meta[key] = vals
    samples = pd.DataFrame({k.lstrip("!"): v for k, v in raw_meta.items()})
    log(f"series matrix OK: {samples.shape}")
except Exception as e:
    log(f"series matrix failed: {e}")

if samples is None:
    # attempt 2: per-platform matrix files listed under matrix/
    log("attempt 2: per-platform matrix listing")
    try:
        mlist = http_get(GEO_URL + "matrix/")
        cand = re.findall(r'href="([^"]+series_matrix[^"]+\.gz)"', mlist)
        log(f"matrix files: {cand}")
        if cand:
            fetch(GEO_URL + "matrix/" + cand[0], os.path.join(TMP, "sm2.txt.gz"))
            run(["gunzip", "-f", os.path.join(TMP, "sm2.txt.gz")])
            sm_txt = open(os.path.join(TMP, "sm2.txt")).read()
            raw_meta = {}
            for l in sm_txt.splitlines():
                if l.startswith("!Sample_"):
                    key, *vals = l.rstrip("\n").split("\t")
                    vals = [v.strip('"') for v in vals]
                    if key in raw_meta:
                        i = 2
                        while f"{key}_{i}" in raw_meta:
                            i += 1
                        raw_meta[f"{key}_{i}"] = vals
                    else:
                        raw_meta[key] = vals
            samples = pd.DataFrame({k.lstrip("!"): v for k, v in raw_meta.items()})
            log(f"per-platform matrix OK: {samples.shape}")
    except Exception as e:
        log(f"per-platform matrix failed: {e}")

if samples is None:
    # attempt 3: SOFT full for all samples
    log("attempt 3: SOFT targ=SAMPLE view=full")
    soft = http_get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54848&targ=SAMPLE&form=text&view=full")
    recs = []
    cur = {}
    for l in soft.splitlines():
        if l.startswith("^SAMPLE = "):
            if cur:
                recs.append(cur)
            cur = {"Sample_geo_accession": l.split("= ")[1].strip()}
        elif l.startswith("!Sample_") and cur is not None:
            key, _, val = l.partition(" = ")
            key = key.lstrip("!").replace(" ", "_")
            cur.setdefault(key, []).append(val.strip('"'))
    if cur:
        recs.append(cur)
    norm = {}
    for r in recs:
        for k, v in r.items():
            val = ";".join(v) if isinstance(v, list) else str(v)
            norm.setdefault(k, []).append(val)
    samples = pd.DataFrame(norm)
    log(f"SOFT samples: {samples.shape}; cols: {samples.columns.tolist()[:20]}")

if samples is None or len(samples) == 0:
    log("NO SAMPLE METADATA - ABORT")
    raise SystemExit(1)

n_samp = len(samples)
samples.to_csv(os.path.join(OUT, "gse54848_sample_table.csv"), index=False)

title_col = [c for c in samples.columns if "title" in c.lower()][0]
geo_col = [c for c in samples.columns if "geo_accession" in c.lower()][0]

# timepoint from any field: "day N" or "D+ N" or iPSC
def get_day(row):
    s = " ".join(str(x) for x in row.values)
    if re.search(r"(?i)ipsc", s) and not re.search(r"day\s*\d", s):
        return None  # iPSC endpoint - day resolved below
    m = re.search(r"(?i)day\s*[-+]?\s*(\d+)", s)
    if m:
        return int(m.group(1))
    m = re.search(r"(?i)\bD\s*[-+]?\s*(\d+)\b", s)
    if m:
        return int(m.group(1))
    return None

def get_is_ipsc(row):
    s = " ".join(str(x) for x in row.values).lower()
    return bool(re.search(r"ipsc", s))

def get_label(row):
    s = " ".join(str(x) for x in row.values)
    t = str(row[title_col]).lower()
    # explicit passage / reference lines first
    m = re.match(r"(?i)^\s*p\s*(\d)", t)
    if m:
        return f"iPSC_p{m.group(1)}"
    if re.search(r"(?i)h9", t):
        return "hESC_H9"
    if re.search(r"(?i)201b7", t):
        return "iPSC_201B7"
    if re.search(r"(?i)ipsc", s) and not re.search(r"day\s*\d", s):
        return "iPSC_end"
    m = re.search(r"(?i)day\s*[-+]?\s*(\d+)", s)
    if m:
        return f"day{int(m.group(1))}"
    m = re.search(r"(?i)\bD\s*[-+]?\s*(\d+)\b", s)
    if m:
        return f"day{int(m.group(1))}"
    return "UNKNOWN"

samples["label"] = samples.apply(get_label, axis=1)
log("label counts: " + str(samples["label"].value_counts().to_dict()))
for _, r in samples.iterrows():
    log(f"  {r[geo_col]} | title={r[title_col]} | label={r['label']}")

# supplementary listing
try:
    listing = urllib.request.urlopen(GEO_URL + "suppl/", timeout=60).read().decode()
    files = re.findall(r'href="([^"]+)"', listing)
    files = [f for f in files if not f.startswith("?") and not f.startswith("/")]
    log(f"suppl files: {files}")
except Exception as e:
    log(f"FTP listing failed: {e}")
    files = []

# ---------- 2. beta matrix ----------
betas = None

# PRIMARY: tar per-sample tables (columns are GSM IDs, mappable by construction)
TAR = [f for f in files if f.endswith((".tar", ".tar.gz", ".tgz"))]
tar_path, tar_names = None, None
if TAR:
    tar_path = os.path.join(TMP, TAR[0])
    log(f"downloading {TAR[0]}")
    run(["wget", "-q", GEO_URL + "suppl/" + TAR[0], "-O", tar_path])
    with tarfile.open(tar_path) as tf:
        tar_names = tf.getnames()
    log(f"tar members ({len(tar_names)}): {tar_names[:10]}")
    gsm_pat = re.compile(r"(GSM\d+)")
    member_by_gsm = {}
    for n in tar_names:
        m = gsm_pat.search(os.path.basename(n))
        if m:
            member_by_gsm[m.group(1)] = n
    our_gsms = set(samples[geo_col].astype(str))
    have = sorted(our_gsms & set(member_by_gsm))
    log(f"our GSMs in tar: {len(have)}/{len(our_gsms)}")
    if len(have) >= 20:
        with tarfile.open(tar_path) as tf:
            fh = tf.extractfile(member_by_gsm[have[0]])
            df0 = pd.read_csv(fh, sep="\t", nrows=3)
        log(f"per-sample table cols: {list(df0.columns)}")
        beta_col = next((c for c in df0.columns if re.search(r'(?i)beta', c)), None)
        if beta_col:
            ser = {}
            with tarfile.open(tar_path) as tf:
                for g in have:
                    fh = tf.extractfile(member_by_gsm[g])
                    df = pd.read_csv(fh, sep="\t", index_col=0)
                    ser[g] = df[beta_col]
            betas = pd.DataFrame(ser)
            log(f"beta matrix from per-sample tables: {betas.shape}; col={beta_col}")
        else:
            log("no beta col in per-sample tables")
    else:
        log("fewer than 20 of our GSMs matched tar members")

# SECONDARY: combined signal-intensities file (stems must map to sample keys)
processed = [f for f in files if re.search(r'(?i)(signal|bet|meth|mval|non_norm|norm).*\.(csv|txt|tsv|gz|pkl)', f) and not re.search(r'(?i)idat', f)]
log(f"candidate processed files: {processed}")

if betas is None and processed:
    for f in processed:
        try:
            p = os.path.join(TMP, f)
            fetch(GEO_URL + "suppl/" + f, p)
            log(f"downloaded {f} ({os.path.getsize(p)/1e6:.1f} MB)")
            if f.endswith(".gz") and not f.endswith(".csv.gz"):
                run(["gunzip", "-f", p])
                p = p[:-3]
            # find the real header row (files start with '# ' comment lines)
            with open(p) as fh:
                first_lines = [next(fh).rstrip("\n") for _ in range(8)]
            header_idx = next((i for i, l in enumerate(first_lines)
                               if l.startswith("ID_REF") or l.startswith('"ID_REF"')), None)
            log(f"first lines: {[l[:60] for l in first_lines]}")
            if header_idx is None:
                log("no ID_REF header row in first 8 lines; abort this file")
                continue
            # GSM order row: the line above ID_REF lists GSM IDs in column order
            gsm_row = None
            for l in first_lines[:header_idx]:
                found = re.findall(r"GSM\d+", l)
                if len(found) >= 20:
                    gsm_row = found
                    break
            log(f"GSM order row: n={len(gsm_row) if gsm_row else 0} head={gsm_row[:4] if gsm_row else None}")
            head = pd.read_csv(p, sep="\t", skiprows=header_idx, nrows=2)
            cols = list(head.columns)
            log(f"signal file: {len(cols)} columns; first 12: {cols[:12]}")
            beta_cols = [c for c in cols if re.search(r'(?i)avg_?beta', c)]
            meth_cols = [c for c in cols if re.search(r'(?i)(?<!un)methylated', c)]
            unmeth_cols = [c for c in cols if re.search(r'(?i)unmethylated', c)]
            log(f"beta={len(beta_cols)} meth={len(meth_cols)} unmeth={len(unmeth_cols)}")
            if beta_cols:
                sig = pd.read_csv(p, sep="\t", skiprows=header_idx, index_col=0)
                betas = sig[beta_cols]
                betas.columns = [re.sub(r'(?i)[._\s]*avg_?beta[._\s]*', '', c).strip("._- ") for c in beta_cols]
                log(f"beta matrix from AVG_Beta cols: {betas.shape}; cols[:5]={list(betas.columns)[:5]}")
                break
            if meth_cols and unmeth_cols and len(meth_cols) == len(unmeth_cols):
                sig = pd.read_csv(p, sep="\t", skiprows=header_idx, index_col=0)
                def stem_of_col(c):
                    return re.sub(r'(?i)[._\s-]*(?:un)?methylated[._\s-]*signal[._\s-]*$', '', c).strip("._- ")
                def stem_pair(cols_list):
                    g = {}
                    for c in cols_list:
                        g.setdefault(stem_of_col(c), []).append(c)
                    return g
                mg, ug = stem_pair(meth_cols), stem_pair(unmeth_cols)
                common = sorted(set(mg) & set(ug))
                log(f"stems: {common[:5]} (n={len(common)})")
                if common:
                    betas = pd.DataFrame(index=sig.index,
                                         columns=common,
                                         data={s: sig[mg[s][0]] / (sig[mg[s][0]] + sig[ug[s][0]]) for s in common})
                    # rename SAMPLE-N stems to GSMs via the column-order GSM row
                    if gsm_row:
                        ren, ok = {}, True
                        for s in common:
                            m = re.search(r"(\d+)\s*$", s)
                            i = int(m.group(1)) if m else None
                            if i is None or i < 1 or i > len(gsm_row):
                                ok = False
                                break
                            ren[s] = gsm_row[i - 1]
                        if ok:
                            betas = betas.rename(columns=ren)
                            log(f"stems renamed to GSMs via order row: {list(betas.columns)[:4]}")
                        else:
                            log("stem index mapping failed; keeping stems")
                    log(f"beta matrix from meth/unmeth: {betas.shape}")
                    break
            log(f"unrecognized signal format; col dump: {cols[:40]}")
        except Exception as e:
            log(f"  processed file {f} failed: {e}")

if betas is None:
    # last resort: IDATs (if tar actually contains them) -> methylprep
    if tar_path and tar_names:
        with tarfile.open(tar_path) as tf:
            tf.extractall(TMP)
    idats = glob.glob(os.path.join(TMP, "**", "*idat*"), recursive=True)
    log(f"IDAT files found: {len(idats)}")
    if len(idats) < 2:
        log("no beta source available - ABORT")
        raise SystemExit(1)
    log("methylprep run_pipeline (450k)")
    from methylprep import run_pipeline
    dfs = None
    for kwargs in (dict(array_type="450k", betas=True, meta_data_frame=False, make_sample_sheet=True),):
        try:
            dfs = run_pipeline(data_dir=TMP, **kwargs)
            log(f"run_pipeline OK with {kwargs}: {type(dfs)}")
            break
        except BaseException as e:
            log(f"run_pipeline {kwargs} failed: {type(e).__name__}: {str(e)[:200]}")
            dfs = None
    if dfs is None:
        log("CLI fallback")
        run(["python", "-m", "methylprep", "process", "-d", TMP,
             "--array_type", "450k", "--noob"], allow_fail=True)
        cand = (glob.glob(os.path.join(TMP, "**", "*beta*.pkl*"), recursive=True) +
                glob.glob(os.path.join(TMP, "**", "*beta*.csv*"), recursive=True))
        log(f"CLI beta files: {cand}")
    if isinstance(dfs, pd.DataFrame):
        betas = dfs
        log(f"methylprep beta matrix (single df): {betas.shape}; columns: {list(betas.columns)[:5]}")
    elif isinstance(dfs, list):
        cols = []
        for i, s in enumerate(dfs):
            if hasattr(s, "get_beta"):
                col = s.get_beta()
            elif isinstance(s, pd.DataFrame):
                col = s["beta_value"] if "beta_value" in s.columns else s.iloc[:, 0]
            else:
                col = s
            name = str(col.name) if col.name is not None else f"sample_{i}"
            cols.append(col.rename(name))
        betas = pd.concat(cols, axis=1)
        log(f"methylprep beta matrix (concat): {betas.shape}")

if betas is None:
    log("NO BETA MATRIX - ABORT")
    raise SystemExit(1)

# ---------- 2b. sanity gate: columns mappable to our samples, non-constant ----------
betas.columns = [str(c) for c in betas.columns]
_key_set = set()
for _, _r in samples.iterrows():
    _key_set.add(str(_r[geo_col]))
    _key_set.add(str(_r[title_col]))
mapped = sum(1 for c in betas.columns if c in _key_set or any(str(k) and str(k) in c for k in _key_set))
log(f"sanity: {mapped}/{betas.shape[1]} columns map to sample keys")
if mapped < 20:
    log(f"columns un-mappable to samples; dump: {list(betas.columns)[:12]} - ABORT")
    raise SystemExit(1)
if betas.drop_duplicates().shape[0] <= 1:
    log("constant beta matrix (identical rows) - ABORT")
    raise SystemExit(1)
log("sanity gate passed")

# ---------- 3. clocks ----------
CLOCKS_AGING = ["horvath2013", "skinandblood"]
CLOCKS_DEV = ["bohlin", "knight"]
all_feats = []
for c in CLOCKS_AGING + CLOCKS_DEV:
    m = pg.pred.load_clock(c, verbose=False)
    all_feats.extend(m.features)
all_feats = list(dict.fromkeys(all_feats))
log(f"feature union: {len(all_feats)}")

if betas.shape[0] > betas.shape[1] and str(betas.index[0]).startswith("cg"):
    mat = betas.T
else:
    mat = betas
mat.columns = [str(c) for c in mat.columns]
mat.index = [str(i) for i in mat.index]
common = [f for f in all_feats if f in mat.columns]
missing = [f for f in all_feats if f not in mat.columns]
log(f"beta matrix: {mat.shape}; clock features present: {len(common)}/{len(all_feats)}; missing: {len(missing)}")

df_in = mat.reindex(columns=all_feats)
df_in.to_csv(os.path.join(OUT, "gse54848_clockfeat_betas.csv.gz"), compression="gzip")
log(f"saved clock-feature beta subset {df_in.shape} to working")
try:
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="knn", verbose=False)
except Exception as e:
    log(f"knn imputation failed ({e}); fallback mean")
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="mean", verbose=False)
log(f"adata: X={adata.shape}")
pg.pred.predict_age(adata, clock_names=CLOCKS_AGING + CLOCKS_DEV, verbose=False)
res = adata.obs.copy()
log(f"predicted columns: {list(res.columns)}")

# ---------- 4. dual-clock analysis vs day0 baseline ----------
res.index.name = "sample_id"
res = res.reset_index()
supp_cols = [c for c in samples.columns if "supplementary" in c.lower()]
key2label = {}
for _, r in samples.iterrows():
    sentrix = None
    for c in supp_cols:
        m = re.search(r"(\d{9,10}_[A-Z]\d{2}[A-Z]?\d?)", str(r[c]), re.I)
        if m:
            sentrix = m.group(1)
            break
    for k in filter(None, {str(r[geo_col]), str(r[title_col]), sentrix}):
        key2label[k] = r["label"]
    # also register sentrix base id
    if sentrix:
        key2label[sentrix.split("_")[0] + "_" + sentrix.split("_")[1]] = r["label"]

def match_label(sid):
    sid = str(sid)
    if sid in key2label:
        return key2label[sid]
    s_low = sid.lower()
    for k, v in key2label.items():
        if k and len(k) > 3 and (k.lower() in s_low or s_low in k.lower()):
            return v
    m = re.match(r"(\d{9,10})_", sid)
    if m:
        for k, v in key2label.items():
            if k and k.startswith(m.group(1)):
                return v
    return None

res["label"] = res["sample_id"].apply(match_label)
log("label counts after match: " + str(res["label"].value_counts().to_dict()))
unmatched = res[res["label"].isna() | (res["label"] == "UNKNOWN")]["sample_id"].tolist()
if unmatched:
    log(f"UNMATCHED: {unmatched}")

def day_of(label):
    m = re.match(r"day(\d+)", str(label))
    if m:
        return int(m.group(1))
    if str(label).startswith("iPSC"):
        return 99  # reprogramming endpoint
    if str(label).startswith("hESC"):
        return 100  # pluripotent reference
    return np.nan
res["day_num"] = res["label"].apply(day_of)

baseline_labels = ["day0"] + [l for l in res["label"].unique() if str(l).startswith("day0")]
base = res[res["label"].isin(baseline_labels)]
log(f"baseline n={len(base)}")
for c in CLOCKS_AGING + CLOCKS_DEV:
    mu, sd = base[c].mean(), base[c].std(ddof=1)
    if sd == 0 or np.isnan(sd):
        sd = 1.0
    res[f"{c}_z"] = (res[c] - mu) / sd
res["aging_z"] = res[[f"{c}_z" for c in CLOCKS_AGING]].mean(axis=1)
res["dev_z"] = res[[f"{c}_z" for c in CLOCKS_DEV]].mean(axis=1)

def quadrant(r):
    if str(r["label"]).startswith("day0") or pd.isna(r["day_num"]) or r["day_num"] == 0:
        return "day0_baseline"
    az, dz = r["aging_z"], r["dev_z"]
    if az < 0 and dz >= 0:
        return "Q_young+dev_old(decouple)"
    if az < 0 and dz < 0:
        return "Q_young+dev_young(co-reset)"
    if az >= 0 and dz < 0:
        return "Q_old+dev_young"
    return "Q_old+dev_old"
res["quadrant"] = res.apply(quadrant, axis=1)
log("quadrant counts: " + str(res["quadrant"].value_counts().to_dict()))
res.to_csv(os.path.join(OUT, "gse54848_dualclock_results.csv"), index=False)

summary = {
    "dataset": "GSE54848",
    "n_samples": int(len(res)),
    "label_counts": res["label"].value_counts().to_dict(),
    "quadrant_counts": res["quadrant"].value_counts().to_dict(),
    "clocks": CLOCKS_AGING + CLOCKS_DEV,
    "feature_coverage": {"union": len(all_feats), "present": len(common), "missing": len(missing)},
    "label_medians": {l: {c: float(res[res["label"] == l][c].median()) for c in CLOCKS_AGING + CLOCKS_DEV}
                      for l in res["label"].dropna().unique()},
}
with open(os.path.join(OUT, "gse54848_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)
log("label medians: " + json.dumps(summary["label_medians"]))

# plots: clocks vs day
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for c in CLOCKS_AGING:
    axes[0].scatter(res["day_num"], res[c], label=c, alpha=0.7)
for c in CLOCKS_DEV:
    axes[1].scatter(res["day_num"], res[c], label=c, alpha=0.7)
axes[0].set_xlabel("reprogramming day"); axes[0].set_ylabel("predicted age (yrs)")
axes[0].set_title("aging clocks vs day"); axes[0].legend()
axes[1].set_xlabel("reprogramming day"); axes[1].set_ylabel("predicted GA (wks equiv)")
axes[1].set_title("developmental clocks vs day"); axes[1].legend()
fig.savefig(os.path.join(OUT, "gse54848_clocks_vs_day.png"), dpi=150)
plt.close(fig)

# quadrant scatter
fig, ax = plt.subplots(figsize=(7, 6))
for l, sub in res.groupby("label"):
    ax.scatter(sub["aging_z"], sub["dev_z"], label=str(l), s=60, alpha=0.7)
ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
ax.set_xlabel("aging-clock z (vs day0)"); ax.set_ylabel("dev-clock z (vs day0)")
ax.set_title("GSE54848 dual-clock plane (baseline = day0 fibroblasts)")
ax.legend(fontsize=8)
fig.savefig(os.path.join(OUT, "gse54848_dualclock_scatter.png"), dpi=150)
plt.close(fig)

# ---------- 5. Hou 2026 D+Q accession check (eutils via Kaggle network) ----------
log("--- Hou 2026 D+Q accession check ---")
try:
    import urllib.parse
    q = urllib.parse.quote(
        'Hou J[Author] AND (senolytic OR dasatinib OR quercetin) AND (mice OR mouse) AND 2026[PDAT]')
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={q}&retmode=json"
    r1 = json.loads(urllib.request.urlopen(url, timeout=60).read())
    pmids = r1["esearchresult"].get("idlist", [])
    log(f"PMIDs: {pmids}")
    if "42310394" in pmids or pmids:
        for pmid in pmids[:3]:
            u2 = (f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=pubmed&db=gds&id={pmid}"
                  f"&retmode=json")
            try:
                r2 = json.loads(urllib.request.urlopen(u2, timeout=60).read())
                links = r2.get("linksets", [{}])[0].get("linksetdbs", [])
                accs = [x["id"] for lb in links for x in lb.get("links", [])]
                log(f"  PMID {pmid} GDS links: {accs[:20]}")
            except Exception as e2:
                log(f"  PMID {pmid} elink failed: {e2}")
except Exception as e:
    log(f"eutils check failed: {e}")

log("DONE D-2")
