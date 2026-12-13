# F5 batch D-1 - GSE182991 (HGPS blood EPIC, Bejaoui/El Hajj, Aging Cell 2022).
# 27 samples: 15 progeroid laminopathies (HGA x5 = HGPS main group,
# PSABLDNA x7 = other progeroid, UHGA x3) + 12 controls. Raw IDAT 542MB.
# Clocks: aging = horvath2013 + skinandblood; developmental = bohlin + knight.
# Pipeline: env lock (numpy 2.0.2) -> GEO acquisition -> IDAT->beta (methylprep,
# or processed matrix if GEO provides one) -> pyaging AnnData workflow ->
# dual-clock table + decoupling quadrant -> small outputs to /kaggle/working.
# RAW DATA STAYS IN /tmp.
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
TMP = "/tmp/gse182991"
os.makedirs(TMP, exist_ok=True)

# ---------- env ----------
log("pip install pyaging")
run(["pip", "install", "-q", "pyaging"])
log("pip install methylprep (IDAT->beta)")
run(["pip", "install", "-q", "methylprep"], allow_fail=True)
log("pin numpy==2.0.2")
run(["pip", "install", "-q", "numpy==2.0.2"])

import numpy as np
if not np.__version__.startswith("2.0"):
    os.execv(sys.executable, [sys.executable] + sys.argv)

import pandas as pd
import pyaging as pg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
log(f"pyaging {getattr(pg, '__version__', 'unknown')} under numpy {np.__version__}")

# ---------- 1. GEO acquisition ----------
GSM_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182991/"
import urllib.request

def fetch(url, dest):
    run(["wget", "-q", url, "-O", dest])
    return dest

log("download series matrix")
fetch(GSM_URL + "matrix/GSE182991_series_matrix.txt.gz", os.path.join(TMP, "sm.txt.gz"))
run(["gunzip", "-f", os.path.join(TMP, "sm.txt.gz")])
sm_txt = open(os.path.join(TMP, "sm.txt")).read()

# parse sample metadata from !Sample_* lines (tab-separated, aligned by sample)
raw_meta = {}
order = []
for l in sm_txt.splitlines():
    if l.startswith("!Sample_"):
        key, *vals = l.rstrip("\n").split("\t")
        vals = [v.strip('"') for v in vals]
        if key in raw_meta:
            # duplicate keys (multiple characteristics lines) -> suffix
            i = 2
            while f"{key}_{i}" in raw_meta:
                i += 1
            raw_meta[f"{key}_{i}"] = vals
        else:
            raw_meta[key] = vals
        order.append(key)
log(f"!Sample_ keys: {order}")
n_samp = len(raw_meta.get("!Sample_geo_accession", []))
log(f"n samples: {n_samp}")
samples = pd.DataFrame({k.lstrip("!"): v for k, v in raw_meta.items()})
title_col = "Sample_title" if "Sample_title" in samples.columns else samples.columns[0]
log(f"series matrix sample table: {samples.shape}")
log("columns: " + str(samples.columns.tolist()))
samples.to_csv(os.path.join(OUT, "gse182991_sample_table.csv"), index=False)

# derive group labels from Sample_characteristics "disease state:" (GEO-verified:
# UHGABLDNA172/351/480 are classical HGPS despite title; UHGABDNA481 is Control
# despite title - title prefixes are NOT reliable, use the characteristics field)
disease_col = [c for c in samples.columns if c.startswith("Sample_characteristics") and
               samples[c].astype(str).str.contains("disease state").any()]
log(f"disease state columns: {disease_col}")

def get_group(row):
    for c in disease_col:
        s = str(row[c]).lower()
        if "disease state" in s:
            if "classical" in s and "non-classical" not in s:
                return "HGPS"
            if "non-classical" in s or "progeroid" in s:
                return "PSABLDNA"
            if "control" in s:
                return "CTRL"
    s = " ".join(str(x) for x in row.values).upper()
    if "PSABL" in s:
        return "PSABLDNA"
    if "CONTROL" in s:
        return "CTRL"
    return "UNKNOWN"

samples["group"] = samples.apply(get_group, axis=1)
log("group counts: " + str(samples["group"].value_counts().to_dict()))
# chronological age from characteristics
def get_age(row):
    for c in samples.columns:
        if c.startswith("Sample_characteristics"):
            m = re.search(r"age:\s*(\d+\.?\d*)", str(row[c]))
            if m:
                return float(m.group(1))
    return np.nan
samples["chrono_age"] = samples.apply(get_age, axis=1)
log(f"chrono ages: {samples['chrono_age'].tolist()}")
# log each row's title + group for verification
title_col = [c for c in samples.columns if "title" in c.lower()][0]
geo_col = [c for c in samples.columns if "geo_accession" in c.lower()][0]
for _, r in samples.iterrows():
    log(f"  {r[geo_col]} | title={r[title_col]} | group={r['group']}")

# supplementary listing
try:
    listing = urllib.request.urlopen(GSM_URL + "suppl/", timeout=60).read().decode()
    files = re.findall(r'href="([^"]+)"', listing)
    files = [f for f in files if not f.startswith("?") and not f.startswith("/")]
    log(f"suppl files: {files}")
except Exception as e:
    log(f"FTP listing failed: {e}")
    files = []

# ---------- 2. beta matrix ----------
betas = None
processed = [f for f in files if re.search(r'(?i)(bet|meth|mval|non_norm|norm).*\.(csv|txt|tsv|gz|pkl)', f) and not re.search(r'(?i)idat', f)]
log(f"candidate processed files: {processed}")

if processed:
    for f in processed:
        try:
            p = os.path.join(TMP, f)
            fetch(GSM_URL + "suppl/" + f, p)
            log(f"downloaded {f} ({os.path.getsize(p)/1e6:.1f} MB)")
            if f.endswith(".gz"):
                run(["gunzip", "-f", p])
                p = p[:-3]
            for sep in (None, ",", "\t"):
                try:
                    df = pd.read_csv(p, sep=sep, index_col=0, nrows=5)
                    log(f"  read preview sep={sep}: shape={df.shape} cols={list(df.columns)[:4]}")
                    break
                except Exception as e:
                    log(f"  sep={sep} failed: {str(e)[:120]}")
            betas = pd.read_csv(p, sep=sep, index_col=0)
            log(f"processed beta matrix loaded: {betas.shape}")
            break
        except Exception as e:
            log(f"  processed file {f} failed: {e}")

if betas is None:
    idat_tar = [f for f in files if f.endswith((".tar", ".tar.gz", ".tgz"))]
    log(f"IDAT tars: {idat_tar}")
    for t in idat_tar:
        p = os.path.join(TMP, t)
        log(f"downloading {t} (large)")
        run(["wget", "-q", GSM_URL + "suppl/" + t, "-O", p])
        log(f"downloaded {os.path.getsize(p)/1e6:.0f} MB, extracting")
        with tarfile.open(p) as tf:
            tf.extractall(TMP)
    idats = glob.glob(os.path.join(TMP, "**", "*idat"), recursive=True) + \
            glob.glob(os.path.join(TMP, "**", "*.idat.gz"), recursive=True)
    log(f"IDAT files found: {len(idats)}")
    if len(idats) < 2:
        log("no IDATs extracted - ABORT")
        samples.to_csv(os.path.join(OUT, "gse182991_sample_table.csv"), index=False)
        raise SystemExit(1)
    log("methylprep: introspect then invoke")
    import inspect
    try:
        from methylprep import run_pipeline
        log(f"run_pipeline sig: {inspect.signature(run_pipeline)}")
    except Exception as e:
        run_pipeline = None
        log(f"run_pipeline import failed: {e}")
    betas = None
    dfs = None
    if run_pipeline is not None:
        # methylprep still uses pd.DataFrame.append (removed in pandas 2.x) while
        # pyaging requires pandas>=2.2 - shim .append back via concat.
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
        log("pandas.append shim installed")
        # NOTE: methylprep's param checker sys.exit()s (SystemExit) on bad kwargs
        # - catch BaseException. Valid args from v3 signature: array_type, betas,
        # meta_data_frame, sesame, poobah, make_sample_sheet...
        attempts = [
            dict(array_type="epic", betas=True, meta_data_frame=False, make_sample_sheet=True),
        ]
        for kwargs in attempts:
            try:
                dfs = run_pipeline(data_dir=TMP, **kwargs)
                log(f"run_pipeline OK with {kwargs}: {type(dfs)} len={len(dfs)}")
                break
            except BaseException as e:
                log(f"run_pipeline {kwargs} failed: {type(e).__name__}: {str(e)[:200]}")
                dfs = None
    if dfs is None:
        log("CLI fallback: python -m methylprep process")
        run(["python", "-m", "methylprep", "process", "-d", TMP,
             "--array_type", "epic", "--noob"], allow_fail=True)
        # CLI writes beta pickles/csvs into TMP; load them
        cand = (glob.glob(os.path.join(TMP, "**", "*beta*.pkl*"), recursive=True) +
                glob.glob(os.path.join(TMP, "**", "*beta*.csv*"), recursive=True))
        log(f"CLI beta files: {cand}")
        if cand:
            ser = []
            for p in cand:
                try:
                    obj = pd.read_pickle(p)
                    ser.append((os.path.basename(p), obj))
                except Exception:
                    try:
                        ser.append((os.path.basename(p), pd.read_csv(p, index_col=0)))
                    except Exception as e:
                        log(f"  {p} load failed: {e}")
            cols = []
            for name, obj in ser:
                if isinstance(obj, pd.DataFrame):
                    if "beta_value" in obj.columns:
                        col = obj["beta_value"]
                    else:
                        col = obj.iloc[:, 0]
                else:
                    col = obj
                cols.append(col.rename(name))
            if cols:
                betas = pd.concat(cols, axis=1)
                log(f"CLI beta matrix: {betas.shape}")
    if isinstance(dfs, pd.DataFrame):
        # betas=True + meta_data_frame=False returns ONE wide DataFrame (cpg x sample)
        betas = dfs
        log(f"methylprep beta matrix (single df): {betas.shape}; columns: {list(betas.columns)[:5]}")
    elif dfs is not None:
        cols = []
        for i, s in enumerate(dfs):
            if hasattr(s, "get_beta"):
                col = s.get_beta()
            elif isinstance(s, pd.DataFrame):
                if "beta_value" in s.columns:
                    col = s["beta_value"]
                elif s.shape[1] == 1:
                    col = s.iloc[:, 0]
                else:
                    col = s.iloc[:, 0]
                    log(f"  df {i} has {s.shape[1]} cols; taking first: {list(s.columns)[:3]}")
            else:
                col = s
            name = str(col.name) if col.name is not None else f"sample_{i}"
            cols.append(col.rename(name))
        betas = pd.concat(cols, axis=1)
        log(f"methylprep beta matrix (concat): {betas.shape}; columns: {list(betas.columns)[:5]}")

# ---------- 3. clocks via pyaging AnnData workflow ----------
CLOCKS_AGING = ["horvath2013", "skinandblood"]
CLOCKS_DEV = ["bohlin", "knight"]

# feature union across clocks; missing cpgs -> NaN -> knn imputation
all_feats = []
feat_map = {}
for c in CLOCKS_AGING + CLOCKS_DEV:
    m = pg.pred.load_clock(c, verbose=False)
    fl = list(m.features)
    feat_map[c] = fl
    all_feats.extend(fl)
all_feats = list(dict.fromkeys(all_feats))
log(f"feature union: {len(all_feats)}")

# orient betas: cpg rows x sample cols -> samples x cpgs
if betas.shape[0] > betas.shape[1] and betas.index[0].startswith("cg"):
    mat = betas.T
else:
    mat = betas
mat.columns = [str(c) for c in mat.columns]
mat.index = [str(i) for i in mat.index]
common = [f for f in all_feats if f in mat.columns]
missing = [f for f in all_feats if f not in mat.columns]
log(f"beta matrix: {mat.shape}; clock features present: {len(common)}/{len(all_feats)}; missing: {len(missing)}")

df_in = mat.reindex(columns=all_feats)  # missing cols -> NaN
# resilience: save the clock-feature subset so downstream bugs never re-trigger
# the ~40-min methylprep processing
df_in.to_csv(os.path.join(OUT, "gse182991_clockfeat_betas.csv.gz"), compression="gzip")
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

# ---------- 4. dual-clock analysis ----------
# align sample ids: res index = column names of mat (GSM, title, or sentrix id)
res.index.name = "sample_id"
res = res.reset_index()
res["group"] = "UNKNOWN"
sm_titles = samples[title_col].astype(str).tolist()
sm_gsms = samples[geo_col].astype(str).tolist()
supp_cols = [c for c in samples.columns if "supplementary" in c.lower()]
sentrix = []
for _, r in samples.iterrows():
    s = " ".join(str(r[c]) for c in supp_cols)
    m = re.search(r"(\d{9,10}_[A-Z]\d{2}[A-Z]?\d?)", s, re.I)
    sentrix.append(m.group(1) if m else None)
key2title = {}
for g, t, sx in zip(sm_gsms, sm_titles, sentrix):
    for k in filter(None, {g, t, sx}):
        key2title[k] = t
log(f"match keys: {len(key2title)} (sentrix present: {sum(1 for s in sentrix if s)}/{n_samp})")

def match_title(sid):
    sid = str(sid)
    if sid in key2title:
        return key2title[sid]
    s_low = sid.lower()
    for k, t in key2title.items():
        if k and len(k) > 3 and (k.lower() in s_low or s_low in k.lower()):
            return t
    m = re.match(r"(\d{9,10})_", sid)
    if m:
        for k, t in key2title.items():
            if k and k.startswith(m.group(1)):
                return t
    return None

res["matched_title"] = res["sample_id"].apply(match_title)
gmap = dict(zip(sm_titles, samples["group"]))
res["group"] = res["matched_title"].map(gmap).fillna("UNKNOWN")
log("group counts after match: " + str(res["group"].value_counts().to_dict()))
unmatched = res[res["group"] == "UNKNOWN"]["sample_id"].tolist()
if unmatched:
    log(f"UNMATCHED samples: {unmatched}")

ctrl = res[res["group"] == "CTRL"]
for c in CLOCKS_AGING + CLOCKS_DEV:
    mu, sd = ctrl[c].mean(), ctrl[c].std(ddof=1)
    if sd == 0 or np.isnan(sd):
        sd = 1.0
    res[f"{c}_z"] = (res[c] - mu) / sd
    res[f"{c}_ctrlMean"] = mu
    res[f"{c}_ctrlSd"] = sd

# aging acceleration vs chronological age (parsed earlier from characteristics)
amap = dict(zip(samples[title_col].astype(str), samples["chrono_age"]))
res["chrono_age"] = res["matched_title"].map(amap)
log(f"chrono_age coverage: {res['chrono_age'].notna().sum()}/{len(res)}")

for c in CLOCKS_AGING:
    res[f"{c}_accel"] = res[c] - res["chrono_age"]

# decoupling quadrant: z_eAge vs z_dev (aging z = mean of two aging clocks; dev z = mean of two dev clocks)
res["aging_z"] = res[[f"{c}_z" for c in CLOCKS_AGING]].mean(axis=1)
res["dev_z"] = res[[f"{c}_z" for c in CLOCKS_DEV]].mean(axis=1)

def quadrant(r):
    if r["group"] == "CTRL":
        return "CTRL"
    az, dz = r["aging_z"], r["dev_z"]
    if az >= 0 and dz >= 0:
        return "Q1 aged+dev_old"
    if az >= 0 and dz < 0:
        return "Q2 aged+dev_young(decouple)"
    if az < 0 and dz >= 0:
        return "Q3 young+dev_old(decouple)"
    return "Q4 young+dev_young"

res["quadrant"] = res.apply(quadrant, axis=1)
log("quadrant counts: " + str(res["quadrant"].value_counts().to_dict()))

res.to_csv(os.path.join(OUT, "gse182991_dualclock_results.csv"), index=False)

# summary
summary = {
    "dataset": "GSE182991",
    "n_samples": int(len(res)),
    "group_counts": res["group"].value_counts().to_dict(),
    "quadrant_counts": res["quadrant"].value_counts().to_dict(),
    "clocks": CLOCKS_AGING + CLOCKS_DEV,
    "feature_coverage": {"union": len(all_feats), "present": len(common), "missing": len(missing)},
    "group_medians": {g: {c: float(res[res["group"] == g][c].median()) for c in CLOCKS_AGING + CLOCKS_DEV}
                      for g in res["group"].unique()},
}
with open(os.path.join(OUT, "gse182991_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)
log("summary: " + json.dumps(summary["group_medians"]))

# scatter: aging_z vs dev_z
fig, ax = plt.subplots(figsize=(7, 6))
colors = {"HGPS": "red", "PSABLDNA": "orange", "CTRL": "gray", "UNKNOWN": "black"}
for g, sub in res.groupby("group"):
    ax.scatter(sub["aging_z"], sub["dev_z"], c=colors.get(g, "black"), label=g, s=60, alpha=0.7)
ax.axhline(0, color="k", lw=0.5)
ax.axvline(0, color="k", lw=0.5)
ax.set_xlabel("aging-clock z (horvath2013+skinandblood mean)")
ax.set_ylabel("developmental-clock z (bohlin+knight mean)")
ax.set_title("GSE182991 HGPS dual-clock decoupling")
ax.legend()
fig.savefig(os.path.join(OUT, "gse182991_dualclock_scatter.png"), dpi=150)
plt.close(fig)

log("DONE D-1")
