# F5 batch D-5 v4 - GSE224352 (Poganik 2023, longitudinal mouse pregnancy DNAm,
# HorvathMammalMethylChip40, whole blood, 46 samples). Processed SeSAMe betas:
# GSE224352_GEO_normazliedData.csv.gz (author filename typo is real).
# Same ID-namespace problem as D-4 (pyaging mammalian clock cg-IDs != betas CGid):
#   A (primary): CGid -> grcm38 v1 annotation coordinate -> coordinate mouse clocks
#      (petkovich = blood RRBS clock fits here).
#   B (best-effort): Mammal320k RDS bridge to recover official mammal40K clocks.
# Longitudinal paired design, 4 timepoints per mouse:
#   TP1 = 10d before mating (baseline) / TP2 = 4d (early gestation)
#   TP3 = 18d (late gestation) / TP4 = 32d (~2wk postpartum, pups removed)
# Framework replication: aging clock drop during pregnancy and rebound postpartum,
# per-mouse paired deltas vs own TP1 + Wilcoxon signed-rank.
import subprocess, time, os, sys, json, re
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
TMP = "/tmp/gse224352"
os.makedirs(TMP, exist_ok=True)

# ---------- env ----------
log("pip install pyaging pyreadr")
run(["pip", "install", "-q", "pyaging"])
run(["pip", "install", "-q", "pyreadr"], allow_fail=True)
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

import urllib.request

def http_get(url, timeout=180):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    return urllib.request.urlopen(req, timeout=timeout).read()

GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224352/"
GH_BASE = "https://raw.githubusercontent.com/shorvath/MammalianMethylationConsortium/main/"
ANN_PATH = "Annotations, Amin Haghani/Mammals/Mus_musculus.grcm38.100.HorvathMammalMethylChip40.v1.csv"

# ---------- 1. processed beta matrix ----------
listing = http_get(GEO_URL + "suppl/").decode()
files = [f for f in re.findall(r'href="([^"]+)"', listing) if not f.startswith(("/", "?"))]
log(f"suppl files: {files}")
beta_file = next((f for f in files if re.search(r"(?i)(norma[zs]lied|normalized).*\.csv\.gz$", f)), None)
if beta_file is None:
    beta_file = next((f for f in files if f.endswith((".csv.gz", ".csv")) and "pval" not in f.lower()), None)
p = os.path.join(TMP, beta_file)
run(["wget", "-q", GEO_URL + "suppl/" + beta_file, "-O", p])
log(f"downloaded {beta_file} ({os.path.getsize(p)/1e6:.1f} MB)")
if p.endswith(".gz"):
    run(["gunzip", "-f", p])
    p = p[:-3]

with open(p) as fh:
    head = [next(fh).rstrip("\n") for _ in range(2)]
log("beta file head: " + json.dumps([h[:150] for h in head]))
skip = sum(1 for h in head if h.startswith("#"))
betas = pd.read_csv(p, sep=None, engine="python", skiprows=skip)
betas.columns = [re.sub(r"^X(?=\d{9})", "", str(c).strip()) for c in betas.columns]
cgid_col = next((c for c in betas.columns
                 if re.match(r"(?i)cg.?id$", str(c))
                 or re.match(r"(?i)^cg\d+$", str(betas[c].iloc[0]))), None)
if cgid_col is not None:
    betas = betas.set_index(cgid_col)
    log(f"probe index from column {cgid_col!r}")
else:
    log(f"no cg-style ID column; columns: {list(betas.columns[:6])}")
if betas.shape[0] < betas.shape[1]:
    betas = betas.T
    betas.index = [str(i).strip() for i in betas.index]
    log(f"transposed -> {betas.shape}")
keep = [c for c in betas.columns if re.match(r"^\d{9,12}_R\d\dC\d\d$", str(c))]
dropped = [str(c) for c in betas.columns if c not in keep]
log(f"sample columns kept: {len(keep)}/{betas.shape[1]}; dropped non-sample: {dropped[:6]}")
if len(keep) < 20:
    log("too few sample columns - ABORT")
    raise SystemExit(1)
betas = betas[keep]
betas.index = [str(i) for i in betas.index]
betas.columns = [str(c) for c in betas.columns]
log(f"beta matrix: {betas.shape}; index ex={list(betas.index[:3])}")
if betas.stack().median() > 1.5:
    log("betas look like percents; dividing by 100")
    betas = betas / 100.0

# ---------- 2. metadata: series matrix -> barcode -> (mouse_id, tp) ----------
sm_path = os.path.join(TMP, "sm.txt")
run(["wget", "-q", GEO_URL + "matrix/GSE224352_series_matrix.txt.gz", "-O", sm_path + ".gz"], allow_fail=True)
samples = None
if os.path.exists(sm_path + ".gz") and os.path.getsize(sm_path + ".gz") > 1000:
    run(["gunzip", "-f", sm_path + ".gz"])
    raw_meta = {}
    for l in open(sm_path):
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
    log(f"series matrix samples: {samples.shape}")
else:
    log("series matrix download failed - ABORT")
    raise SystemExit(1)

geo_c = next(c for c in samples.columns if "geo_accession" in c.lower())
title_c = next((c for c in samples.columns if "title" in c.lower()), None)
char_cols = [c for c in samples.columns if "characteristics" in c.lower()]
supp_cols = [c for c in samples.columns if "supplementary" in c.lower()]
meta = {}
for _, r in samples.iterrows():
    blob = " | ".join(str(r[c]) for c in char_cols) + " | " + str(r[title_c] if title_c else "")
    mid = re.search(r"mouse[_ ]id:\s*([A-Za-z0-9_\-]+)", blob)
    tp = re.search(r"time[_ ]point:\s*(\d+)", blob)
    preg = re.search(r"pregnancy_status:\s*([A-Za-z\-]+)", blob)
    age = re.search(r"(?i)age:\s*([\d.]+)", blob)
    tissue = re.search(r"tissue:\s*([A-Za-z0-9_\- ]+?)(?:\s*\||$)", blob)
    barcode = None
    for c in supp_cols:
        m = re.search(r"(\d{9,12}_R\d\dC\d\d)", str(r[c]))
        if m:
            barcode = m.group(1)
            break
    meta[str(r[geo_c])] = {"mouse_id": mid.group(1) if mid else None,
                           "tp": int(tp.group(1)) if tp else None,
                           "preg": preg.group(1) if preg else None,
                           "age_yr": float(age.group(1)) if age else None,
                           "tissue": tissue.group(1).strip().lower() if tissue else None,
                           "barcode": barcode}
log(f"metadata entries: {len(meta)}; ex: " + json.dumps(dict(list(meta.items())[:1])))

barcode2gsm = {m["barcode"]: g for g, m in meta.items() if m.get("barcode")}
key2mouse, key2tp, key2age = {}, {}, {}
for c in betas.columns:
    gsm = barcode2gsm.get(str(c))
    if gsm:
        m = meta[gsm]
        if m["mouse_id"] and m["tp"]:
            key2mouse[c] = m["mouse_id"]
            key2tp[c] = m["tp"]
        if m.get("age_yr") is not None:
            key2age[c] = m["age_yr"]
        continue
    hit = None
    for gsm2, m2 in meta.items():
        if m2["mouse_id"] and m2["mouse_id"] in str(c):
            hit = m2
            break
    if hit and hit["tp"]:
        key2mouse[c] = hit["mouse_id"]
        key2tp[c] = hit["tp"]
log(f"columns mapped to (mouse, tp): {len(key2mouse)}/{betas.shape[1]}")
if len(key2mouse) < 20:
    log("too few columns mapped - ABORT")
    raise SystemExit(1)
if betas.drop_duplicates().shape[0] <= 1:
    log("constant beta matrix - ABORT")
    raise SystemExit(1)
log("sanity gate passed")

# ---------- 3. annotation bridge + clock routes (same as D-4 v4) ----------
ann_path = os.path.join(TMP, "ann_v1.csv")
try:
    run(["wget", "-q", GH_BASE + urllib.request.quote(ANN_PATH), "-O", ann_path])
    ann = pd.read_csv(ann_path, low_memory=False)
    log(f"annotation v1: {ann.shape}")
except Exception as e:
    log(f"annotation download failed: {e}")
    ann = None

ann_coord = {}
if ann is not None and "CGid" in ann.columns:
    chrom_c = next((c for c in ann.columns if c in ("seqnames", "chr", "chromosome", "Chromosome")), None)
    start_c = next((c for c in ann.columns if c in ("CGstart", "probeStart", "start", "Start")), None)
    end_c = next((c for c in ann.columns if c in ("CGend", "probeEnd", "end", "End")), None)
    log(f"coord cols: chrom={chrom_c} start={start_c} end={end_c}")
    if chrom_c and start_c:
        for _, r in ann[["CGid", chrom_c, start_c] + ([end_c] if end_c else [])].dropna(subset=[start_c]).iterrows():
            ch = str(r[chrom_c]).strip().replace("chr", "").upper()
            s0 = int(float(r[start_c]))
            s1 = int(float(r[end_c])) if end_c and pd.notna(r[end_c]) else s0
            for ps in {s0, s0 - 1, s0 + 1, s1, s1 - 1, s1 + 1}:
                ann_coord.setdefault((ch, ps), str(r["CGid"]))
        log(f"ann_coord entries (with offsets): {len(ann_coord)}")

COORD_PAT = re.compile(r"^(?:chr)?([0-9]{1,2}|[XYMT])(?:[_:|])(\d+)(?:[_:|](?:\d+))?(?:[_:|][+-])?$")

def parse_feat(f):
    m = COORD_PAT.match(str(f).strip())
    if not m:
        return None
    return m.group(1).upper(), int(m.group(2))

def load_feats(name):
    m = pg.pred.load_clock(name, verbose=False)
    return m, list(m.features)

CAND_COORD = ["petkovich", "stubbs", "meermouse"]
CAND_HORVATH = ["mammalian1", "mammalian2", "mammalian3", "mammalianLifespan"]
cov_rows, rename_map, selected = [], {}, []

for c in CAND_COORD:
    try:
        m, feats = load_feats(c)
        parsed = {f: parse_feat(f) for f in feats}
        matched = {f: ann_coord[pc] for f, pc in parsed.items() if pc and pc in ann_coord}
        frac = len(matched) / len(feats) if feats else 0.0
        cov_rows.append({"clock": c, "route": "A-coordinate", "n_features": len(feats),
                         "present": len(matched), "coverage": round(frac, 3)})
        log(f"[A] {c}: {len(feats)} feats, matched {len(matched)} ({frac:.0%}); ex={feats[:2]}")
        if frac >= 0.5:
            rename_map.update(matched)
            selected.append(c)
    except Exception as e:
        cov_rows.append({"clock": c, "route": "A-coordinate", "error": str(e)[:120]})
        log(f"[A] {c}: load failed ({str(e)[:100]})")

horvath_feats = {}
for c in CAND_HORVATH:
    try:
        m, feats = load_feats(c)
        horvath_feats[c] = feats
        direct = {f: f for f in feats if f in betas.index}
        frac = len(direct) / len(feats) if feats else 0.0
        cov_rows.append({"clock": c, "route": "B-direct-id", "n_features": len(feats),
                         "present": len(direct), "coverage": round(frac, 3)})
        log(f"[B-direct] {c}: {len(feats)} feats, direct ID match {len(direct)} ({frac:.0%})")
        if frac >= 0.5:
            # v5 fix: v4 matched features but never selected them (ABORT on empty selected)
            rename_map.update(direct)
            selected.append(c)
    except Exception as e:
        cov_rows.append({"clock": c, "route": "B-direct-id", "error": str(e)[:120]})
        log(f"[B-direct] {c}: load failed ({str(e)[:100]})")

need_bridge = bool(horvath_feats) and not any(c in selected for c in horvath_feats)
if need_bridge:
    log("[B-bridge] attempting Mammal320k RDS bridge (pyreadr)")
    try:
        import pyreadr
        rds_parts = []
        for part in ("part1", "part2"):
            url = GH_BASE + urllib.request.quote(
                f"Annotations, Amin Haghani/Mammal320k platform/Mus musculus. Mammalian 320k. mm10.Amin.V10.{part}.RDS")
            pp = os.path.join(TMP, f"m320k_{part}.RDS")
            run(["wget", "-q", url, "-O", pp])
            res_r = pyreadr.read_r(pp)
            df = list(res_r.values())[0]
            rds_parts.append(df)
            log(f"  320k {part}: {df.shape}; cols: {list(df.columns)[:15]}")
        m320 = pd.concat(rds_parts, ignore_index=True)
        best_col, best_hits = None, 0
        all_clock_feats = set(f for feats in horvath_feats.values() for f in feats)
        for c in m320.columns:
            try:
                vals = set(m320[c].dropna().astype(str))
                hits = len(all_clock_feats & vals)
                if hits > best_hits:
                    best_col, best_hits = c, hits
            except Exception:
                continue
        log(f"  best clock-ID column: {best_col} (hits {best_hits}/{len(all_clock_feats)})")
        if best_col and best_hits >= 0.3 * len(all_clock_feats):
            chrom_c = next((c for c in m320.columns if re.match(r"(?i)^(seqnames|chr|chromosome)$", str(c))), None)
            start_c = next((c for c in m320.columns if re.match(r"(?i)^(cgstart|start|pos|position|probe_start|probestart)$", str(c))), None)
            end_c = next((c for c in m320.columns if re.match(r"(?i)^(cgend|end|probe_end|probeend)$", str(c))), None)
            log(f"  320k coord cols: chrom={chrom_c} start={start_c} end={end_c}")
            m320_coord = {}
            for _, r in m320[[best_col, chrom_c, start_c] + ([end_c] if end_c else [])].dropna(subset=[start_c]).iterrows():
                ch = str(r[chrom_c]).strip().replace("chr", "").upper()
                s0 = int(float(r[start_c]))
                s1 = int(float(r[end_c])) if end_c and pd.notna(r[end_c]) else s0
                for ps in {s0, s0 - 1, s0 + 1, s1, s1 - 1, s1 + 1}:
                    m320_coord.setdefault((ch, ps), str(r[best_col]))
            for c, feats in horvath_feats.items():
                matched = {}
                for f in feats:
                    pc = m320_coord.get(f)
                    if pc is None:
                        continue
                    cg = ann_coord.get(pc)
                    if cg and cg in betas.index:
                        matched[f] = cg
                frac = len(matched) / len(feats) if feats else 0.0
                cov_rows.append({"clock": c, "route": "B-320k-bridge", "n_features": len(feats),
                                 "present": len(matched), "coverage": round(frac, 3)})
                log(f"[B-bridge] {c}: matched {len(matched)}/{len(feats)} ({frac:.0%})")
                if frac >= 0.5:
                    rename_map.update(matched)
                    selected.append(c)
        else:
            log("  no clock-ID column found in 320k RDS - B degraded")
    except Exception as e:
        log(f"[B-bridge] failed: {type(e).__name__}: {str(e)[:200]}")

if not selected:
    log(f"probe examples: {list(betas.index[:10])} - no usable clock - ABORT")
    raise SystemExit(1)
log(f"selected clocks: {selected}")
pd.DataFrame(cov_rows).to_csv(os.path.join(OUT, "gse224352_clock_coverage.csv"), index=False)

# ---------- 4. predict ----------
feat_union = list(dict.fromkeys(rename_map.keys()))
df_in = betas.T.reindex(columns=feat_union)
df_in = df_in.rename(columns={v: k for k, v in rename_map.items()})
log(f"renamed matrix: {df_in.shape}; non-NaN fraction={df_in.notna().mean().mean():.3f}")
df_in.to_csv(os.path.join(OUT, "gse224352_clockfeat_betas.csv.gz"), compression="gzip")
try:
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="knn", verbose=False)
except Exception as e:
    log(f"knn failed ({e}); mean fallback")
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="mean", verbose=False)
pg.pred.predict_age(adata, clock_names=selected, verbose=False)
res = adata.obs.copy()
res.index.name = "sample_id"
res = res.reset_index()
log(f"predicted columns: {list(res.columns)}")

res["mouse_id"] = res["sample_id"].map(key2mouse)
res["tp"] = res["sample_id"].map(key2tp)
res["chrono_age_yr"] = res["sample_id"].map(key2age)
res["tp_label"] = res["tp"].map({1: "TP1_premating_baseline", 2: "TP2_early_gest",
                                 3: "TP3_late_gest", 4: "TP4_postpartum"})
log("tp counts: " + str(res["tp"].value_counts().to_dict()))
mice_per_tp = res.groupby("tp")["mouse_id"].nunique().to_dict()
log(f"mice per TP: {mice_per_tp}")

# ---------- 5. paired longitudinal analysis vs own TP1 ----------
AGING = selected[0]
tp1 = res[res["tp"] == 1].set_index("mouse_id")[AGING]
res[f"{AGING}_d_vs_ownTP1"] = res.apply(
    lambda r: r[AGING] - tp1[r["mouse_id"]] if r["mouse_id"] in tp1.index and pd.notna(r[AGING]) else np.nan,
    axis=1)
paired_counts = res.groupby("tp")[f"{AGING}_d_vs_ownTP1"].apply(lambda s: s.notna().sum()).to_dict()
log(f"paired deltas available: {paired_counts}")

# age acceleration vs own TP1 = paired delta minus calendar aging (series-matrix age field)
n_age = int(res["chrono_age_yr"].notna().sum())
log(f"chronological ages present: {n_age}/{len(res)}")
if n_age >= len(res) * 0.8:
    res[f"{AGING}_accel"] = res[AGING] - res["chrono_age_yr"]
    tp1a = res[res["tp"] == 1].set_index("mouse_id")[f"{AGING}_accel"]
    res[f"{AGING}_daccel_vs_ownTP1"] = res.apply(
        lambda r: r[f"{AGING}_accel"] - tp1a[r["mouse_id"]]
        if r["mouse_id"] in tp1a.index and pd.notna(r[f"{AGING}_accel"]) else np.nan, axis=1)

try:
    from scipy.stats import wilcoxon
    have_scipy = True
except Exception:
    have_scipy = False
tests = {}
for tp in (2, 3, 4):
    d = res[res["tp"] == tp][f"{AGING}_d_vs_ownTP1"].dropna()
    if len(d) >= 3:
        rec = {"n": int(len(d)), "median_delta": float(d.median())}
        if have_scipy:
            try:
                stat, pv = wilcoxon(d)
                rec["p_wilcoxon"] = float(pv)
            except Exception:
                pass
        tests[f"TP{tp}_vs_TP1_paired"] = rec
    dcol = f"{AGING}_daccel_vs_ownTP1"
    if dcol in res.columns:
        da = res[res["tp"] == tp][dcol].dropna()
        if len(da) >= 3:
            rec = {"n": int(len(da)), "median_daccel": float(da.median())}
            if have_scipy:
                try:
                    stat, pv = wilcoxon(da)
                    rec["p_wilcoxon"] = float(pv)
                except Exception:
                    pass
            tests[f"TP{tp}_accel_vs_TP1_paired"] = rec
log("paired tests: " + json.dumps(tests))

group_medians = {str(tp): {AGING: float(res[res["tp"] == tp][AGING].median())}
                 for tp in sorted(res["tp"].dropna().unique())}
log("tp medians: " + json.dumps(group_medians))

res.to_csv(os.path.join(OUT, "gse224352_dualclock_results.csv"), index=False)
summary = {
    "dataset": "GSE224352 (pregnancy longitudinal mammal40 array v1, blood)",
    "n_samples": int(len(res)),
    "n_mice": int(res["mouse_id"].nunique()),
    "mice_per_tp": {str(k): int(v) for k, v in mice_per_tp.items()},
    "clocks_selected": selected,
    "aging_clock": AGING,
    "clock_routes": cov_rows,
    "paired_tests_vs_own_TP1": tests,
    "tp_medians": group_medians,
    "note": "Horvath mammal clocks via 320k bridge if covered, else coordinate mouse clocks; "
            "dev axis: no mouse GA clock - pregnancy judged on aging-clock paired deltas; "
            "_daccel = paired delta of (clock age - chronological age), i.e. calendar-adjusted "
            "acceleration vs own TP1; raw deltas include natural calendar aging across timepoints",
}
with open(os.path.join(OUT, "gse224352_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)

# ---------- 6. plots ----------
tps = sorted(res["tp"].dropna().unique())
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
for mouse, g in res.sort_values("tp").groupby("mouse_id"):
    if g["tp"].notna().sum() >= 3:
        axes[0].plot(range(len(g)), g[AGING].values, color="gray", alpha=0.25, lw=0.8, zorder=0)
for gi, tp in enumerate(tps):
    sub = res[res["tp"] == tp]
    axes[0].scatter(np.full(len(sub), gi) + np.random.uniform(-0.12, 0.12, len(sub)), sub[AGING], s=50, alpha=0.8, zorder=2)
    axes[0].hlines(np.median(sub[AGING]), gi - 0.25, gi + 0.25, color="k", lw=1.5, zorder=3)
axes[0].set_xticks(range(len(tps)))
axes[0].set_xticklabels([f"TP{t}" for t in tps])
axes[0].set_ylabel(f"{AGING} predicted age")
axes[0].set_title("GSE224352 blood - aging clock by timepoint (gray = same mouse)")

for gi, tp in enumerate(tps):
    d = res[res["tp"] == tp][f"{AGING}_d_vs_ownTP1"].dropna()
    axes[1].scatter(np.full(len(d), gi) + np.random.uniform(-0.12, 0.12, len(d)), d, s=50, alpha=0.8)
    axes[1].hlines(np.median(d) if len(d) else np.nan, gi - 0.25, gi + 0.25, color="k", lw=1.5)
axes[1].axhline(0, color="k", lw=0.5)
axes[1].set_xticks(range(len(tps)))
axes[1].set_xticklabels([f"TP{t}" for t in tps])
axes[1].set_ylabel(f"{AGING} delta vs own TP1")
axes[1].set_title("paired delta (per mouse)")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "gse224352_clock_by_timepoint.png"), dpi=150)
plt.close(fig)

if len(selected) > 1:
    fig, ax = plt.subplots(figsize=(7, 6))
    for tp in tps:
        sub = res[res["tp"] == tp]
        ax.scatter(sub[f"{AGING}_d_vs_ownTP1"], sub[AGING], s=55, alpha=0.75, label=f"TP{tp}")
    ax.set_xlabel(f"{AGING} delta vs own TP1")
    ax.set_ylabel(f"{AGING} predicted age")
    ax.set_title(f"{AGING} delta vs level", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "gse224352_dualclock_scatter.png"), dpi=150)
    plt.close(fig)

log("DONE D-5")
