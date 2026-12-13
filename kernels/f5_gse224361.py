# F5 batch D-4 v4 - GSE224361 (Poganik/Zhang 2023, heterochronic parabiosis,
# HorvathMammalMethylChip40, liver). SubSeries of GSE224447.
# History: v1 crashed on CGid column layout; v2 fixed barcode mapping (119/119) but
# found pyaging mammalian clock cg-IDs have 0% overlap with betas CGid (different
# array-annotation namespaces); v2 also mis-swallowed ST_/Rec arms in group parsing.
# v4 strategy:
#   A (primary): betas CGid == shorvath/MammalianMethylationConsortium grcm38 v1
#      annotation ID system (verified locally) -> CGid -> mm10/grcm38 coordinate
#      -> bridge coordinate-based mouse clocks (petkovich/stubbs/meermouse).
#   B (best-effort, official-clock recovery): Mammal320k annotation RDS contains a
#      variable mapping mammal40K-based clock probes to the 320k array (ReadMe);
#      pyreadr -> clock ID -> coordinate -> join. Degrade honestly on failure.
#   Groups (actual mouse ids): YoungIso/YoungHet, OldIso/OldHet (LT 3mo),
#   *Rec (recovery), ST_* (short-term). Judgement = Het vs its Iso twin per arm.
#   Multi-tissue series -> filtered to liver (logged).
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
TMP = "/tmp/gse224361"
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

GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224361/"
GH_BASE = "https://raw.githubusercontent.com/shorvath/MammalianMethylationConsortium/main/"
ANN_PATH = "Annotations, Amin Haghani/Mammals/Mus_musculus.grcm38.100.HorvathMammalMethylChip40.v1.csv"

# ---------- 1. processed beta matrix ----------
listing = http_get(GEO_URL + "suppl/").decode()
files = [f for f in re.findall(r'href="([^"]+)"', listing) if not f.startswith(("/", "?"))]
log(f"suppl files: {files}")
beta_file = next((f for f in files if re.search(r"(?i)beta.*\.csv\.gz$", f)), None)
if beta_file is None:
    beta_file = next((f for f in files if f.endswith((".csv.gz", ".csv", ".txt.gz"))), None)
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
# layout: [rownum, X, CGid, X<barcode>_RxxCxx ...] -> CGid becomes index, keep barcodes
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

# ---------- 2. metadata: series matrix from FTP -> barcode -> GSM -> group/tissue ----------
sm_path = os.path.join(TMP, "sm.txt")
run(["wget", "-q", GEO_URL + "matrix/GSE224361_series_matrix.txt.gz", "-O", sm_path + ".gz"], allow_fail=True)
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
    log("series matrix download failed - ABORT (namespaces need metadata)")
    raise SystemExit(1)

geo_c = next(c for c in samples.columns if "geo_accession" in c.lower())
title_c = next((c for c in samples.columns if "title" in c.lower()), None)
char_cols = [c for c in samples.columns if "characteristics" in c.lower()]
supp_cols = [c for c in samples.columns if "supplementary" in c.lower()]
meta = {}
for _, r in samples.iterrows():
    blob = " | ".join(str(r[c]) for c in char_cols)
    mid = re.search(r"mouse id:\s*([A-Za-z0-9_\-]+)", blob)
    tissue = re.search(r"tissue:\s*([A-Za-z0-9_\- ]+?)(?:\s*\||$)", blob)
    age = re.search(r"age \(years\):\s*([\d.]+)", blob)
    barcode = None
    for c in supp_cols:
        m = re.search(r"(\d{9,12}_R\d\dC\d\d)", str(r[c]))
        if m:
            barcode = m.group(1)
            break
    meta[str(r[geo_c])] = {"title": str(r[title_c]) if title_c else "",
                           "mouse_id": mid.group(1) if mid else None,
                           "tissue": tissue.group(1).strip() if tissue else None,
                           "age_yr": float(age.group(1)) if age else None,
                           "barcode": barcode}
log(f"metadata entries: {len(meta)}; ex: " + json.dumps(dict(list(meta.items())[:1])))

def group_of(s):
    # actual mouse ids: YoungIso1..7, OldHet1..5, OldHetRec1..5, ST_OldHet1..6 etc.
    s = str(s)
    st = "ST_" if re.match(r"(?i)^st[_\-]", s) else ""
    m = re.search(r"(young|old)(het|iso)", s, re.I)
    if not m:
        return None
    g = m.group(1).capitalize() + m.group(2).capitalize()
    if re.search(r"(?i)rec\d*$", s):
        g += "Rec"
    return st + g

barcode2gsm = {m["barcode"]: g for g, m in meta.items() if m.get("barcode")}
key2group, key2tissue = {}, {}
for c in betas.columns:
    gsm = barcode2gsm.get(str(c))
    if gsm:
        info = meta[gsm]
        g = group_of(info["mouse_id"] or info["title"])
        if g:
            key2group[c] = g
        if info["tissue"]:
            key2tissue[c] = info["tissue"].lower()
        continue
    g = group_of(c)
    if g:
        key2group[c] = g
log("all mouse ids: " + str(sorted({str(m['mouse_id']) for m in meta.values() if m['mouse_id']})))
mapped = sum(1 for c in betas.columns if c in key2group)
log(f"group-mapped columns: {mapped}/{len(betas.columns)}; counts: " +
    str(pd.Series(list(key2group.values())).value_counts().to_dict()))
if mapped < 20:
    log("too few columns mapped to groups - ABORT")
    raise SystemExit(1)

tiss_counts = pd.Series([key2tissue.get(c) for c in betas.columns]).value_counts().to_dict()
log(f"tissue counts: {tiss_counts}")
if "liver" in tiss_counts:
    keep_cols = [c for c in betas.columns if key2tissue.get(c) == "liver"]
    log(f"filtered to liver: {len(keep_cols)}/{len(betas.columns)} columns")
    betas = betas[keep_cols]
    key2group = {c: g for c, g in key2group.items() if c in keep_cols}

if betas.drop_duplicates().shape[0] <= 1:
    log("constant beta matrix - ABORT")
    raise SystemExit(1)
log("sanity gate passed")

# ---------- 3. annotation bridge: CGid -> grcm38 coordinate ----------
ann_path = os.path.join(TMP, "ann_v1.csv")
try:
    run(["wget", "-q", GH_BASE + urllib.request.quote(ANN_PATH), "-O", ann_path])
    ann = pd.read_csv(ann_path, low_memory=False)
    log(f"annotation v1: {ann.shape}; columns: {list(ann.columns)[:12]}")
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
        for _, r in ann[[ "CGid", chrom_c, start_c ] + ([end_c] if end_c else [])].dropna(subset=[start_c]).iterrows():
            ch = str(r[chrom_c]).strip().replace("chr", "").upper()
            s0 = int(float(r[start_c]))
            s1 = int(float(r[end_c])) if end_c and pd.notna(r[end_c]) else s0
            for ps in {s0, s0 - 1, s0 + 1, s1, s1 - 1, s1 + 1}:
                ann_coord.setdefault((ch, ps), str(r["CGid"]))
        log(f"ann_coord entries (with offsets): {len(ann_coord)}")

# ---------- 4. clock candidates: coordinate route (A) + official-clock route (B) ----------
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

# route A: coordinate clocks via ann_coord
for c in CAND_COORD:
    try:
        m, feats = load_feats(c)
        parsed = {f: parse_feat(f) for f in feats}
        matched = {}
        for f, pc in parsed.items():
            if pc and pc in ann_coord:
                matched[f] = ann_coord[pc]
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

# route B: Horvath official clocks; try direct ID match, then 320k RDS bridge
horvath_matched = {}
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
if need_bridge and horvath_feats:
    log("[B-bridge] attempting Mammal320k RDS bridge (pyreadr)")
    try:
        import pyreadr
        rds_parts = []
        for part in ("part1", "part2"):
            url = GH_BASE + urllib.request.quote(
                f"Annotations, Amin Haghani/Mammal320k platform/Mus musculus. Mammalian 320k. mm10.Amin.V10.{part}.RDS")
            pp = os.path.join(TMP, f"m320k_{part}.RDS")
            run(["wget", "-q", url, "-O", pp])
            res = pyreadr.read_r(pp)
            df = list(res.values())[0]
            rds_parts.append(df)
            log(f"  320k {part}: {df.shape}; cols: {list(df.columns)[:15]}")
        m320 = pd.concat(rds_parts, ignore_index=True)
        # find a column whose values overlap the clock feature IDs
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
            # coordinate columns in the RDS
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
            # CGid -> coordinate already known (ann_coord keys map to CGid); build
            # CGid -> (chrom,start) reverse from ann_coord primary offsets
            cgid_coord = {}
            if ann is not None and chrom_c is not None:
                for _, r in ann[["CGid", chrom_c, start_c] + ([end_c] if end_c else [])].dropna(subset=[start_c]).iterrows():
                    ch = str(r[chrom_c]).strip().replace("chr", "").upper()
                    s0 = int(float(r[start_c]))
                    cgid_coord[str(r["CGid"])] = (ch, s0)
            for c, feats in horvath_feats.items():
                matched = {}
                for f in feats:
                    pc = m320_coord.get(f)
                    if pc is None:
                        continue
                    # find CGid at same coordinate
                    cg = ann_coord.get(pc)
                    if cg and cg in betas.index:
                        matched[f] = cg
                frac = len(matched) / len(feats) if feats else 0.0
                cov_rows.append({"clock": c, "route": "B-320k-bridge", "n_features": len(feats),
                                 "present": len(matched), "coverage": round(frac, 3)})
                log(f"[B-bridge] {c}: matched {len(matched)}/{len(feats)} ({frac:.0%})")
                if frac >= 0.5:
                    horvath_matched.update(matched)
                    selected.append(c)
        else:
            log("  no clock-ID column found in 320k RDS - B degraded")
    except Exception as e:
        log(f"[B-bridge] failed: {type(e).__name__}: {str(e)[:200]}")

rename_map.update(horvath_matched)
if not selected:
    log(f"probe examples: {list(betas.index[:10])} - no usable clock - ABORT")
    raise SystemExit(1)
log(f"selected clocks: {selected}")

pd.DataFrame(cov_rows).to_csv(os.path.join(OUT, "gse224361_clock_coverage.csv"), index=False)

# ---------- 5. predict ----------
feat_union = list(dict.fromkeys(rename_map.keys()))
df_in = betas.T.reindex(columns=feat_union)
df_in = df_in.rename(columns={v: k for k, v in rename_map.items()})
present = {f: (f in df_in.columns) and df_in[f].notna().any() for f in feat_union}
log(f"renamed matrix: {df_in.shape}; features with values: {sum(present.values())}/{len(feat_union)}")
df_in.to_csv(os.path.join(OUT, "gse224361_clockfeat_betas.csv.gz"), compression="gzip")
try:
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="knn", verbose=False)
except Exception as e:
    log(f"knn failed ({e}); mean fallback")
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="mean", verbose=False)
pg.pred.predict_age(adata, clock_names=selected, verbose=False)
res = adata.obs.copy()
res.index.name = "sample_id"
res = res.reset_index()
# pyaging lowercases clock names in obs (mammalianLifespan -> mammalianlifespan)
rename_obs = {}
for c in selected:
    actual = next((rc for rc in res.columns if rc.lower() == c.lower() and rc != c), None)
    if actual:
        rename_obs[actual] = c
if rename_obs:
    res = res.rename(columns=rename_obs)
log(f"predicted columns: {list(res.columns)}")

res["group"] = res["sample_id"].map(key2group)
log("group counts: " + str(res["group"].value_counts().to_dict()))

# ---------- 6. analysis: Het vs Iso twin per arm (ST / LT / Rec / Young) ----------
BASE = "OldIso"
base = res[res["group"] == BASE]
if len(base) < 2:
    log(f"baseline group {BASE} missing - ABORT")
    raise SystemExit(1)
AGING = selected[0]
dev_clock = next((c for c in selected[1:] if re.search(r"(?i)dev|embryo|gest", c)), None)
for c in selected:
    mu, sd = base[c].mean(), base[c].std(ddof=1)
    if not sd or np.isnan(sd):
        sd = 1.0
    res[f"{c}_z"] = (res[c] - mu) / sd

try:
    from scipy.stats import mannwhitneyu
    have_scipy = True
except Exception:
    have_scipy = False
groups_present = set(res["group"].dropna())
comparisons = {}
for g in sorted(groups_present):
    if "Het" not in g:
        continue
    twin = g.replace("Het", "Iso")
    if twin not in groups_present:
        continue
    sub = res[res["group"] == g][AGING]
    ref = res[res["group"] == twin][AGING]
    rec = {"n_het": int(len(sub)), "n_iso": int(len(ref)),
           "median_het": float(sub.median()), "median_iso": float(ref.median()),
           "delta": float(sub.median() - ref.median())}
    if have_scipy and len(sub) >= 2 and len(ref) >= 2:
        u, pv = mannwhitneyu(sub, ref, alternative="two-sided")
        rec["p_mwu"] = float(pv)
    comparisons[f"{g}_vs_{twin}"] = rec
log("comparisons: " + json.dumps(comparisons))

group_medians = {g: {c: float(res[res["group"] == g][c].median()) for c in selected}
                 for g in sorted(groups_present)}
log("group medians: " + json.dumps(group_medians))

res.to_csv(os.path.join(OUT, "gse224361_dualclock_results.csv"), index=False)
summary = {
    "dataset": "GSE224361 (parabiosis mammal40 array v1, liver)",
    "n_samples": int(len(res)),
    "group_counts": res["group"].value_counts().to_dict(),
    "clocks_selected": selected,
    "aging_clock": AGING,
    "clock_routes": cov_rows,
    "baseline_group": BASE,
    "comparisons": comparisons,
    "group_medians": group_medians,
    "note": "Horvath mammal clocks recovered via 320k-RDS bridge if route B coverage >=50%, "
            "else coordinate-based mouse clocks via grcm38 v1 annotation (route A); "
            "dev axis: no mouse GA clock - recorded as framework limitation",
}
with open(os.path.join(OUT, "gse224361_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)

# ---------- 7. plots ----------
def _gkey(g):
    return (0 if g.startswith("ST_") else (1 if "Rec" in g else 2), g)
order = sorted(groups_present, key=_gkey)
fig, ax = plt.subplots(figsize=(10, 5.5))
for gi, g in enumerate(order):
    sub = res[res["group"] == g]
    ax.scatter(np.full(len(sub), gi) + np.random.uniform(-0.15, 0.15, len(sub)), sub[AGING], s=55, alpha=0.8)
    ax.hlines(np.median(sub[AGING]), gi - 0.3, gi + 0.3, color="k", lw=1.5)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=30, ha="right", fontsize=9)
ax.set_ylabel(f"{AGING} predicted age")
ax.set_title(f"GSE224361 liver - {AGING} by parabiosis arm (judgement: Het vs Iso twin)")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "gse224361_clock_by_group.png"), dpi=150)
plt.close(fig)

if len(selected) > 1:
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    for g in order:
        sub = res[res["group"] == g]
        ax.scatter(sub[f"{selected[0]}_z"], sub[f"{selected[1]}_z"], s=60, alpha=0.75, label=g)
    ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel(f"{selected[0]} z (vs {BASE})")
    ax.set_ylabel(f"{selected[1]} z (vs {BASE})")
    ax.set_title("GSE224361 two-clock plane", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "gse224361_dualclock_scatter.png"), dpi=150)
    plt.close(fig)

log("DONE D-4")
