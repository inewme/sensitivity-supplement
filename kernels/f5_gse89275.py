# F5 batch D-3 v2 - GSE89275 (Cole/Adams 2017, WGBS liver, SuperSeries).
# v1 failure: SOFT returned 0 samples for all 3 accessions (fast-empty response).
# v2 changes:
#   - labels parsed primarily from tar member file names (manifest: "以实际文件名为准");
#     SOFT kept as cross-check only (allow-fail, diagnostic dump).
#   - fixed coordinate matching: string keys "chrom:pos" + Series.map(dict) (C-speed;
#     v1's float-vs-int tuple keys would have matched nothing).
#   - fixed column access: chunk[names[i]] real labels (v1 used int -> KeyError).
#   - 4-process parallel extraction (independent tarfile handles, fork pool,
#     sequential fallback) -> 48-sample pass ~40min -> ~12min.
# Clocks: coordinate-based petkovich/stubbs/meermouse (confirmed by F0 probe);
# dev axis has no mouse GA clock -> honest degradation flag if no dev clock fits.
# Baseline semantics: Young(2m) reference, Old(22m) aging reference; judgement =
# whether CR/RAP/dwarf-old pulls aging acceleration back toward Young.
import subprocess, time, os, sys, json, re, tarfile, gzip, multiprocessing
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
TMP = "/tmp/gse89275"
os.makedirs(TMP, exist_ok=True)

# ---------- env ----------
log("pip install pyaging==0.6.4 (coordinate clocks petkovich/stubbs/meermouse confirmed there by F0 probe; 0.6.5 dropped mammal40)")
run(["pip", "install", "-q", "pyaging==0.6.4"])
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

def http_get(url, timeout=120):
    return urllib.request.urlopen(url, timeout=timeout).read().decode()

GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89275/"

# ---------- 1. RAW tar ----------
listing = http_get(GEO_URL + "suppl/")
files = [f for f in re.findall(r'href="([^"]+)"', listing) if not f.startswith(("/", "?"))]
log(f"suppl files: {files}")
tars = [f for f in files if f.endswith((".tar", ".tar.gz", ".tgz"))]
if not tars:
    log("no RAW tar in suppl listing - ABORT")
    raise SystemExit(1)
tar_path = os.path.join(TMP, tars[0])
log(f"downloading {tars[0]} (3.7GB class)")
run(["wget", "-q", GEO_URL + "suppl/" + tars[0], "-O", tar_path])
log(f"downloaded: {os.path.getsize(tar_path)/1e9:.2f} GB")

with tarfile.open(tar_path) as tf:
    tar_names = [n for n in tf.getnames() if n.strip()]
log(f"tar members: {len(tar_names)}; first 8: {tar_names[:8]}")
with open(os.path.join(OUT, "gse89275_tar_members.txt"), "w") as fh:
    fh.write("\n".join(tar_names))

gsm_pat = re.compile(r"GSM\d+")
member_by_gsm = {}
for n in tar_names:
    m = gsm_pat.search(os.path.basename(n))
    if m:
        member_by_gsm.setdefault(m.group(0), n)
log(f"members with GSM id: {len(member_by_gsm)}")
if len(member_by_gsm) < 20:
    log(f"member dump: {tar_names[:20]} - ABORT")
    raise SystemExit(1)

# ---------- 2. labels from member file names (primary; actual names verified from v2 pull) ----------
# Name scheme (32 members, NOT 48 as manifest assumed):
#   Cole.{N}L_df_old / df_young  = Ames dwarf df/df (Prop1 Hom) 22m / 2m
#   Cole.{N}L_N_old / N_young    = normal littermate (+/df Het) 22m / 2m
#   Cole.CB{1-4}.Young           = UM-HET3 Young 2m
#   Cole.CB{6-10}.Old            = UM-HET3 Old 22m
#   Cole.CB{12-15}.Rapa          = UM-HET3 rapamycin 22m
#   Cole.CB{16-19}.CR            = UM-HET3 caloric restriction 22m
def label_from_member(basename):
    low = basename.lower()
    toks = re.split(r"[._]", low)
    is_df = "df" in toks
    is_n = "n" in toks
    is_old = "old" in toks
    is_young = "young" in toks
    if is_df:
        return "dwarfHom_22m" if is_old else ("dwarfHom_2m" if is_young else None)
    if is_n:
        return "dwarfHet_22m" if is_old else ("dwarfHet_2m" if is_young else None)
    if "rapa" in toks:
        return "RAP22m"
    if "cr" in toks:
        return "CR22m"
    if is_young:
        return "Young"
    if is_old:
        return "Old"
    return None

g2l = {}
for g, n in member_by_gsm.items():
    lab = label_from_member(os.path.basename(n))
    if lab:
        g2l[g] = lab
log(f"labels from member names: {len(g2l)}/{len(member_by_gsm)}")
log("member-label counts: " + str(pd.Series(g2l).value_counts().to_dict()))

# NOTE: NCBI CGI/SOFT is reCAPTCHA-gated from Kaggle (v2 log confirmed) - no metadata
# cross-check; member file names are the authoritative mapping (per manifest rule).
have = sorted(g2l)
n_nolab = len(set(member_by_gsm) - set(g2l))
log(f"final GSM->label: {len(have)}; no-label members: {n_nolab}")
if len(have) < 20:
    log("too few labeled samples - ABORT")
    raise SystemExit(1)

# ---------- 3. clock candidates ----------
CAND = ["petkovich", "stubbs", "meermouse", "mammalian40", "mammal40"]
COORD_PAT = re.compile(r"^(?:chr)?([0-9]{1,2}|[XYMT])(?:[_:|])(\d+)(?:[_:|](?:\d+))?(?:[_:|][+-])?$")

def parse_feat(f):
    m = COORD_PAT.match(str(f).strip())
    if not m:
        return None
    return m.group(1).upper(), int(m.group(2))

clock_info, all_feats = {}, []
for c in CAND:
    try:
        m = pg.pred.load_clock(c, verbose=False)
        feats = list(m.features)
        ok = [(f, *parse_feat(f)) for f in feats]
        ok = [x for x in ok if x[1] is not None]
        clock_info[c] = {"n_features": len(feats), "n_parsed": len(ok),
                         "examples": [str(f) for f in feats[:5]]}
        if ok:
            clock_info[c]["coords"] = {f: (ch, ps) for f, ch, ps in ok}
            all_feats.extend(f for f, _, _ in ok)
            log(f"{c}: {len(feats)} feats, {len(ok)} coordinate-parseable; ex={clock_info[c]['examples'][:3]}")
        else:
            log(f"{c}: {len(feats)} feats, 0 parseable (array-style IDs); ex={clock_info[c]['examples'][:3]}")
    except Exception as e:
        clock_info[c] = {"error": str(e)[:150]}
        log(f"{c}: load failed: {e}")
all_feats = list(dict.fromkeys(all_feats))
log(f"coordinate feature union: {len(all_feats)}")
if not all_feats:
    log("NO COORDINATE-PARSEABLE CLOCK FEATURES - ABORT")
    raise SystemExit(1)

featmap_str = {}
for c, info in clock_info.items():
    for f, (ch, ps) in info.get("coords", {}).items():
        for p in (ps - 1, ps, ps + 1):
            featmap_str.setdefault(f"{ch}:{p}", f)
log(f"featmap keys (with +/-1 offset): {len(featmap_str)}")

# ---------- 4. probe first member: format ----------
with tarfile.open(tar_path) as tf:
    name0 = member_by_gsm[have[0]]
    fh = tf.extractfile(name0)
    raw = fh.read(6000)
comp0 = "gzip" if name0.endswith(".gz") else None
if raw.startswith(b"\x1f\x8b") and comp0 is None:
    comp0 = "gzip"
# v4 fix: decompress PARTIAL stream (gzip.decompress needs the whole member;
# reading 6KB then decompressing truncated data raised on v3)
try:
    if comp0 == "gzip":
        import zlib
        d = zlib.decompressobj(31)
        head_txt = d.decompress(raw, 40000).decode("utf-8", "replace")
    else:
        head_txt = raw.decode("utf-8", "replace")
except Exception as e:
    log(f"member not plain text ({e}) - ABORT")
    log(repr(raw[:200]))
    raise SystemExit(1)
first_lines = head_txt.splitlines()[:6]
log("first member head: " + json.dumps([l[:120] for l in first_lines]))
skip = sum(1 for l in first_lines if l.startswith(("track", "browser", "#")))
has_header = len(first_lines) > skip and re.search(r"[A-Za-z]{3}", first_lines[skip]) and \
    not re.match(r"^(chr)?[0-9XYM]{1,2}\b", first_lines[skip].split("\t")[0].strip())
if has_header:
    names = [c.strip().strip('"') for c in first_lines[skip].rstrip("\n").split("\t")]
    log(f"header row: {names}")
else:
    names = [f"col{i}" for i in range(len(first_lines[skip].rstrip("\n").split("\t")))]
    log(f"no header; {len(names)} columns")
skiprows = skip + (1 if has_header else 0)

# Bismark/methylpy layouts. v4 evidence: 4-col no-header (chrom, pos, countM, countU),
# rows come in adjacent +/- strand pairs of the same CpG.
# The 'lastnum' fallback would grab countU as the value - special-case it.
mode = None
BISMARK_NC = len(names)
if not has_header and BISMARK_NC == 4:
    mode = ("counts", 2, 3)
    chrom_i, start_i = 0, 1
    log("4-col no-header layout (chrom,pos,countM,countU) -> counts mode col2/col3")
elif not has_header and BISMARK_NC == 6:
    mode = ("counts", 4, 5)
    chrom_i, start_i = 0, 1
    log(f"Bismark 6-col layout detected -> counts mode col4/col5, chrom=col0 start=col1")
elif not has_header and BISMARK_NC == 5:
    mode = ("direct", 3)
    chrom_i, start_i = 0, 1
    log(f"Bismark 5-col layout detected -> direct meth% col3, chrom=col0 start=col1")

if mode is None:
    cols_l = [c.lower() for c in names]
    chrom_i = next((i for i, c in enumerate(cols_l) if c in ("chromosome", "chrom", "chr") or c.startswith("chrom")), 0)
    start_i = next((i for i, c in enumerate(cols_l)
                    if c in ("start", "position", "pos", "startposition", "locusstart", "start_pos")), chrom_i + 1)
    meth_i = next((i for i, c in enumerate(cols_l)
                   if i != chrom_i and (re.search(r"(?<!un)methyl.*(rate|ratio|level|value|beta|pct|prop)", c)
                                        or c in ("beta", "value", "meth", "me", "methylation", "ratio", "level",
                                                 "pct", "freq", "percent", "methylation_rate"))), None)
    mm_i = next((i for i, c in enumerate(cols_l) if re.match(r"(?i)(methylated|meth|mc|count_methylated)$", c)), None)
    uu_i = next((i for i, c in enumerate(cols_l) if re.match(r"(?i)(unmethylated|unmeth|uc|count_unmethylated)$", c)), None)
    if meth_i is not None:
        mode = ("direct", meth_i)
        log(f"value mode=direct col={names[meth_i]}")
    elif mm_i is not None and uu_i is not None:
        mode = ("counts", mm_i, uu_i)
        log(f"value mode=counts cols={names[mm_i]}/{names[uu_i]}")
    else:
        mode = ("lastnum", len(cols_l) - 1)
        log(f"value mode=lastnum col={names[-1]} (bedGraph fallback)")
log(f"chrom col={names[chrom_i]} start col={names[start_i]}")

# ---------- 4.6 coordinate build probe: orig vs liftover mm9<->mm10 ----------
# v4 evidence: only ~6.4% of stubbs CpGs matched the WGBS tables -> genome build
# mismatch (stubbs/petkovich are mm9-era; Cole WGBS build unknown). Probe one
# sample against original and both liftover directions in a single pass.
def lifted_featmap(lo):
    fm, n_ok = {}, 0
    for c, info in clock_info.items():
        for f, (ch, ps) in info.get("coords", {}).items():
            outs = []
            for q in (ps - 1, ps, ps + 1):
                try:
                    out = lo.convert_coordinate("chr" + str(ch), q)
                except Exception:
                    out = []
                outs.extend(out or [])
            for o in outs[:8]:
                nch = str(o[0]).replace("chr", "").upper()
                npos = int(o[1])
                for p in (npos - 1, npos, npos + 1):
                    fm.setdefault(f"{nch}:{p}", f)
            if outs:
                n_ok += 1
    return fm, n_ok

probe_variants = {"orig": featmap_str}
try:
    run(["pip", "install", "-q", "pyliftover"], allow_fail=True)
    from pyliftover import LiftOver
    for nm, frm, chain in (("lift_mm9_to_mm10", "mm9", "mm9ToMm10.over.chain"),
                           ("lift_mm10_to_mm9", "mm10", "mm10ToMm9.over.chain")):
        try:
            chain_path = os.path.join(TMP, chain + ".gz")
            if not os.path.exists(chain_path):
                run(["wget", "-q", f"https://hgdownload.soe.ucsc.edu/goldenPath/{frm}/liftOver/{chain}.gz",
                     "-O", chain_path])
            lo = LiftOver(chain_path)
            fm, n_ok = lifted_featmap(lo)
            log(f"{nm}: converted {n_ok}/{len(all_feats)} feats")
            probe_variants[nm] = fm
        except Exception as e:
            log(f"{nm}: unavailable ({str(e)[:120]})")
except Exception as e:
    log(f"pyliftover unavailable ({str(e)[:120]}); using orig coords only")

probe_counts = {k: 0 for k in probe_variants}
with tarfile.open(tar_path) as tf:
    fh = tf.extractfile(member_by_gsm[have[0]])
    _first = True
    for chunk in pd.read_csv(fh, sep="\t", chunksize=2_000_000, compression=comp0,
                             header=None, names=names, skiprows=skiprows if _first else 0,
                             low_memory=False):
        _first = False
        ch = chunk[names[chrom_i]].astype(str).str.strip().str.upper().str.replace("CHR", "", regex=False)
        st = pd.to_numeric(chunk[names[start_i]], errors="coerce")
        valid = st.notna()
        keys = ch[valid] + ":" + st[valid].astype("int64").astype(str)
        for k, fm in probe_variants.items():
            probe_counts[k] += int(keys.map(fm).notna().sum())
log(f"coordinate variant probe on {have[0]}: " + json.dumps(probe_counts))
_best = max(probe_variants, key=lambda k: probe_counts[k])
featmap_str = probe_variants[_best]
log(f"using coordinate variant: {_best} ({probe_counts[_best]}/{len(all_feats)} feats on probe sample)")

# ---------- 5. parallel chunked extraction ----------
# counts mode: rows are single-strand cytosines; adjacent rows may be the two
# strands of the same CpG with different coverage -> accumulate M/U per feature
def _extract_one(args):
    (tp, name, sample_key, featmap, nms, ci, si, md, sk, comp) = args
    vals = {}
    try:
        agg = {}
        with tarfile.open(tp) as tf:
            fh = tf.extractfile(name)
            first = True
            for chunk in pd.read_csv(fh, sep="\t", chunksize=2_000_000, compression=comp,
                                     header=None, names=nms, skiprows=sk if first else 0,
                                     low_memory=False):
                first = False
                ch = chunk[nms[ci]].astype(str).str.strip().str.upper().str.replace("CHR", "", regex=False)
                st = pd.to_numeric(chunk[nms[si]], errors="coerce")
                valid = st.notna()
                if not valid.any():
                    continue
                keys = ch[valid] + ":" + st[valid].astype("int64").astype(str)
                feats = keys.map(featmap)
                hit = feats.notna()
                if not hit.any():
                    continue
                if md[0] == "counts":
                    m_ = pd.to_numeric(chunk[nms[md[1]]], errors="coerce")[valid][hit]
                    u_ = pd.to_numeric(chunk[nms[md[2]]], errors="coerce")[valid][hit]
                    for f, mv, uv in zip(feats[hit], m_.fillna(0.0), u_.fillna(0.0)):
                        a = agg.get(f)
                        if a is None:
                            agg[f] = [float(mv), float(uv)]
                        else:
                            a[0] += float(mv)
                            a[1] += float(uv)
                else:
                    v = pd.to_numeric(chunk[nms[md[1]]], errors="coerce")[valid][hit]
                    for f, vv in zip(feats[hit], v):
                        a = agg.get(f)
                        if a is None:
                            agg[f] = [float(vv), 1.0]
                        else:
                            a[0] += float(vv)
                            a[1] += 1.0
        for f, a in agg.items():
            if md[0] == "counts":
                den = a[0] + a[1]
                if den > 0:
                    vals[f] = a[0] / den
            else:
                vals[f] = a[0] / a[1]
    except Exception as e:
        return sample_key, vals, f"{type(e).__name__}: {str(e)[:200]}"
    return sample_key, vals, None

comp = "gzip" if member_by_gsm[have[0]].endswith(".gz") else None
tasks = [(tar_path, member_by_gsm[g], g, featmap_str, names, chrom_i, start_i, mode, skiprows, comp)
         for g in have]
results = {}
errs = {}
nproc = min(4, multiprocessing.cpu_count())
log(f"parallel extraction with {nproc} processes")
try:
    ctx = multiprocessing.get_context("fork")
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=nproc, mp_context=ctx) as ex:
        for i, (g, vals, err) in enumerate(ex.map(_extract_one, tasks)):
            results[g] = vals
            if err:
                errs[g] = err
            log(f"[{i+1}/{len(have)}] {g} ({g2l[g]}): {len(vals)} clock CpGs" + (f" ERR {err}" if err else ""))
except Exception as e:
    log(f"pool failed ({e}); sequential fallback")
    results = {}
    for i, t in enumerate(tasks):
        g, vals, err = _extract_one(t)
        results[g] = vals
        if err:
            errs[g] = err
        log(f"[{i+1}/{len(have)}] {g}: {len(vals)}" + (f" ERR {err}" if err else ""))
if errs:
    log(f"errors: {json.dumps(errs)}")

got_counts = {g: len(v) for g, v in results.items()}
log("per-sample clock CpG counts: " + json.dumps(got_counts))
low = [g for g, n in got_counts.items() if n < len(all_feats) * 0.3]
if len(low) > len(have) * 0.3:
    log("majority of samples extracted <30% clock CpGs - coordinate convention mismatch - ABORT")
    raise SystemExit(1)

beta = pd.DataFrame.from_dict(results, orient="index")
beta.index.name = "gsm"
log(f"beta matrix: {beta.shape}; non-NaN fraction={beta.notna().mean().mean():.3f}")

# value scale check (percent vs fraction)
med_all = float(beta.stack().median())
scale_note = None
if med_all > 1.5:
    scale_note = "values look like percentages; dividing by 100"
    log(scale_note)
    beta = beta / 100.0

# ---------- 5b. sanity gates ----------
if beta.notna().mean().mean() < 0.5:
    log("too many NaN clock CpGs overall - ABORT")
    raise SystemExit(1)
if beta.dropna(how="all").drop_duplicates().shape[0] <= 1:
    log("constant beta matrix - ABORT")
    raise SystemExit(1)
log("sanity gate passed")
beta.to_csv(os.path.join(OUT, "gse89275_clockfeat_betas.csv.gz"), compression="gzip")

# ---------- 6. per-clock coverage + selection ----------
cov_rows, selected = [], []
for c, info in clock_info.items():
    if "coords" not in info:
        continue
    feats_c = list(info["coords"].keys())
    present = sum(1 for f in feats_c if f in beta.columns and beta[f].notna().any())
    frac = present / len(feats_c) if feats_c else 0.0
    cov_rows.append({"clock": c, "n_features": len(feats_c), "present": present, "coverage": round(frac, 3)})
    if frac >= 0.5:
        selected.append(c)
pd.DataFrame(cov_rows).to_csv(os.path.join(OUT, "gse89275_clock_coverage.csv"), index=False)
log("coverage: " + json.dumps(cov_rows))
if not selected:
    log("no clock reaches 50% coverage - ABORT (report degradation)")
    raise SystemExit(1)
log(f"selected clocks: {selected}")

df_in = beta.reindex(columns=sorted({f for c in selected for f in clock_info[c]["coords"]}))
try:
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="knn", verbose=False)
except Exception as e:
    log(f"knn imputation failed ({e}); fallback mean")
    adata = pg.pp.df_to_adata(df_in, imputer_strategy="mean", verbose=False)
pg.pred.predict_age(adata, clock_names=selected, verbose=False)
res = adata.obs.copy()
res.index.name = "sample_id"
res = res.reset_index()
log(f"predicted columns: {list(res.columns)}")

res["label"] = res["sample_id"].map(g2l)
log("label counts after join: " + str(res["label"].value_counts().to_dict()))
if res["label"].isna().any():
    log(f"UNMATCHED: {res[res['label'].isna()]['sample_id'].tolist()}")

# ---------- 7. dual-clock analysis vs Young baseline ----------
BASE = "Young"
base = res[res["label"] == BASE]
if len(base) < 2:
    log("Young baseline group missing - ABORT")
    raise SystemExit(1)
dev_clock = next((c for c in selected if re.search(r"(?i)dev|embryo|gest", c)), None)
DEGRADED = dev_clock is None
if DEGRADED:
    log("DEGRADED: no developmental clock applicable (coordinate clocks are all aging clocks); "
        "recording as mouse-dev-axis finding")
    dev_clock = next((c for c in selected if c != selected[0]), selected[0])

for c in selected:
    mu, sd = base[c].mean(), base[c].std(ddof=1)
    if not sd or np.isnan(sd):
        sd = 1.0
    res[f"{c}_z"] = (res[c] - mu) / sd
res["aging_z"] = res[f"{selected[0]}_z"]
res["second_z"] = res[f"{dev_clock}_z"]

dwarf_old = [g for g in sorted(res["label"].dropna().unique()) if str(g).startswith("dwarf") and "22m" in str(g)]
order = [g for g in ["Young", "CR22m", "RAP22m", "Old"] + dwarf_old if g in set(res["label"].dropna())]

def quadrant(r):
    if r["label"] == BASE:
        return "Young_baseline"
    az, dz = r["aging_z"], r["second_z"]
    if az < 0 and dz >= 0:
        return "Q_aging_young+2nd_old(decouple)"
    if az < 0 and dz < 0:
        return "Q_aging_young+2nd_young(co-reset)"
    if az >= 0 and dz < 0:
        return "Q_aging_old+2nd_young"
    return "Q_aging_old+2nd_old"
res["quadrant"] = res.apply(quadrant, axis=1)
log("quadrant counts: " + str(res["quadrant"].value_counts().to_dict()))
res.to_csv(os.path.join(OUT, "gse89275_dualclock_results.csv"), index=False)

group_medians = {g: {c: float(res[res["label"] == g][c].median()) for c in selected}
                 for g in sorted(res["label"].dropna().unique())}
log("group medians: " + json.dumps(group_medians))

summary = {
    "dataset": "GSE89275",
    "n_samples": int(len(res)),
    "label_counts": res["label"].value_counts().to_dict(),
    "clocks_selected": selected,
    "aging_clock": selected[0],
    "second_clock": dev_clock,
    "dev_axis_degraded": DEGRADED,
    "degradation_note": ("no developmental/GA clock applicable to adult mouse WGBS; second axis = "
                         + dev_clock + " (coordinate aging clock cross-check, NOT a dev axis)") if DEGRADED else None,
    "clock_coverage": cov_rows,
    "value_scale_note": scale_note,
    "group_medians": group_medians,
    "quadrant_counts": res["quadrant"].value_counts().to_dict(),
    "baseline_group": BASE,
}
with open(os.path.join(OUT, "gse89275_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)

# ---------- 8. plots ----------
fig, ax = plt.subplots(figsize=(9, 5.5))
for gi, g in enumerate(order):
    sub = res[res["label"] == g]
    ax.scatter(np.full(len(sub), gi) + np.random.uniform(-0.15, 0.15, len(sub)), sub[selected[0]], s=55, alpha=0.8)
    ax.hlines(np.median(sub[selected[0]]), gi - 0.3, gi + 0.3, color="k", lw=1.5)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=30, ha="right", fontsize=9)
ax.set_ylabel(f"{selected[0]} predicted age")
ax.set_title(f"GSE89275 WGBS liver - {selected[0]} clock by group")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "gse89275_clock_by_group.png"), dpi=150)
plt.close(fig)

fig, ax = plt.subplots(figsize=(7.5, 6.5))
for g in order:
    sub = res[res["label"] == g]
    ax.scatter(sub["aging_z"], sub["second_z"], s=60, alpha=0.75, label=g)
ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
ax.set_xlabel(f"{selected[0]} z (vs Young)")
ax.set_ylabel(f"{dev_clock} z (vs Young)")
ax.set_title("GSE89275 dual-clock plane" + (" [DEGRADED: 2nd axis = aging clock cross-check]" if DEGRADED else ""),
             fontsize=10)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "gse89275_dualclock_scatter.png"), dpi=150)
plt.close(fig)

log("DONE D-3")
