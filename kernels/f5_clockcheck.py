# F5 preflight - verify clock tooling on Kaggle before batch D build.
# Checks: pyaging install, API surface, and whether each target clock model name
# resolves (Horvath 2013 pan-tissue, skin&blood 2018, mammal40; fetal/gestational
# clocks Knight 2016 / Bohlin 2016; mouse clocks Petkovich/Stubbs if bundled).
# Pure introspection - never crashes on API guesses.
import subprocess, time
import pandas as pd
import numpy as np
T0 = time.time()

def log(m):
    print(f"[{time.time()-T0:6.0f}s] {m}", flush=True)

log("pip install pyaging")
r = subprocess.run(["pip", "install", "-q", "pyaging"], capture_output=True, text=True)
if r.returncode != 0:
    print(r.stderr[-3000:], flush=True)
    raise SystemExit(f"pyaging install failed rc={r.returncode}")

import pyaging as pg
log(f"pyaging version: {getattr(pg, '__version__', 'unknown')}")
log(f"pyaging top-level: {[x for x in dir(pg) if not x.startswith('_')]}")

try:
    from pyaging import utils
    log(f"pyaging.utils: {[x for x in dir(utils) if not x.startswith('_')]}")
except Exception as e:
    log(f"utils import failed: {e}")

try:
    from pyaging.pre import preprocess
    log(f"pyaging.pre: {[x for x in dir(preprocess) if not x.startswith('_')][:40]}")
except Exception as e:
    log(f"pre import failed: {e}")

# probe: does pg.pred accept a dummy df + model_name? existence vs feature mismatch
dummy = pd.DataFrame({"cpg": [f"cg{i:08d}" for i in range(100)]}).set_index("cpg")
for c in dummy.columns:
    dummy[c] = np.random.rand(len(dummy))
dummy = dummy.T

targets = ["horvath2013", "skinandblood", "mammalian40", "mammal40", "bohlin",
           "knight", "petkovich", "stubbs", "meermouse"]
for t in targets:
    try:
        res = pg.pred(dummy, model_name=t)
        log(f"  {t}: PRED-OK (unlikely with dummy features) type={type(res)}")
    except Exception as e:
        msg = str(e)
        kind = "NOT-FOUND" if ("model" in msg.lower() and ("not" in msg.lower() or "available" in msg.lower())) \
               else "EXISTS(feature/check error)"
        log(f"  {t}: {kind} -> {type(e).__name__}: {msg[:180]}")

log("DONE preflight")
