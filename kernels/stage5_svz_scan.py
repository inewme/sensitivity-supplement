# Stage 5 - SVZ-targeted validation scan (GSE224438 via authors' zenodo v2
# Seurat object, record 12613762, md5-verified intact). Official demux labels
# (MULTI_classification_rescued, counts cross-checked against the authors'
# table() output in ciOSKM_seurat_part1.R, 17/17 exact) and official celltype
# annotations are used. Lineage mapping (locked run config):
#   ASC_Lin  <- Astrocyte_qNSC, aNSC_NPC
#   IMMUNE_Lin <- Microglia, Mono_Mac, T-cell
#   NEURON_Lin <- Neuron, Neuroblast
#   OLG_Lin  <- Oligodendrocyte, OPC
#   VASC_Lin <- Endothelial, Pericyte, VascSmoothMuscle
#   unclassified <- Ependymal (excluded from scoring; fraction reported)
# Sensitivity lineage config (mature-cells-only) drops aNSC_NPC and
# Neuroblast. Animal groups: young_untr = A,B,I,J,K; old_untr(ctrl) =
# C,E,G,M,O,Q; old_Dox(primary) = D,F,H,L,N,P.
# R aggregates pseudobulk per animal x lineage; Python runs dualaxis run_scan
# per lineage with brain genesets and brain reference spans (stage4).
import os, sys, json, subprocess, struct, zlib, hashlib
import numpy as np
import pandas as pd

OUT = "/kaggle/working"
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
from dualaxis_bundle import load_genesets, run_scan

RDS = "/tmp/svz_ciOSKM_v2.rds"
V2 = "https://zenodo.org/api/records/12613762/files/svz_ciOSKM_toshare.rds/content"
MD5 = "f327804d131b645312f7b6f4d32a64a7"

def sh(cmd):
    print("+", cmd, flush=True)
    subprocess.run(cmd, shell=True, check=True)

def log(m):
    print(m, flush=True)

if not os.path.exists(RDS) or hashlib.md5(open(RDS, "rb").read()).hexdigest() != MD5:
    sh(f'curl -sS -L --retry 8 --retry-delay 5 --retry-all-errors -C - -o "{RDS}" "{V2}"')

R44 = "/tmp/r44/bin/Rscript"
if not os.path.exists(R44):
    if not os.path.exists("/tmp/mm/bin/micromamba"):
        for src in ("https://micro.mamba.pm/api/micromamba/linux-64/latest",
                    "https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64.tar.bz2"):
            try:
                sh(f'mkdir -p /tmp/mm && curl -sS -L --retry 8 --retry-delay 5 --retry-all-errors "{src}" | tar -xj -C /tmp/mm bin/micromamba')
                break
            except Exception as ex:
                print(f"micromamba download failed from {src}: {ex}", flush=True)
        else:
            raise SystemExit("no micromamba source worked")
    sh("/tmp/mm/bin/micromamba create -y -p /tmp/r44 -c conda-forge r-base=4.4 r-seurat > /kaggle/working/conda_r44.log 2>&1")
log("r44 present: " + str(os.path.exists(R44)))

R_SCRIPT = r"""
suppressMessages(library(Seurat))
obj <- readRDS("/tmp/svz_ciOSKM_v2.rds")
cat("dims:", nrow(obj), ncol(obj), "\n")
md <- obj@meta.data
cnt <- GetAssayData(obj, assay = "RNA", layer = "counts")
cat("counts:", dim(cnt), "\n")

map <- c(Astrocyte_qNSC="ASC_Lin", aNSC_NPC="ASC_Lin",
         Microglia="IMMUNE_Lin", Mono_Mac="IMMUNE_Lin", `T-cell`="IMMUNE_Lin",
         Neuron="NEURON_Lin", Neuroblast="NEURON_Lin",
         Oligodendrocyte="OLG_Lin", OPC="OLG_Lin",
         Endothelial="VASC_Lin", Pericyte="VASC_Lin", VascSmoothMuscle="VASC_LIN_TMP")
map["VascSmoothMuscle"] <- "VASC_Lin"
lin <- unname(map[as.character(md$Celltype)])
lin[is.na(lin)] <- "unclassified"
cat("unclassified cells:", sum(lin == "unclassified"), "of", length(lin), "\n")
drop <- which(lin == "unclassified")
lin <- lin[-drop]

animal <- as.character(md$MULTI_classification_rescued)[-drop]
grp_map <- c(A="young_untr", B="young_untr", I="young_untr", J="young_untr", K="young_untr",
             C="old_untr", E="old_untr", G="old_untr", M="old_untr", O="old_untr", Q="old_untr",
             D="old_Dox", F="old_Dox", H="old_Dox", L="old_Dox", N="old_Dox", P="old_Dox")
grp <- unname(grp_map[substr(animal, 1, 1)])

# sensitivity label (mature-cells-only): aNSC_NPC and Neuroblast dropped
sens <- !(lin == "ASC_Lin" & as.character(md$Celltype)[-drop] == "aNSC_NPC") &
        !(lin == "NEURON_Lin" & as.character(md$Celltype)[-drop] == "Neuroblast")

key <- paste(animal, lin, sep = "|")
keyS <- paste(animal, lin, sep = "|")[sens]
cells_per <- table(key)
write.csv(as.data.frame(cells_per), "/kaggle/working/svz_cells_per_animal_lineage.csv")
write.csv(as.data.frame(table(key[sens])), "/kaggle/working/svz_cells_sensitivity.csv")

suppressMessages(library(Matrix))
cols_keep <- setdiff(seq_len(ncol(cnt)), drop)  # full 16291 space
cat("kept cells:", length(cols_keep), "keys:", length(key), "\n")
agg <- function(keys, cols) {
  fa <- factor(keys)
  Z <- Matrix::sparse.model.matrix(~ 0 + fa)
  colnames(Z) <- levels(fa)
  C <- Matrix::t(cnt[, cols, drop = FALSE])
  cat("agg dims: Z", nrow(Z), ncol(Z), " C", nrow(C), ncol(C), "\n")
  M <- Matrix::crossprod(Z, C)
  M <- as(M, "dgCMatrix")
  M[levels(fa), , drop = FALSE]
}
M <- agg(key, cols_keep)
Ms <- agg(key[sens], cols_keep[sens])
genes <- rownames(cnt)
for (cls in unique(lin)) {
  sel <- grep(paste0("\\|", cls, "$"), rownames(M))
  sub <- M[sel, , drop = TRUE]
  df <- data.frame(grp = grp_map[substr(rownames(sub), 1, 1)], row.names = rownames(sub))
  out <- cbind(df, as.data.frame(unname(sub)))
  colnames(out) <- c("grp", genes)
  write.csv(out, paste0("/kaggle/working/svz_pb_", cls, ".csv"))
  selS <- grep(paste0("\\|", cls, "$"), rownames(Ms))
  if (length(selS)) {
    subS <- Ms[selS, , drop = TRUE]
    dfS <- data.frame(grp = grp_map[substr(rownames(subS), 1, 1)], row.names = rownames(subS))
    outS <- cbind(dfS, as.data.frame(unname(subS)))
    colnames(outS) <- c("grp", genes)
    write.csv(outS, paste0("/kaggle/working/svz_pb_sens_", cls, ".csv"))
  }
}
cat("pseudobulk written\n")
"""
with open("/tmp/agg.R", "w") as fh:
    fh.write(R_SCRIPT)
sh(f"{R44} /tmp/agg.R > /kaggle/working/agg_log.txt 2>&1")
print(open(f"{OUT}/agg_log.txt").read()[:2500], flush=True)

# ---- python scans ----
gs = load_genesets(os.path.join(IN, "genesets_brain"))
REF = {"aging": 1321.452, "maturation": 8423.532, "functional_markers": 7201.833}
YO = {"young_untr": ("young", "young_untr"), "old_Dox": ("primary", "old_Dox")}

summary = {"lineages": {}, "notes": []}
for cls in ("ASC_Lin", "IMMUNE_Lin", "NEURON_Lin", "OLG_Lin", "VASC_Lin"):
    f = f"{OUT}/svz_pb_{cls}.csv"
    if not os.path.exists(f):
        log(f"missing {f}; skip")
        continue
    df = pd.read_csv(f, index_col=0)
    cnt_k = df.drop(columns=["grp"]).T  # genes x samples
    grps = df["grp"]
    ctrl = [s for s in cnt_k.columns if grps[s] == "old_untr"]
    treated = [{"name": s,
                "group": {"old_Dox": "primary", "young_untr": "secondary"}[g],
                "timepoint": g} for s, g in grps.items() if g != "old_untr"]
    log(f"scan {cls}: ctrl={len(ctrl)} treated={len(treated)}")
    res = run_scan(cnt_k, gs, ctrl, treated, REF, primary_timepoint="old_Dox",
                   outdir=os.path.join(OUT, f"scan_{cls}"))
    rep = res["report"]
    quad = res["quadrant"]
    prim_rows = quad[(quad["delta"] == "bio") & (quad["sample"].str.contains("old_Dox"))]
    summary["lineages"][cls] = {
        "n_primary": int(len(prim_rows)),
        "target_quadrant_hits": int(prim_rows["target_quadrant"].sum()),
        "deltaA_neg_sig": int(prim_rows["deltaA_negative_significant"].sum()),
        "dM_within_bio": int(prim_rows["dM_within"].sum()),
        "dF_not_down_bio": int(prim_rows["dF_not_decreased"].sum()),
        "cells_7_5": {k: int(v) for k, v in prim_rows["cell_7_5_bio"].value_counts().items()},
    }
    rep.pop("scores", None)
    rep.pop("residuals_descriptive", None)
    summary["lineages"][cls]["report"] = rep
json.dump(summary, open(f"{OUT}/stage5_svz_summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1)[:2000], flush=True)
print("DONE", flush=True)
