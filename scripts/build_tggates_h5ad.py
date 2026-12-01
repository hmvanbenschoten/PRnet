#!/usr/bin/env python
"""Build a PRnet-format .h5ad from the TG-GATEs human in-vitro ToxicoSet.

Projects the ToxicoSet's RMA log2 expression onto the 978 LINCS landmark
genes in the exact order PRnet's checkpoint expects, and attaches the obs
columns PRnet's data/Dataset.py requires.

The ToxicoSet and every file under reference/ are read-only here.

Usage:
    python scripts/build_tggates_h5ad.py \
        --toxicoset ../benchmark/ToxicoSet_TGGATES_human_CoreGx2.16.rds \
        --out data/tggates_human_lincs978.h5ad \
        --impute row_mean

Expression is exported on the native RMA log2 scale. PRnet's entry scripts
apply sc.pp.normalize_total + sc.pp.log1p at load time, so nothing is
normalised here (see CLAUDE.md / KNOWN_ISSUES.md section 3).
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile

import anndata as ad
import numpy as np
import pandas as pd

REF_GENES = "reference/l1000_landmark_genes.csv"
REF_CMPD = "reference/tggates_compounds.csv"
REF_DOSE = "reference/tggates_doses.csv"
REF_OVER = "reference/tggates_lincs_overlap.csv"
CELL_TYPE = "Hepatocyte"
CONTROL_SMILES = "unknown"
DROP = ["Cyclosporin A", "Tannic acid"]

# Extracts the three pieces we need from the ToxicoSet. Read-only.
R_EXPORT = r"""
suppressPackageStartupMessages({library(ToxicoGx); library(CoreGx); library(SummarizedExperiment)})
args <- commandArgs(trailingOnly=TRUE)
tset <- readRDS(args[1]); outdir <- args[2]; featfile <- args[3]
se  <- molecularProfilesSlot(tset)[["rna"]]
cd  <- as.data.frame(colData(se))
inf <- treatmentResponse(tset)$info

feats <- readLines(featfile)
feats <- feats[nzchar(feats)]
missing <- setdiff(feats, rownames(se))
if (length(missing)) stop("features absent from ToxicoSet: ", paste(head(missing,5), collapse=", "))

E <- assay(se, "exprs")[feats, , drop=FALSE]
# arrays x genes, rownames = samplename
E <- t(E)
rownames(E) <- as.character(cd$samplename)
write.csv(E, file.path(outdir, "exprs.csv"), quote=FALSE)
write.csv(cd, file.path(outdir, "coldata.csv"), row.names=FALSE)
write.csv(inf, file.path(outdir, "sensinfo.csv"), row.names=FALSE)
cat("exported", nrow(E), "arrays x", ncol(E), "genes\n")
"""


def log(msg: str) -> None:
    print(msg, flush=True)


def export_from_toxicoset(rds: str, feature_ids: list[str], tmpdir: str) -> tuple:
    featfile = os.path.join(tmpdir, "features.txt")
    with open(featfile, "w") as f:
        f.write("\n".join(feature_ids) + "\n")
    rfile = os.path.join(tmpdir, "export.R")
    with open(rfile, "w") as f:
        f.write(R_EXPORT)
    r = subprocess.run(["Rscript", rfile, rds, tmpdir, featfile],
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"R export failed:\n{r.stdout}\n{r.stderr}")
    log("  " + r.stdout.strip().splitlines()[-1])
    E = pd.read_csv(os.path.join(tmpdir, "exprs.csv"), index_col=0)
    E.index = E.index.astype(str)
    cd = pd.read_csv(os.path.join(tmpdir, "coldata.csv"))
    si = pd.read_csv(os.path.join(tmpdir, "sensinfo.csv"))
    return E, cd, si


def _barcode(v) -> str:
    """Normalise a barcode cell to its digit string.

    Low and High contain NaNs, so pandas types those columns float64 and a
    barcode arrives as "3016011029.0". Control and Middle have no NaNs and
    arrive as int64. Both must collapse to the same string as
    colData.samplename, or every pairing lookup silently misses.
    """
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    s = str(v).strip()
    if s in ("", "nan", "NA", "None"):
        return ""
    try:
        return str(int(float(s)))
    except ValueError:
        return s


def build_pairing(sensinfo: pd.DataFrame) -> dict:
    """barcode -> control barcode, from the Control/Low/Middle/High columns."""
    pair = {}
    for _, r in sensinfo.iterrows():
        ctrl = _barcode(r["Control"])
        if not ctrl:
            continue
        pair[ctrl] = ctrl  # a control is its own pair
        for col in ("Low", "Middle", "High"):
            v = _barcode(r[col])
            if v:
                pair[v] = ctrl
    return pair


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--toxicoset", required=True)
    p.add_argument("--out", default="data/tggates_human_lincs978.h5ad")
    p.add_argument("--impute", choices=["row_mean", "zero"], default="row_mean",
                   help="fill for the landmark genes absent from the ToxicoSet")
    p.add_argument("--keep-tmp", action="store_true")
    a = p.parse_args()

    # ---- reference tables (read-only) ------------------------------------
    log("== reference tables ==")
    genes = pd.read_csv(REF_GENES).fillna("")
    assert list(genes.position) == list(range(len(genes))), "gene positions not 0..n-1"
    log(f"  landmarks           : {len(genes)}")
    mapped = genes[genes.toxicoset_feature_id != ""]
    log(f"  mapped / imputed    : {len(mapped)} / {len(genes) - len(mapped)}")

    cmpd = pd.read_csv(REF_CMPD).fillna("")
    dose = pd.read_csv(REF_DOSE).fillna("")
    over = pd.read_csv(REF_OVER).fillna("")
    log(f"  compounds           : {len(cmpd)}")

    # parent structure where one exists, else the as-supplied structure
    smiles = {r.drugid: (r.smiles_parent or r.smiles_isomeric) for _, r in cmpd.iterrows()}
    stratum = dict(zip(over.drugid, over.stratum))

    # ---- pull from the ToxicoSet ----------------------------------------
    log("== extracting from ToxicoSet (read-only) ==")
    tmp = tempfile.mkdtemp(prefix="tggates_build_")
    E, cd, si = export_from_toxicoset(a.toxicoset, list(mapped.toxicoset_feature_id), tmp)
    cd["samplename"] = cd.samplename.astype(str)
    log(f"  colData             : {cd.shape[0]} arrays")

    pair = build_pairing(si)
    log(f"  pairing entries     : {len(pair)} ({sum(k == v for k, v in pair.items())} controls)")

    # ---- scope ------------------------------------------------------------
    log("== scope ==")
    keep = cd[~cd.treatmentid.isin(DROP)].copy()
    log(f"  dropped {DROP}: {len(cd) - len(keep)} arrays")
    log(f"  arrays retained     : {len(keep)}  (expected 2354)")

    dmap = dose.set_index("celfilename")
    keep = keep[keep.celfilename.isin(dmap.index)]
    bars = list(keep.samplename)

    # ---- X ----------------------------------------------------------------
    log(f"== expression matrix (impute={a.impute}) ==")
    obs_feat = list(mapped.toxicoset_feature_id)
    sub = E.loc[bars, obs_feat]
    assert not sub.isna().any().any(), "NaNs in the ToxicoSet expression subset"

    X = np.zeros((len(bars), len(genes)), dtype=np.float64)
    pos_mapped = list(mapped.position)
    X[:, pos_mapped] = sub.to_numpy()

    imputed_pos = [p for p in genes.position if p not in set(pos_mapped)]
    if a.impute == "row_mean":
        fill = sub.to_numpy().mean(axis=1)
        X[:, imputed_pos] = fill[:, None]
    else:
        X[:, imputed_pos] = 0.0

    obs_sum = X[:, pos_mapped].sum(axis=1)
    imp_sum = X[:, imputed_pos].sum(axis=1)
    frac = imp_sum / (obs_sum + imp_sum)
    log(f"  observed genes      : {len(pos_mapped)}   imputed: {len(imputed_pos)}")
    log(f"  imputed fraction of row sum: min {frac.min():.4f}  median "
        f"{np.median(frac):.4f}  max {frac.max():.4f}")
    log(f"  row sum WITHOUT imputed : median {np.median(obs_sum):9.1f}  "
        f"IQR {np.percentile(obs_sum,25):.1f}-{np.percentile(obs_sum,75):.1f}")
    log(f"  row sum WITH imputed    : median {np.median(obs_sum+imp_sum):9.1f}  "
        f"IQR {np.percentile(obs_sum+imp_sum,25):.1f}-{np.percentile(obs_sum+imp_sum,75):.1f}")
    log(f"  inflation factor        : {np.median(obs_sum+imp_sum)/np.median(obs_sum):.4f}x "
        f"(= 978/{len(pos_mapped)} if row_mean)")
    X = X.astype(np.float32)

    # ---- obs ---------------------------------------------------------------
    log("== obs ==")
    d = dmap.loc[list(keep.celfilename)]
    doses = pd.to_numeric(d.concentration_um).to_numpy()
    drugs = list(keep.treatmentid)
    is_ctrl = np.array([x == "control" for x in keep.xptype])
    doses[is_ctrl] = 0.0

    obs = pd.DataFrame(index=pd.Index(bars, name=None))
    obs["celfilename"] = list(keep.celfilename)
    obs["drugid"] = drugs
    obs["condition"] = ["DMSO" if c else g for c, g in zip(is_ctrl, drugs)]
    obs["cell_type"] = CELL_TYPE
    obs["dose"] = doses.astype(float)
    obs["SMILES"] = [CONTROL_SMILES if c else smiles.get(g, "") for c, g in zip(is_ctrl, drugs)]
    obs["cov_drug_name"] = [f"{CELL_TYPE}_{c}" for c in obs.condition]
    obs["cov_drug_dose_name"] = [f"{CELL_TYPE}_{c}_{v}" for c, v in zip(obs.condition, obs.dose)]
    obs["paired_control_index"] = [pair.get(b, "") for b in bars]
    obs["control"] = is_ctrl.astype(int)
    obs["dose_level"] = list(d.dose_level)
    obs["duration"] = list(keep.duration)
    obs["exp_id"] = list(keep.exp_id)
    obs["group_id"] = list(keep.group_id)
    obs["individual_id"] = list(keep.individual_id)
    obs["batchid"] = list(keep.batchid)
    obs["LDH"] = list(keep.LDH)
    obs["DNA"] = list(keep.DNA)
    obs["stratum"] = [stratum.get(g, "") for g in drugs]
    obs["split"] = ""
    log(f"  rows {len(obs)}  controls {int(obs.control.sum())}  "
        f"perturbed {int((~is_ctrl).sum())}")

    # ---- var ---------------------------------------------------------------
    var = pd.DataFrame(index=pd.Index(list(genes.gene_symbol), name=None))
    var["position"] = list(genes.position)
    var["ensembl_id"] = list(genes.ensembl_id)
    var["imputed"] = [fid == "" for fid in genes.toxicoset_feature_id]

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.uns["build"] = {
        "source": os.path.basename(a.toxicoset),
        "gene_order": REF_GENES,
        "impute": a.impute,
        "n_imputed_genes": len(imputed_pos),
        "scale": "RMA log2, NOT normalised (PRnet applies normalize_total+log1p at load)",
        "dropped_compounds": DROP,
    }

    # ---- validation --------------------------------------------------------
    log("== validation ==")
    fails = []
    idx = set(adata.obs.index)
    pert = adata.obs[adata.obs.control == 0]
    ctrl = adata.obs[adata.obs.control == 1]

    nopair = pert[pert.paired_control_index == ""]
    fails += [f"no pairing entry for perturbed row: {r.Index}" for r in nopair.itertuples()]
    bad = pert[(pert.paired_control_index != "") & (~pert.paired_control_index.isin(idx))]
    fails += [f"paired_control_index '{r.paired_control_index}' not in obs.index: {r.Index}"
              for r in bad.itertuples()]

    present = pert[pert.paired_control_index.isin(idx)]
    pcd = adata.obs.loc[present.paired_control_index, "dose"].to_numpy()
    for lbl, dv in zip(present.index[pcd != 0.0], pcd[pcd != 0.0]):
        fails.append(f"paired control has dose {dv} != 0: {lbl}")

    for lbl, dv in zip(ctrl.index, ctrl.dose):
        if dv != 0.0:
            fails.append(f"control row has nonzero dose {dv}: {lbl}")

    unreached = set(ctrl.index) - set(pert.paired_control_index)
    fails += [f"control unreachable from any perturbed row: {b}" for b in sorted(unreached)]

    if list(adata.var.index) != list(genes.gene_symbol):
        fails.append("gene order does not match the reference CSV")
    if np.isnan(adata.X).any():
        fails.append(f"NaNs in X: {int(np.isnan(adata.X).sum())}")
    if adata.X.shape[1] != 978:
        fails.append(f"X.shape[1] == {adata.X.shape[1]}, expected 978")
    miss_smiles = pert[pert.SMILES == ""]
    fails += [f"perturbed row has no SMILES: {r.Index}" for r in miss_smiles.itertuples()]

    if fails:
        log(f"  FAILED: {len(fails)} problem(s)")
        for f in fails[:40]:
            log(f"    - {f}")
        if len(fails) > 40:
            log(f"    ... and {len(fails)-40} more")
    else:
        log("  all checks passed")
        log(f"    gene order element-wise match : True")
        log(f"    NaNs in X                     : 0")
        log(f"    X.shape                       : {adata.X.shape}")
        log(f"    controls reachable            : {len(ctrl)}/{len(ctrl)}")

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    adata.write_h5ad(a.out)
    log(f"\nwrote {a.out}  ({os.path.getsize(a.out)/1e6:.1f} MB)")
    if not a.keep_tmp:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
