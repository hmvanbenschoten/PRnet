"""Per-compound covariates for stratifying benchmark splits.

Three groups, all at compound grain (144 rows):

  cytotoxicity  -- summarised from reference/tggates_viability.csv (per-array)
                   plus the ToxicoSet's own recomputed slope/AUC profiles, and
                   binned into a response_class.
  chemistry     -- FCFP4 fingerprints under PRnet's own settings, Butina-
                   clustered on Tanimoto distance.
  carried over  -- stratum (E1/E2) and the DILI labels.

Reads only; modifies no ToxicoSet and no existing reference file.

Usage:
  Rscript scripts/dump_tggates_profiles.R <toxicoset.rds> <sens_profiles.csv>
  python scripts/build_tggates_covariates.py <sens_profiles.csv>
"""
import sys, pathlib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem import DataStructs
from rdkit.ML.Cluster import Butina

RDLogger.DisableLog("rdApp.*")

REF = pathlib.Path(__file__).resolve().parent.parent / "reference"
PROFILES = sys.argv[1]
DROP = ["Cyclosporin A", "Tannic acid"]

# PRnet's own fingerprint settings, from data/_utils.py Drug_dose_encoder:
#   AllChem.GetMorganFingerprintAsBitVect(mol, 2, useFeatures=True, nBits=1024)
# useChirality is left at its default False, so stereoisomers collide -- the
# same convention is kept here so clusters mean what the model's input means.
FP_RADIUS, FP_BITS, FP_FEATURES = 2, 1024, True

# Butina cutoff, on Tanimoto DISTANCE (1 - similarity).
BUTINA_CUTOFF = 0.65

# response_class bins on minimum viability (%), as specified.
def response_class(v):
    if pd.isna(v):
        return ""
    if v < 50:
        return "strong"
    if v <= 80:
        return "moderate"
    return "inert"


# ------------------------------------------------------- cytotoxicity --------
via = pd.read_csv(REF / "tggates_viability.csv")
lab = pd.read_csv(REF / "tggates_labels.csv")
cmp_ = pd.read_csv(REF / "tggates_compounds.csv").fillna("")
cmp_ = cmp_[~cmp_.drugid.isin(DROP)]

m = via[via.viability.notna()]
cov = pd.DataFrame({"drugid": sorted(cmp_.drugid.unique())})

agg = m.groupby("drugid").viability.agg(
    viability_min="min", viability_median="median", viability_max="max",
    viability_n="size").round(3)
cov = cov.merge(agg.reset_index(), on="drugid", how="left")

# High dose split by duration -- cytotoxicity that only appears at 24 h is a
# different phenotype from cytotoxicity at 2 h, and a split should not mix them.
hi = m[m.dose_level == "High"]
for d in sorted(hi.duration_h.unique()):
    s = hi[hi.duration_h == d].groupby("drugid").viability.median().round(3)
    cov = cov.merge(s.rename(f"viability_high_{int(d)}h").reset_index(),
                    on="drugid", how="left")

prof = pd.read_csv(PROFILES)
prof = prof[~prof.drugid.isin(DROP)]
p = prof.groupby("drugid").agg(
    slope_median=("slope_recomputed", "median"),
    slope_max=("slope_recomputed", "max"),
    auc_median=("auc_recomputed", "median"),
    auc_max=("auc_recomputed", "max"),
    profile_n=("slope_recomputed", "count"),
    profile_n_rows=("slope_recomputed", "size")).round(4)
cov = cov.merge(p.reset_index(), on="drugid", how="left")

cov["response_class"] = cov.viability_min.map(response_class)

# The fixed bins above are the ones specified, but TG-GATEs' human in-vitro arm
# was dosed to be sublethal (median viability_min 96.5), so they put ~88% of
# compounds in one bin and cannot stratify anything. A tertile split on the same
# quantity is reported alongside: it carries no absolute cytotoxicity meaning,
# but it is balanced by construction and therefore usable as a split variable.
q1, q2 = cov.viability_min.quantile([1 / 3, 2 / 3])
cov["response_tertile"] = pd.cut(
    cov.viability_min, [-np.inf, q1, q2, np.inf],
    labels=["most_responsive", "mid", "least_responsive"])
print(f"tertile cut points on viability_min: {q1:.2f}, {q2:.2f}")

# --------------------------------------------------------- chemistry --------
fps, keep = {}, []
for _, r in cmp_.iterrows():
    smi = r.smiles_parent or r.smiles_isomeric      # parent form where desalted
    mol = Chem.MolFromSmiles(str(smi)) if smi else None
    if mol is None:
        continue
    fps[r.drugid] = AllChem.GetMorganFingerprintAsBitVect(
        mol, FP_RADIUS, useFeatures=FP_FEATURES, nBits=FP_BITS)
    keep.append(r.drugid)

order = sorted(keep)
bits = [fps[d] for d in order]

# Butina needs the lower-triangle distance list, row by row.
dists = []
for i in range(1, len(bits)):
    sims = DataStructs.BulkTanimotoSimilarity(bits[i], bits[:i])
    dists.extend(1.0 - np.asarray(sims))

sweep = {}
for c in (0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8):
    cl = Butina.ClusterData(dists, len(bits), c, isDistData=True)
    sweep[c] = (len(cl), sum(1 for x in cl if len(x) == 1), max(len(x) for x in cl))

clusters = Butina.ClusterData(dists, len(bits), BUTINA_CUTOFF, isDistData=True)
clusters = sorted(clusters, key=len, reverse=True)
cid = {}
for k, members in enumerate(clusters):
    for idx in members:
        cid[order[idx]] = k
cov["cluster_id"] = cov.drugid.map(cid)
cov["cluster_size"] = cov.cluster_id.map(
    {k: len(v) for k, v in enumerate(clusters)})

# ------------------------------------------------------- carry through -------
cov = cov.merge(lab[["drugid", "stratum", "dili_binary_combined",
                     "dili_label_source"]], on="drugid", how="left")
cols = ["drugid", "stratum", "dili_binary_combined", "dili_label_source",
        "viability_min", "viability_median", "viability_max", "viability_n"] \
    + [c for c in cov.columns if c.startswith("viability_high_")] \
    + ["slope_median", "slope_max", "auc_median", "auc_max",
       "profile_n", "profile_n_rows", "response_class", "response_tertile",
       "cluster_id", "cluster_size"]
cov = cov[cols]
cov.to_csv(REF / "tggates_compound_covariates.csv", index=False)

# ------------------------------------------------------------- report --------
print(f"compounds: {len(cov)}   fingerprinted: {len(order)}")
print(f"viability_min range: {cov.viability_min.min()} .. {cov.viability_min.max()}")

print("\n=== profiles (slope / AUC) ===")
print(f"  profile rows: {int(cov.profile_n_rows.sum())}  "
      f"non-null: {int(cov.profile_n.sum())}")
print(f"  compounds with NO profile at all: "
      f"{int((cov.profile_n == 0).sum())}")
print(f"  slope_max == 0 for {int((cov.slope_max == 0).sum())} compounds")
print(f"  auc_max   == 0 for {int((cov.auc_max == 0).sum())} compounds")
print(f"  slope_median describe:\n{cov.slope_median.describe().round(4).to_string()}")

print("\n=== response_class ===")
print(cov.response_class.replace("", "(none)").value_counts().to_string())
print("\nby stratum:")
ct = pd.crosstab(cov.stratum, cov.response_class.replace("", "(none)"))
print(ct.to_string())

print(f"\n=== Butina cutoff sweep (Tanimoto distance) ===")
print(f"{'cutoff':>7} {'clusters':>9} {'singletons':>11} {'largest':>8}")
for c, (n, sg, mx) in sweep.items():
    mark = "  <- chosen" if c == BUTINA_CUTOFF else ""
    print(f"{c:>7} {n:>9} {sg:>11} {mx:>8}{mark}")

print(f"\n=== clusters at cutoff {BUTINA_CUTOFF} ===")
sizes = pd.Series([len(c) for c in clusters])
print(f"  clusters: {len(clusters)}   singletons: {int((sizes == 1).sum())}   "
      f"largest: {int(sizes.max())}   median size: {sizes.median()}")
print("  size distribution:")
print(sizes.value_counts().sort_index().rename_axis("size").to_frame("n_clusters").to_string())

print("\n=== stratum x response_class (the cell sizes that matter) ===")
print(ct.to_string())
print("\n=== stratum x response_tertile (the usable alternative) ===")
print(pd.crosstab(cov.stratum, cov.response_tertile).to_string())
print("\n=== stratum x response_tertile x DILI ===")
print(pd.crosstab([cov.stratum, cov.response_tertile],
                  cov.dili_binary_combined.map(lambda v: "(no label)" if pd.isna(v) else str(int(v)))).to_string())
print("\n=== stratum x response_class x DILI ===")
print(pd.crosstab([cov.stratum, cov.response_class.replace("", "(none)")],
                  cov.dili_binary_combined.map(lambda v: "(no label)" if pd.isna(v) else str(int(v)))).to_string())
print("\n=== cluster spread across strata ===")
both = cov.groupby("cluster_id").stratum.nunique()
print(f"  clusters containing only one stratum: {int((both == 1).sum())} of {len(both)}")
print(f"  clusters spanning E1 and E2        : {int((both == 2).sum())}")
