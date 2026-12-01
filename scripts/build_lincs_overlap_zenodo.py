"""E1/E2 stratification against the actual LINCS pretraining corpus.

Supersedes build_lincs_overlap.py, which matched against GEO's full perturbagen
list -- a superset that answered "is this compound anywhere in LINCS" rather
than "was it in the file the checkpoint trained on". This matches against
Zenodo's Lincs_L1000.h5ad itself.

  python scripts/build_lincs_overlap_zenodo.py <Lincs_L1000.h5ad> [--out PATH]

Writes reference/tggates_lincs_overlap.csv, keeping the GEO-derived columns
alongside the Zenodo ones so the two can be compared.

WHAT "SEEN IN PRETRAINING" MEANS HERE
train_lincs.py defaults to --split_key random_split_0, which splits by SAMPLE,
not by compound. Under it 17,201 of the 17,202 compounds have at least one row
in train, so being present in the file is equivalent to having been trained on.
(drug_split_0, a compound-level split, would put only 10,321 in train -- but
that is not the split the shipped checkpoint's default uses.) The script reports
both so the choice stays visible.

Only trt_cp rows are considered; ctl_vehicle rows carry no compound.

MATCHING, as in the DILI build:
  1. full InChIKey
  2. InChIKey block 1 (connectivity; ignores stereochemistry and protonation
     but NOT extra components, so a salt differs from its free base)
  3. block 1 of the TG-GATEs desalted parent
  4. name, always flagged
A block-1-only match whose names also disagree is REJECTED -- that is how
D-Galactosamine matched glucosamine, a C4 epimer, in earlier passes.
"""
import pathlib
import sys

import h5py
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REF = pathlib.Path(__file__).resolve().parent.parent / "reference"
H5AD = sys.argv[1]
DEST = pathlib.Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv \
    else REF / "tggates_lincs_overlap.csv"


def ikey(smi):
    if not smi or str(smi) in ("", "nan", "-666"):
        return ""
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return ""
    try:
        return Chem.MolToInchiKey(m)
    except Exception:
        return ""


def b1(k):
    return k.split("-")[0] if k else ""


def norm(s):
    return "".join(c for c in str(s).lower() if c.isalnum())


# ------------------------------------------------- read the corpus's obs -----
f = h5py.File(H5AD, "r")
o, C = f["obs"], f["obs"]["__categories"]


def cat(k):
    return np.array(C[k]).astype(str)[np.array(o[k])]


keep = cat("pert_type") == "trt_cp"
corpus = pd.DataFrame({
    "pert_iname": cat("pert_iname")[keep],
    "pert_id": cat("pert_id")[keep],
    "smiles": cat("canonical_smiles")[keep],
    "random_split_0": cat("random_split_0")[keep],
    "drug_split_0": cat("drug_split_0")[keep],
})
f.close()

print(f"corpus: {len(corpus):,} trt_cp rows, {corpus.pert_iname.nunique():,} compounds")
g = corpus.groupby("pert_iname")
in_rnd = g.random_split_0.apply(lambda s: (s == "train").any())
in_drug = g.drug_split_0.apply(lambda s: (s == "train").any())
print(f"  >=1 train row under random_split_0 (the default): "
      f"{int(in_rnd.sum()):,} / {len(in_rnd):,}")
print(f"  >=1 train row under drug_split_0                : "
      f"{int(in_drug.sum()):,} / {len(in_drug):,}")

# one record per compound; InChIKeys computed from the corpus's own SMILES
cmpd = corpus.drop_duplicates("pert_iname").set_index("pert_iname")
uniq = sorted({s for s in corpus.smiles.unique() if s and s != "-666"})
print(f"\ncomputing InChIKeys for {len(uniq):,} unique SMILES...")
keymap = {s: ikey(s) for s in uniq}
print(f"  parsed: {sum(1 for v in keymap.values() if v):,} / {len(uniq):,}")

lincs = pd.DataFrame({
    "pert_iname": cmpd.index,
    "pert_id": cmpd.pert_id.values,
    "smiles": cmpd.smiles.values,
})
lincs["inchikey"] = lincs.smiles.map(lambda s: keymap.get(s, ""))
lincs["b1"] = lincs.inchikey.map(b1)
lincs["in_train_random"] = in_rnd.reindex(lincs.pert_iname).values
lincs["in_train_drug"] = in_drug.reindex(lincs.pert_iname).values

by_full, by_blk, by_name = {}, {}, {}
for r in lincs.itertuples():
    if r.inchikey:
        by_full.setdefault(r.inchikey, []).append(r)
        by_blk.setdefault(r.b1, []).append(r)
    by_name.setdefault(norm(r.pert_iname), []).append(r)
print(f"  distinct full keys: {len(by_full):,}   block1: {len(by_blk):,}")

# ------------------------------------------------------ match the 144 --------
tg = pd.read_csv(REF / "tggates_compounds.csv").fillna("")
# The prior call always comes from the committed reference file, never from
# DEST -- otherwise a --out run to a fresh path silently compares against
# nothing and reports zero changes.
PRIOR = REF / "tggates_lincs_overlap.csv"
prior = pd.read_csv(PRIOR).fillna("") if PRIOR.exists() else None
prior_stratum = dict(zip(prior.drugid, prior.stratum)) if prior is not None else {}
print(f"\nprior stratum source: {PRIOR if prior is not None else '(none)'}")

rows = []
for r in tg.itertuples():
    key = str(r.inchikey).strip()
    pkey = ikey(r.smiles_parent) if r.smiles_parent else ""
    hits, method, conf = [], "", ""
    if key and key in by_full:
        hits, method, conf = by_full[key], "inchikey_full", "high"
    elif key and b1(key) in by_blk:
        hits, method, conf = by_blk[b1(key)], "inchikey_block1", "high"
    elif pkey and b1(pkey) in by_blk:
        hits, method, conf = by_blk[b1(pkey)], "inchikey_block1_parent", "high"
    else:
        for nm in (r.drugid, r.resolved_name):
            if nm and norm(nm) in by_name:
                hits, method, conf = by_name[norm(nm)], "name_only", "low"
                break

    crosscheck = ""
    if hits and method != "name_only":
        ours = {norm(x) for x in (r.drugid, r.dataset_drugid, r.resolved_name) if x}
        crosscheck = "agree" if any(
            len(norm(h.pert_iname)) >= 5 and
            any(norm(h.pert_iname) == a or norm(h.pert_iname) in a
                or a in norm(h.pert_iname) for a in ours if len(a) >= 5)
            for h in hits) else "differ"

    notes = []
    if method == "inchikey_block1" and crosscheck == "differ":
        notes.append(f"REJECTED block1-only match to LINCS '{hits[0].pert_iname}' "
                     f"- names differ and block 1 ignores stereochemistry")
        hits, method, conf = [], "", ""

    if hits:
        h = hits[0]
        stratum, reason = "E1", f"present in the pretraining corpus as '{h.pert_iname}'"
        if method == "name_only":
            notes.append("matched by name only - verify")
            conf = "low"
        if crosscheck == "differ":
            notes.append(f"structure matches '{h.pert_iname}' but names differ")
        if len(hits) > 1:
            notes.append(f"{len(hits)} corpus entries share this key: "
                         + ", ".join(sorted({x.pert_iname for x in hits})[:6]))
        if not any(x.in_train_random for x in hits):
            notes.append("present but NOT in the random_split_0 train partition")
    else:
        stratum, reason = "E2", "absent from the pretraining corpus"

    rows.append(dict(
        drugid=r.drugid, dataset_drugid=r.dataset_drugid,
        inchikey=key, inchikey_block1=b1(key),
        stratum=stratum, stratum_source="zenodo_lincs_l1000",
        in_lincs=stratum == "E1",
        lincs_identifier=hits[0].pert_id if hits else "",
        lincs_pert_iname=hits[0].pert_iname if hits else "",
        lincs_n_entries=len(hits),
        in_train_random_split_0=bool(hits and any(x.in_train_random for x in hits)),
        in_train_drug_split_0=bool(hits and any(x.in_train_drug for x in hits)),
        match_method=method, match_confidence=conf,
        name_crosscheck=crosscheck,
        stratum_reason=reason,
        notes="; ".join(notes),
        prior_stratum_geo=prior_stratum.get(r.drugid, ""),
    ))

out = pd.DataFrame(rows)
out["stratum_changed"] = (
    (out.prior_stratum_geo != "") & (out.stratum != out.prior_stratum_geo)).astype(int)
out.to_csv(DEST, index=False)

print(f"\nwrote {len(out)} rows -> {DEST}")
print(out.stratum.value_counts().to_string())
print("\nmatch method:")
print(out.match_method.replace("", "(unmatched)").value_counts().to_string())
print(f"\nin random_split_0 train: {int(out.in_train_random_split_0.sum())} of "
      f"{int((out.stratum == 'E1').sum())} E1")
print(f"in drug_split_0 train  : {int(out.in_train_drug_split_0.sum())} of "
      f"{int((out.stratum == 'E1').sum())} E1")
ch = out[out.stratum_changed == 1]
print(f"\nSTRATUM CHANGES vs the GEO-derived call: {len(ch)}")
if len(ch):
    print(ch[["drugid", "prior_stratum_geo", "stratum", "lincs_pert_iname",
              "match_method"]].to_string(index=False))
n = out[out.notes != ""]
print(f"\nnotes on {len(n)} compounds:")
for r in n.itertuples():
    print(f"  {r.drugid:<32} {r.notes}")
