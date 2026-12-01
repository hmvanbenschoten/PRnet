"""Assemble toxicity labels for the 144 curated TG-GATEs compounds.

Two targets, at two different grains, so two files:

  reference/tggates_labels.csv     144 rows, one per compound. Binary DILI risk
                                   (classification head) plus the original
                                   DILIrank 4-class value, and per-compound
                                   viability summaries.

  reference/tggates_viability.csv  one row per array. % cell viability is NOT a
                                   compound-level quantity -- it is measured per
                                   compound x duration x replicate x dose arm,
                                   which is exactly the grain of an array -- so
                                   the regression target lives here.

DILI source: revalia_external.ltkb.dilirank, joined to
revalia_external.ltkb.dili_compound_matches for structures. See
reference/tggates_labels.README.md for provenance.

Reads only; modifies no ToxicoSet and no existing reference file.

Usage:
  Rscript scripts/dump_tggates_sensitivity.R <toxicoset.rds> <sens_long.csv>
  python scripts/build_tggates_labels.py <sens_long.csv> <dilirank_matched.csv>
"""
import sys, pathlib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REF = pathlib.Path(__file__).resolve().parent.parent / "reference"
DROP = ["Cyclosporin A", "Tannic acid"]          # removed during curation
SENS_LONG, DILIRANK = sys.argv[1], sys.argv[2]

# DILIrank's four classes -> binary. Kept as one dict so the rule is visible and
# changeable: Ambiguous deliberately yields NO label rather than a 0, and a
# compound absent from DILIrank yields no label either (unassessed != safe).
BINARIZE = {"vmost-dili-concern": 1, "vless-dili-concern": 1,
            "vno-dili-concern": 0, "ambiguous-dili-concern": None}


def ikey(smi):
    if not smi or str(smi) in ("", "nan"):
        return ""
    m = Chem.MolFromSmiles(str(smi))
    if m is None:
        return ""
    try:
        return Chem.MolToInchiKey(m)
    except Exception:
        return ""


def b1(k):
    """InChIKey block 1 = the connectivity layer. It ignores stereochemistry and
    protonation but NOT extra covalent components, so a salt and its free base
    have different block 1s."""
    return k.split("-")[0] if k else ""


def norm(s):
    return "".join(c for c in str(s).lower() if c.isalnum())


# ---------------------------------------------------------------- DILI --------
cmp_ = pd.read_csv(REF / "tggates_compounds.csv").fillna("")
ov = pd.read_csv(REF / "tggates_lincs_overlap.csv").fillna("")
dr = pd.read_csv(DILIRANK).fillna("")
dr["ik"] = dr.inchikey.astype(str).str.strip()
dr["b1"] = dr.ik.map(b1)

by_full, by_b1, by_name = {}, {}, {}
for _, r in dr.iterrows():
    if r.ik:
        by_full.setdefault(r.ik, []).append(r)
        by_b1.setdefault(r.b1, []).append(r)
    by_name.setdefault(norm(r.compound_name), []).append(r)
    if r.pubchem_title:
        by_name.setdefault(norm(r.pubchem_title), []).append(r)

strat = dict(zip(ov.drugid, ov.stratum))
rows = []
for _, r in cmp_.iterrows():
    key = str(r.inchikey).strip()
    pkey = ikey(r.smiles_parent) if r.smiles_parent else ""
    hits, method, conf = [], "", ""
    if key and key in by_full:
        hits, method, conf = by_full[key], "inchikey_full", "high"
    elif key and b1(key) in by_b1:
        hits, method, conf = by_b1[b1(key)], "inchikey_block1", "high"
    elif pkey and b1(pkey) in by_b1:
        hits, method, conf = by_b1[b1(pkey)], "inchikey_block1_parent", "high"
    else:
        for nm in (r.drugid, r.dataset_drugid, r.resolved_name):
            if nm and norm(nm) in by_name:
                hits, method, conf = by_name[norm(nm)], "name_only", "low"
                break

    crosscheck = ""
    if hits and method != "name_only":
        ours = {norm(x) for x in (r.drugid, r.dataset_drugid, r.resolved_name) if x}
        agree = any(
            len(norm(h.compound_name)) >= 5 and
            any(norm(h.compound_name) == a or norm(h.compound_name) in a
                or a in norm(h.compound_name)
                for a in ours if len(a) >= 5)
            for h in hits)
        crosscheck = "agree" if agree else "differ"

    flags = []
    if not hits:
        cls = binv = sev = sec = lt = dn = ""
        flags.append("absent from DILIrank - UNASSESSED, not No-DILI-concern")
    else:
        h = hits[0]
        cls = str(h.dili_concern).lower().strip()
        b = BINARIZE.get(cls)
        binv = "" if b is None else int(b)
        sev, sec, lt, dn = h.severity_class, h.label_section, h.ltkbid, h.compound_name
        if cls == "ambiguous-dili-concern":
            flags.append("Ambiguous-DILI-concern - no binary label assigned")
        if method == "name_only":
            flags.append(f"matched to '{dn}' by name only, no structural agreement - verify")
        if crosscheck == "differ":
            flags.append(f"structure matches DILIrank '{dn}' but names differ - verify")
        if method == "inchikey_block1":
            flags.append("connectivity (block 1) match only - stereochemistry unconfirmed")
        if len(hits) > 1:
            names = sorted({x.compound_name for x in hits})
            flags.append(f"{len(hits)} DILIrank entries share this key: " + ", ".join(names))
            if len({str(x.dili_concern).lower() for x in hits}) > 1:
                flags.append("those entries DISAGREE on DILI class")

    rows.append(dict(
        drugid=r.drugid, stratum=strat.get(r.drugid, ""),
        inchikey=key, inchikey_block1=b1(key),
        dili_class=cls, dili_binary=binv,
        dili_severity_class=sev, dili_label_section=sec,
        dilirank_ltkbid=lt, dilirank_name=dn,
        dili_match_method=method, dili_match_confidence=conf,
        dili_name_crosscheck=crosscheck,
        dili_flag=int(bool(flags)), dili_flag_reason="; ".join(flags)))

lab = pd.DataFrame(rows)

# A near-miss worth a human eye: DILIrank carries "Tetracycline phosphate
# complex" (vLess) but with no SMILES at all, so it is unreachable structurally.
# Recorded as a note; deliberately NOT labelled.
m = lab.drugid == "Tetracycline"
if m.any() and not lab.loc[m, "dili_match_method"].iloc[0]:
    lab.loc[m, "dili_flag_reason"] += ("; near-miss: DILIrank has 'Tetracycline phosphate "
                                       "complex' [vLess-DILI-concern] but with no structure, "
                                       "so it cannot be matched - left unlabelled for review")

# ----------------------------------------------------------- viability --------
s = pd.read_csv(SENS_LONG, dtype={"barcode": str}).fillna({"barcode": ""})
s["barcode"] = s.barcode.str.strip()
s = s[~s.drugid.isin(DROP)]
# Rows with no barcode are dose arms that were never run (the source leaves the
# cell empty); they correspond to no array and are dropped from the per-array
# table rather than carried as phantom rows.
per = s[s.barcode != ""].copy()
per["viability_missing"] = per.viability.isna().astype(int)
per = per.rename(columns={"dose_arm": "dose_level", "dose_raw": "dose_sens_raw"})
per["celfilename"] = "00" + per.barcode + ".CEL"
per = per[["barcode", "celfilename", "drugid", "dose_level", "duration_h", "replicate",
           "dose_sens_raw", "viability", "viability_missing", "sens_rowname"]]
per = per.sort_values(["drugid", "duration_h", "replicate", "dose_level"])

# per-compound summaries, over measured values only
g = per[per.viability.notna()]
summ = g.groupby("drugid").viability.agg(
    viability_n="size", viability_min="min", viability_median="median",
    viability_max="max").round(3)
hi = g[g.dose_level == "High"].groupby("drugid").viability.median().round(3)
summ["viability_high_dose_median"] = hi
lab = lab.merge(summ.reset_index(), on="drugid", how="left")

lab.to_csv(REF / "tggates_labels.csv", index=False)
per.to_csv(REF / "tggates_viability.csv", index=False)

# ------------------------------------------------------------- report --------
print(f"compounds: {len(lab)}    arrays with a viability row: {len(per)}")
print(f"arrays whose viability is NA in the source: {int(per.viability_missing.sum())}")
if per.viability_missing.sum():
    print(per[per.viability_missing == 1][
        ["barcode", "drugid", "dose_level", "duration_h", "replicate"]].to_string(index=False))
print(f"viability range (unclipped): {g.viability.min()} .. {g.viability.max()}")

print("\n=== DILIrank class over all 144 ===")
print(lab.dili_class.replace("", "(absent from DILIrank)").value_counts().to_string())
print("\n=== binary label ===")
print(lab.dili_binary.replace("", "(no label)").value_counts().to_string())
for st in ("E1", "E2"):
    sub = lab[lab.stratum == st]
    print(f"\n=== {st}  (n={len(sub)}) ===")
    print(sub.dili_class.replace("", "(absent from DILIrank)").value_counts().to_string())
    print("  binary:", sub.dili_binary.replace("", "(no label)").value_counts().to_dict())
print(f"\nflagged compounds: {int(lab.dili_flag.sum())}")
