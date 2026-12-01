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

DILI sources: revalia_external.ltkb.dilirank (4-class, FDA-label derived) and
revalia_external.ltkb.dilist (binary, broader coverage), both joined to
revalia_external.ltkb.dili_compound_matches for structures. See
reference/tggates_labels.README.md for provenance.

Reads only; modifies no ToxicoSet and no existing reference file.

Usage:
  Rscript scripts/dump_tggates_sensitivity.R <toxicoset.rds> <sens_long.csv>
  python scripts/build_tggates_labels.py <sens_long.csv> <dilirank_matched.csv> \
      <dilist_matched.csv>
"""
import sys, pathlib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REF = pathlib.Path(__file__).resolve().parent.parent / "reference"
DROP = ["Cyclosporin A", "Tannic acid"]          # removed during curation
SENS_LONG, DILIRANK, DILIST = sys.argv[1], sys.argv[2], sys.argv[3]

# DILIrank's four classes -> binary. Kept as one dict so the rule is visible and
# changeable: Ambiguous deliberately yields NO label rather than a 0, and a
# compound absent from DILIrank yields no label either (unassessed != safe).
BINARIZE = {"vmost-dili-concern": 1, "vless-dili-concern": 1,
            "vno-dili-concern": 0, "ambiguous-dili-concern": None}

# Precedence for the combined label. DILIrank's verified classes come from
# manual review of FDA label language and are the stronger evidence, so they
# win; DILIst fills the gaps (it is roughly twice as broad and carries far more
# negatives). Ambiguous-DILI-concern is NOT treated as evidence either way, so a
# DILIrank-Ambiguous compound still takes a DILIst call if it has one.
PRECEDENCE = ("dilirank", "dilist")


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


def build_index(df):
    """Index an LTKB table by full InChIKey, block 1, and normalised name."""
    df = df.copy()
    df["ik"] = df.inchikey.astype(str).str.strip()
    df["b1"] = df.ik.map(b1)
    full, blk, name = {}, {}, {}
    for _, r in df.iterrows():
        if r.ik:
            full.setdefault(r.ik, []).append(r)
            blk.setdefault(r.b1, []).append(r)
        name.setdefault(norm(r.compound_name), []).append(r)
        if r.get("pubchem_title", ""):
            name.setdefault(norm(r.pubchem_title), []).append(r)
    return full, blk, name


def match_compound(r, idx, pkey):
    """Structure first, name only as a flagged fallback.
    Returns (hits, method, confidence).

    The name fallback deliberately does NOT consult `dataset_drugid`. That field
    is the raw TG-GATEs label and is not always the right drug: TG-GATEs records
    Trimipramine's dataset_drugid as "imipramine", a different drug, which a
    name lookup would happily resolve to DILIst's imipramine entry. Only the
    curated `drugid` and the structure-derived `resolved_name` are trusted.
    """
    full, blk, name = idx
    key = str(r.inchikey).strip()
    if key and key in full:
        return full[key], "inchikey_full", "high"
    if key and b1(key) in blk:
        return blk[b1(key)], "inchikey_block1", "high"
    if pkey and b1(pkey) in blk:
        return blk[b1(pkey)], "inchikey_block1_parent", "high"
    for nm in (r.drugid, r.resolved_name):
        if nm and norm(nm) in name:
            return name[norm(nm)], "name_only", "low"
    return [], "", ""


def reject(method, crosscheck):
    """A connectivity-only match whose names also disagree is not good enough to
    carry a label. Block 1 ignores stereochemistry, so epimers collide:
    D-Galactosamine and GLUCOSAMINE share a block 1 but are different compounds.
    A full-key or parent match with a differing name (Rifampicin/Rifampin) is a
    synonym and stays."""
    return method == "inchikey_block1" and crosscheck == "differ"


def name_crosscheck(r, hits):
    """'agree' if any hit's name overlaps one of ours, else 'differ'."""
    ours = {norm(x) for x in (r.drugid, r.dataset_drugid, r.resolved_name) if x}
    agree = any(
        len(norm(h.compound_name)) >= 5 and
        any(norm(h.compound_name) == a or norm(h.compound_name) in a
            or a in norm(h.compound_name)
            for a in ours if len(a) >= 5)
        for h in hits)
    return "agree" if agree else "differ"


# ---------------------------------------------------------------- DILI --------
cmp_ = pd.read_csv(REF / "tggates_compounds.csv").fillna("")
ov = pd.read_csv(REF / "tggates_lincs_overlap.csv").fillna("")
dr = pd.read_csv(DILIRANK).fillna("")

ds = pd.read_csv(DILIST).fillna("")
# "Sulfonamides*", "Androgenic steroids*" name a drug CLASS, not a compound.
# They must never match an individual compound.
if "class_label" in ds.columns:
    ds = ds[~ds.class_label.astype(str).str.lower().isin(["true", "1"])]
ds = ds.drop_duplicates(subset=["compound_name"])

dr_idx, ds_idx = build_index(dr), build_index(ds)
strat = dict(zip(ov.drugid, ov.stratum))
rows = []
for _, r in cmp_.iterrows():
    key = str(r.inchikey).strip()
    pkey = ikey(r.smiles_parent) if r.smiles_parent else ""
    hits, method, conf = match_compound(r, dr_idx, pkey)

    crosscheck = name_crosscheck(r, hits) if hits and method != "name_only" else ""
    rejected = ""
    if hits and reject(method, crosscheck):
        rejected = (f"rejected block1-only match to DILIrank '{hits[0].compound_name}' "
                    f"- names differ and block 1 ignores stereochemistry")
        hits, method, conf = [], "", ""

    flags = []
    if rejected:
        flags.append(rejected)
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

    # ---- DILIst: an independent binary call, matched the same way -----------
    s_hits, s_method, s_conf = match_compound(r, ds_idx, pkey)
    s_cross = name_crosscheck(r, s_hits) if s_hits and s_method != "name_only" else ""
    s_rejected = ""
    if s_hits and reject(s_method, s_cross):
        s_rejected = (f"rejected block1-only match to DILIst '{s_hits[0].compound_name}' "
                      f"- names differ and block 1 ignores stereochemistry")
        s_hits, s_method, s_conf = [], "", ""

    s_flags = []
    if s_rejected:
        s_flags.append(s_rejected)
    if not s_hits:
        s_cls = s_name = s_routes = ""
        s_flags.append("absent from DILIst - UNASSESSED, not DILI-negative")
    else:
        sh = s_hits[0]
        s_cls = "" if str(sh.dilist_class) in ("", "nan") else int(float(sh.dilist_class))
        s_name, s_routes = sh.compound_name, sh.routes
        if s_method == "name_only":
            s_flags.append(f"DILIst matched to '{s_name}' by name only - verify")
        if s_cross == "differ":
            s_flags.append(f"DILIst structure matches '{s_name}' but names differ - verify")
        if s_method == "inchikey_block1":
            s_flags.append("DILIst connectivity (block 1) match only - stereochemistry unconfirmed")
        if len(s_hits) > 1:
            s_flags.append(f"{len(s_hits)} DILIst entries share this key: "
                           + ", ".join(sorted({x.compound_name for x in s_hits})))
            if len({str(x.dilist_class) for x in s_hits}) > 1:
                s_flags.append("those entries DISAGREE on DILIst class")

    # ---- combined label, DILIrank first then DILIst -------------------------
    if binv != "":
        comb, src = binv, "dilirank"
    elif s_cls != "":
        comb, src = s_cls, "dilist"
    else:
        comb, src = "", ""
    if binv != "" and s_cls != "" and int(binv) != int(s_cls):
        flags.append(f"DILIrank ({cls}) and DILIst ({s_cls}) DISAGREE - "
                     f"combined label takes DILIrank")

    rows.append(dict(
        drugid=r.drugid, stratum=strat.get(r.drugid, ""),
        inchikey=key, inchikey_block1=b1(key),
        dili_class=cls, dili_binary=binv,
        dilist_class=s_cls, dilist_name=s_name, dilist_routes=s_routes,
        dilist_match_method=s_method, dilist_match_confidence=s_conf,
        dilist_name_crosscheck=s_cross,
        dilist_flag=int(bool(s_flags)), dilist_flag_reason="; ".join(s_flags),
        dili_binary_combined=comb, dili_label_source=src,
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

def tally(s, blank):
    return s.astype(str).replace({"": blank, "nan": blank}).value_counts().to_dict()


print("\n=== DILIrank class over all 144 ===")
print(lab.dili_class.replace("", "(absent from DILIrank)").value_counts().to_string())
print("\n=== DILIst match ===")
print("  method :", tally(lab.dilist_match_method, "(unmatched)"))
print("  class  :", tally(lab.dilist_class, "(absent)"))

print("\n=== label coverage, all 144 ===")
for col, nm in (("dili_binary", "DILIrank only"),
                ("dilist_class", "DILIst only"),
                ("dili_binary_combined", "combined")):
    print(f"  {nm:<14}", tally(lab[col], "(no label)"))
print("  source        :", tally(lab.dili_label_source, "(none)"))

for st in ("E1", "E2"):
    sub = lab[lab.stratum == st]
    print(f"\n=== {st}  (n={len(sub)}) ===")
    print("  DILIrank class:", tally(sub.dili_class, "(absent)"))
    print("  DILIrank bin  :", tally(sub.dili_binary, "(no label)"))
    print("  DILIst        :", tally(sub.dilist_class, "(absent)"))
    print("  COMBINED      :", tally(sub.dili_binary_combined, "(no label)"))
    print("  source        :", tally(sub.dili_label_source, "(none)"))

dis = lab[lab.dili_flag_reason.str.contains("DISAGREE", na=False)]
print(f"\nDILIrank/DILIst disagreements: {len(dis)}")
for _, r in dis.iterrows():
    print(f"  {r.drugid:<32} DILIrank={r.dili_class} ({r.dili_binary})  DILIst={r.dilist_class}")
print(f"\nflagged (DILIrank): {int(lab.dili_flag.sum())}   "
      f"flagged (DILIst): {int(lab.dilist_flag.sum())}")
print(f"still unlabelled by both: {int((lab.dili_binary_combined.astype(str) == '').sum())}")
