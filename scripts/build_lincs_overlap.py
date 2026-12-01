"""Match the 144 curated TG-GATEs compounds against the LINCS perturbagen set.

LINCS supplies canonical_smiles, so InChIKeys are recomputed with RDKit rather
than resolved by name; LINCS's own inchi_key is kept only as a cross-check.

Generates reference/tggates_lincs_overlap.csv.

  python scripts/build_lincs_overlap.py <lincs_meta_dir> <tggates_compounds.csv> <out.csv>

<lincs_meta_dir> holds GSE92742_pert_info.txt.gz and GSE70138_pert_info.txt.gz
from GEO. This is a GEO-wide SUPERSET of what the checkpoint actually saw: it
answers "is this compound anywhere in LINCS", not "was it in the training
file". Re-match against Zenodo's Lincs_L1000.h5ad obs to make E1 exact; the E2
calls are unaffected, since absence from all of LINCS implies absence from the
training subset.

Matching is on InChIKey block 1 (the connectivity layer). Block 1 ignores
stereochemistry and protonation but NOT extra components, so a hydrochloride
has a different block 1 from its parent. Salts are therefore matched on the
parent's block 1 as well, and which one hit is recorded.
"""
import gzip, sys
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
LINCS_DIR, TG, OUT = sys.argv[1], sys.argv[2], sys.argv[3]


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
    return "".join(ch for ch in str(s).lower() if ch.isalnum())


# ---- LINCS universe -------------------------------------------------------
frames = []
for f, src in [("GSE92742_pert_info.txt.gz", "GSE92742"),
               ("GSE70138_pert_info.txt.gz", "GSE70138")]:
    d = pd.read_csv(f"{LINCS_DIR}/{f}", sep="\t", compression="gzip", dtype=str).fillna("")
    d["series"] = src
    frames.append(d)
L = pd.concat(frames, ignore_index=True)
print(f"LINCS pert_info rows (both series): {len(L):,}")
print(L.pert_type.value_counts().head(6).to_string())

cp = L[(L.pert_type == "trt_cp") & (~L.canonical_smiles.isin(["", "-666"]))].copy()
print(f"\ncompound perturbagens (trt_cp) with SMILES: {len(cp):,}")
print(f"  unique pert_id: {cp.pert_id.nunique():,}   unique pert_iname: {cp.pert_iname.nunique():,}")

cp["rdkit_inchikey"] = [ikey(s) for s in cp.canonical_smiles]
ok = cp[cp.rdkit_inchikey != ""].copy()
print(f"  RDKit parsed: {len(ok):,} / {len(cp):,}")

# cross-check RDKit vs LINCS-supplied inchi_key
has = ok[~ok.inchi_key.isin(["", "-666"])]
agree = (has.rdkit_inchikey == has.inchi_key).sum()
ab = (has.rdkit_inchikey.str.split("-").str[0] == has.inchi_key.str.split("-").str[0]).sum()
print(f"  RDKit key == LINCS key      : {agree:,} / {len(has):,} ({agree/len(has)*100:.1f}%)")
print(f"  block1 agrees               : {ab:,} / {len(has):,} ({ab/len(has)*100:.1f}%)")

ok["b1"] = ok.rdkit_inchikey.str.split("-").str[0]
by_b1, by_full, by_name = {}, {}, {}
for _, r in ok.iterrows():
    by_b1.setdefault(r.b1, []).append(r)
    by_full.setdefault(r.rdkit_inchikey, []).append(r)
    by_name.setdefault(norm(r.pert_iname), []).append(r)
print(f"  distinct block1 in LINCS    : {len(by_b1):,}")

# ---- TG-GATEs side --------------------------------------------------------
t = pd.read_csv(TG).fillna("")
print(f"\nTG-GATEs compounds: {len(t)}   with InChIKey: {(t.inchikey != '').sum()}")

rows = []
for _, r in t.iterrows():
    key = r.inchikey
    kb1 = b1(key)
    pkey = ikey(r.smiles_parent) if r.smiles_parent else ""
    pb1 = b1(pkey)

    full_hit = by_full.get(key, [])
    b1_hit = by_b1.get(kb1, [])
    pb1_hit = by_b1.get(pb1, []) if pb1 and pb1 != kb1 else []
    nm_hit = (by_name.get(norm(r.drugid), []) or by_name.get(norm(r.dataset_drugid), [])
              or by_name.get(norm(r.resolved_name), []))

    def name_agrees(cands):
        """Containment-based name check, so 'Doxepin Hydrochloride' agrees with
        LINCS 'doxepin'. Requires >=5 chars to avoid spurious substring hits."""
        ours = {norm(x) for x in (r.drugid, r.dataset_drugid, r.resolved_name) if x}
        for h in cands:
            ln = norm(h.pert_iname)
            if len(ln) < 5:
                continue
            for a in ours:
                if ln == a or (len(a) >= 5 and (ln in a or a in ln)):
                    return True
        return False

    if full_hit:
        method, conf, hits = "inchikey_full", "high", full_hit
    elif b1_hit:
        method, conf, hits = "inchikey_block1", "high", b1_hit
    elif pb1_hit:
        method, conf, hits = "inchikey_block1_parent", "high", pb1_hit
    elif nm_hit:
        method, conf, hits = "name_only", "low", nm_hit
    else:
        method, conf, hits = "", "", []

    struct_match = bool(full_hit or b1_hit or pb1_hit)
    name_match = bool(nm_hit) or name_agrees(full_hit or b1_hit or pb1_hit)
    disagree, why = 0, []
    if struct_match and not name_match:
        disagree = 1
        why.append(f"structure matches LINCS {hits[0].pert_iname} but names differ")
    if name_match and not struct_match:
        disagree = 1
        why.append(f"name matches LINCS {nm_hit[0].pert_iname} but no structure match "
                   f"- verify one of the two structures")
    if full_hit and b1_hit and len(by_b1.get(kb1, [])) > len(full_hit):
        why.append(f"block1 maps to {len(by_b1[kb1])} LINCS entries (salt/stereo variants)")

    # Stratum. A full-InChIKey hit is definitive. A block1-only hit with no
    # corroborating name may be a stereoisomer/epimer (block1 ignores stereo),
    # so it is held for review rather than called E1.
    if full_hit:
        stratum, conf, sreason = "E1", "high", "exact full InChIKey match"
    elif (b1_hit or pb1_hit) and name_match:
        stratum, conf, sreason = "E1", "high", "InChIKey block1 match corroborated by name"
    elif b1_hit or pb1_hit:
        stratum, conf = "review_required", "low"
        sreason = (f"block1 matches LINCS '{hits[0].pert_iname}' but names differ - "
                   f"block1 ignores stereochemistry, so this may be a different "
                   f"stereoisomer/epimer")
    elif nm_hit:
        stratum, conf = "review_required", "low"
        sreason = (f"name matches LINCS '{nm_hit[0].pert_iname}' but connectivity differs - "
                   f"likely a tautomer/ester/alternate registration, not necessarily absent")
    else:
        stratum, conf, sreason = "E2", "high", "no structure or name match in LINCS"

    rows.append(dict(
        drugid=r.drugid, dataset_drugid=r.dataset_drugid,
        inchikey=key, inchikey_block1=kb1,
        inchikey_parent_block1=pb1,
        in_lincs=bool(hits),
        lincs_identifier=hits[0].pert_id if hits else "",
        lincs_pert_iname=hits[0].pert_iname if hits else "",
        lincs_n_entries=len(hits),
        lincs_series=",".join(sorted({h.series for h in hits})) if hits else "",
        match_method=method, match_confidence=conf,
        structure_match=int(struct_match), name_match=int(name_match),
        methods_disagree=disagree, disagree_reason="; ".join(why),
        stratum=stratum, stratum_reason=sreason,
    ))

o = pd.DataFrame(rows)
o.to_csv(OUT, index=False)
o["in_lincs"] = o.stratum == "E1"
print(f"\n{'='*66}")
print(o.stratum.value_counts().to_string())
print(f"{'='*66}")
print("\nmatch_method:")
print(o[o.in_lincs].match_method.value_counts().to_string())
print("\nfull-InChIKey vs block1 (where structure matched):")
print(f"  exact full key    : {int((o.match_method=='inchikey_full').sum())}")
print(f"  block1 only       : {int((o.match_method=='inchikey_block1').sum())}")
print(f"  block1 via parent : {int((o.match_method=='inchikey_block1_parent').sum())}")
print(f"  name only (low)   : {int((o.match_method=='name_only').sum())}")
print(f"\nmethods disagree: {int(o.methods_disagree.sum())}")
if o.methods_disagree.sum():
    for _, r in o[o.methods_disagree == 1].iterrows():
        print(f"  {r.drugid:<30} {r.disagree_reason}")
