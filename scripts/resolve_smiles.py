"""Resolve TG-GATEs compound names to structures.

name -> PubChem CID -> SMILES / InChIKey / formula / MW, with a ChEMBL
fallback. Desalts via RDKit SaltRemover and records both as-supplied and
parent forms. Flags anything needing human judgement.

Only public compound names are sent to PubChem/ChEMBL.

Generates reference/tggates_compounds.csv.

  python scripts/resolve_smiles.py <compound_list.csv> <out.csv> <cache.json>

The input is the compound list dumped from the ToxicoSet's @treatment /
@curation$drug (columns: drugid, dataset_drugid, drugid_abbr, drugid_no).
The cache file makes re-runs free and keeps PubChem from being re-hit.

NOTE: every read here is a plain pd.read_csv. Never pass comment="#" to a file
holding SMILES -- '#' is a triple bond, and it silently truncates the field.
Terbinafine becomes CC(C)(C)C (neopentane) and still parses as a valid
molecule, so the corruption does not raise.
"""
import json, os, sys, time, urllib.parse, urllib.request, urllib.error
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.SaltRemover import SaltRemover

RDLogger.DisableLog("rdApp.*")

IN, OUT, CACHE = sys.argv[1], sys.argv[2], sys.argv[3]
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
UA = {"User-Agent": "compound-resolver/1.0", "Accept": "application/json"}
PROPS = "Title,SMILES,InChIKey,MolecularFormula,MolecularWeight"

cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
_last = [0.0]


def get(url, pause=0.21):
    """Rate-limited GET (<=5 req/s for PubChem). Returns parsed JSON or None."""
    if url in cache:
        return cache[url]
    wait = pause - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    out = None
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30) as r:
                out = json.load(r)
            break
        except urllib.error.HTTPError as e:
            if e.code in (404, 400):
                out = None
                break
            time.sleep(1.5 * (attempt + 1))
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    _last[0] = time.time()
    cache[url] = out
    return out


def pubchem_by_name(name):
    q = urllib.parse.quote(name, safe="")
    j = get(f"{PUBCHEM}/compound/name/{q}/cids/JSON")
    if not j:
        return None
    cids = j.get("IdentifierList", {}).get("CID", [])
    if not cids:
        return None
    cid = cids[0]
    p = get(f"{PUBCHEM}/compound/cid/{cid}/property/{PROPS}/JSON")
    if not p:
        return None
    rec = p.get("PropertyTable", {}).get("Properties", [{}])[0]
    if not rec.get("SMILES"):
        return None
    return {"cid": str(cid), "title": rec.get("Title", ""), "smiles": rec["SMILES"],
            "inchikey": rec.get("InChIKey", ""), "formula": rec.get("MolecularFormula", ""),
            "mw": rec.get("MolecularWeight", ""), "source": "pubchem_name"}


def chembl_by_name(name):
    q = urllib.parse.quote(name, safe="")
    j = get(f"{CHEMBL}/molecule/search?q={q}&format=json&limit=1", pause=0.35)
    if not j:
        return None
    mols = j.get("molecules", [])
    if not mols:
        return None
    m = mols[0]
    st = m.get("molecule_structures") or {}
    smi = st.get("canonical_smiles")
    if not smi:
        return None
    props = m.get("molecule_properties") or {}
    return {"cid": "", "title": m.get("pref_name") or "", "smiles": smi,
            "inchikey": st.get("standard_inchi_key", ""),
            "formula": props.get("full_molformula", ""),
            "mw": props.get("full_mwt", ""), "source": "chembl_name",
            "chembl_id": m.get("molecule_chembl_id", "")}


ORGANIC = {"C"}
remover = SaltRemover()


def desalt(smiles):
    """Return (parent_smiles, mw_as_supplied, mw_parent, n_organic_fragments)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return "", "", "", 0
    mw_supplied = round(Descriptors.MolWt(mol), 2)
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    organic = [f for f in frags
               if any(a.GetSymbol() == "C" for a in f.GetAtoms()) and f.GetNumHeavyAtoms() > 2]
    if len(frags) == 1:
        return "", mw_supplied, "", 1
    stripped = remover.StripMol(mol, dontRemoveEverything=True)
    cand = stripped if stripped.GetNumAtoms() else mol
    cfrags = Chem.GetMolFrags(cand, asMols=True, sanitizeFrags=False)
    parent = max(cfrags, key=lambda m: m.GetNumHeavyAtoms())
    return (Chem.MolToSmiles(parent), mw_supplied, round(Descriptors.MolWt(parent), 2), len(organic))


def norm(s):
    return "".join(ch for ch in str(s).lower() if ch.isalnum())


BIOLOGIC_HINT = ("lps", "tnf", "lipopolysaccharide", "interferon", "insulin", "antibody")

df = pd.read_csv(IN).fillna("")
rows = []
for i, r in df.iterrows():
    names = [n for n in (r.drugid, r.dataset_drugid) if n]
    hit, used = None, ""
    for n in names:
        hit = pubchem_by_name(n)
        if hit:
            used = n
            break
    if hit is None:
        for n in names:
            hit = chembl_by_name(n)
            if hit:
                used = n
                break

    flags, reasons = 0, []
    smiles = parent = inchikey = cid = formula = source = ""
    mw_s = mw_p = ""

    if hit is None:
        flags = 1
        reasons.append("unresolved: no PubChem or ChEMBL match")
        if any(h in norm(r.drugid) for h in BIOLOGIC_HINT):
            reasons.append("likely biologic / non-small-molecule")
    else:
        cid, smiles, inchikey = hit["cid"], hit["smiles"], hit["inchikey"]
        formula, source = hit["formula"], hit["source"]
        parent, mw_s, mw_p, n_org = desalt(smiles)
        if parent:
            flags = 1
            reasons.append(f"salt/multi-component: parent recorded separately "
                           f"(as-supplied MW {mw_s}, parent MW {mw_p})")
        if n_org >= 2:
            reasons.append(f"mixture: {n_org} distinct organic components")
            flags = 1
        t, d, c = norm(hit["title"]), norm(r.dataset_drugid), norm(r.drugid)
        # the CURATED label must match the structure's primary name; matching
        # only the raw dataset name is not enough (that is how brand names such
        # as Pepcid/Xolegel slip through).
        if t and t != c and c not in t and t not in c:
            flags = 1
            reasons.append(f"curated name '{r.drugid}' does not match resolved structure "
                           f"name '{hit['title']}' - verify identity (brand name, "
                           f"synonym or stereoisomer)")
        if hit["source"] == "chembl_name":
            flags = 1
            reasons.append("resolved via ChEMBL fallback, no PubChem CID - lower confidence")
        try:
            if float(hit["mw"]) > 1200:
                flags = 1
                reasons.append(f"high MW ({hit['mw']}) - check if small molecule")
        except (TypeError, ValueError):
            pass

    if "+" in str(r.drugid) or "%" in str(r.drugid):
        flags = 1
        reasons.append("formulated mixture in the source name")

    rows.append({
        "drugid": r.drugid, "dataset_drugid": r.dataset_drugid,
        "drugid_abbr": r.drugid_abbr, "drugid_no": r.drugid_no,
        "resolved_name": hit["title"] if hit else "",
        "pubchem_cid": cid, "smiles_isomeric": smiles, "smiles_parent": parent,
        "inchikey": inchikey, "molecular_formula": formula,
        "mw_as_supplied": mw_s, "mw_parent": mw_p,
        "source": source, "query_used": used,
        "review_needed": flags, "review_reason": "; ".join(reasons),
    })
    if (i + 1) % 25 == 0:
        print(f"  ...{i+1}/{len(df)}", flush=True)
        json.dump(cache, open(CACHE, "w"))

json.dump(cache, open(CACHE, "w"))
out = pd.DataFrame(rows)
out.to_csv(OUT, index=False)

res = out[out.smiles_isomeric != ""]
clean = res[res.review_needed == 0]
flagged = res[res.review_needed == 1]
unres = out[out.smiles_isomeric == ""]
print(f"\n{'='*70}")
print(f"  resolved cleanly   : {len(clean)}")
print(f"  resolved + flagged : {len(flagged)}")
print(f"  unresolved         : {len(unres)}")
print(f"  TOTAL              : {len(out)}")
print(f"{'='*70}")
print("\nsource breakdown:")
print(out[out.source != ""].source.value_counts().to_string())
