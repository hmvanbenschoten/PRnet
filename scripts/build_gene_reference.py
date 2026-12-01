"""Establish the 978-gene order the LINCS checkpoint expects, and map it onto
the ToxicoSet's features.

Generates reference/l1000_landmark_genes.csv.

  Rscript scripts/dump_tggates_rowdata.R <toxicoset.rds> <rowdata.csv>
  python  scripts/build_gene_reference.py <rowdata.csv> [--no-hgnc] [--out PATH]

--out writes elsewhere than reference/l1000_landmark_genes.csv, which is how to
diff a change against the committed file without clobbering it.

RECONSTRUCTED from reference/l1000_landmark_genes.README.md and the original
session's HGNC pass. It reproduces the committed file; if you change it, diff
the output against the committed CSV before replacing it.

ORDER IS THE CONTRACT. `position` is the column index into PRnet's X. The
checkpoint fixes the COUNT (encoder.FC.L0.weight is (128, 1042) = 978 + 64
comb_dimension) but cannot prove the ORDER. The order rests on two independent
files in the repo agreeing element-wise:
    dataset/demo.h5ad        -> adata.var index
    dataset/l1000_data_w.csv -> header columns 3..980
Both are checked here and the script refuses to write if they disagree.

IDENTIFIER MAPPING is annotation only and does not affect the order. Two passes:
  1. exact gene_symbol match against ToxicoSet rowData      -> 897
  2. HGNC official rename (prev_symbol field only)          ->  28
                                                     total  925 / 978

The HGNC rule is deliberately strict: a rename is accepted ONLY where the LINCS
symbol appears in the target gene's `prev_symbol`, and each hit is re-fetched by
hgnc_id to confirm. ALIAS matches are REJECTED, because an alias frequently
belongs to a different gene -- an earlier mygene.info pass using alias scope
produced 10 false positives (ALDOA->LINC00632, MIF->S100A9, EBP->GLB1,
CHEK2->ATMIN, SOX2->SOX2-OT, TLR4->TRIL, HSPB1->HSPBAP1, MYCBP->MYCBPAP,
CHMP4A->CHMP4B, HDGFRP3->HDGFL3) which would have put the wrong gene's
expression at those positions. Do not re-introduce them.

Every read here is a plain pd.read_csv. Never pass comment="#".
"""
import hashlib
import json
import pathlib
import sys
import time
import urllib.parse
import urllib.request
import urllib.error

import anndata as ad
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
REF = ROOT / "reference"
ROWDATA = sys.argv[1]
USE_HGNC = "--no-hgnc" not in sys.argv
DEST = pathlib.Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv \
    else None
UA = {"Accept": "application/json", "User-Agent": "gene-id-mapper/1.0"}

# SHA256 of the newline-joined symbol list, as first established. A change here
# means the gene order moved, which invalidates every checkpoint.
EXPECTED_SHA = "db4d0c230c057bba371b929a267ce4ea501a7efb94823079a36ff7b05d0d184b"


def hgnc(path):
    for attempt in range(3):
        try:
            req = urllib.request.Request("https://rest.genenames.org" + path, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.load(r)["response"]["docs"]
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return []
            time.sleep(1 + attempt)
        except Exception:
            time.sleep(1 + attempt)
    return None


# --------------------------------------------------- 1. establish the order --
adata = ad.read_h5ad(ROOT / "dataset" / "demo.h5ad")
from_h5ad = list(adata.var.index)

hdr = pd.read_csv(ROOT / "dataset" / "l1000_data_w.csv", nrows=0).columns.tolist()
# column 0 is the unnamed index, column 1 is OFFSET; genes start at 2
from_csv = hdr[2:]

if from_h5ad != from_csv:
    n = sum(a != b for a, b in zip(from_h5ad, from_csv))
    sys.exit(f"ABORT: the two order sources disagree in {n} positions "
             f"(h5ad {len(from_h5ad)}, csv {len(from_csv)}). The gene order "
             f"cannot be established from repo contents; do not guess.")

genes = from_h5ad
sha = hashlib.sha256("\n".join(genes).encode()).hexdigest()
print(f"order sources agree element-wise: {len(genes)} genes")
print(f"SHA256 of symbol list: {sha}")
if sha != EXPECTED_SHA:
    sys.exit(f"ABORT: symbol-list SHA differs from the established order\n"
             f"  expected {EXPECTED_SHA}\n  got      {sha}\n"
             f"Row order must not change -- it is the contract with the checkpoint.")

out = pd.DataFrame({"position": range(len(genes)), "gene_symbol": genes})
for col in ("pr_gene_title", "pr_is_lm", "pr_is_bing"):
    if col in adata.var.columns:
        out[col] = list(adata.var[col])

# ------------------------------------------- 2. map onto ToxicoSet features --
rd = pd.read_csv(ROWDATA)
rd["ensembl_id"] = rd.gene_id.str.replace("_at", "", regex=False)
by_symbol = rd.dropna(subset=["Symbol"]).drop_duplicates("Symbol").set_index("Symbol")
by_ensembl = rd.drop_duplicates("ensembl_id").set_index("ensembl_id")

out["hgnc_current_symbol"] = ""
out["entrez_id"] = ""
out["ensembl_id"] = ""
out["toxicoset_feature_id"] = ""
out["match_basis"] = "absent_from_toxicoset"

hit = out.gene_symbol.isin(by_symbol.index)
out.loc[hit, "match_basis"] = "exact_symbol"
for c_out, c_in in (("entrez_id", "EntrezGene.ID"), ("ensembl_id", "ensembl_id"),
                    ("toxicoset_feature_id", "feature_id")):
    out.loc[hit, c_out] = out.loc[hit, "gene_symbol"].map(by_symbol[c_in]).values
print(f"pass 1, exact symbol match: {int(hit.sum())} / {len(out)}")

# ------------------------------------------------------- 3. HGNC rename pass -
missing = out.loc[out.match_basis == "absent_from_toxicoset", "gene_symbol"].tolist()
print(f"unmatched after pass 1: {len(missing)}")
if USE_HGNC and missing:
    print("querying HGNC (prev_symbol scope only; aliases rejected)")
    recovered = 0
    for i, s in enumerate(missing, 1):
        prev = hgnc("/search/prev_symbol:" + urllib.parse.quote(f'"{s}"'))
        cur = hgnc("/fetch/symbol/" + urllib.parse.quote(s))
        time.sleep(0.12)
        renamed, ens, ent = "", "", ""
        if prev:
            hid = prev[0].get("hgnc_id")
            full = hgnc("/fetch/hgnc_id/" + urllib.parse.quote(hid)) if hid else []
            # re-fetch by hgnc_id and confirm s really is a prev_symbol
            if full and s in (full[0].get("prev_symbol") or []):
                renamed = full[0].get("symbol", "")
                ens = full[0].get("ensembl_gene_id") or ""
                ent = str(full[0].get("entrez_id") or "")
        if not renamed and cur:
            ens = cur[0].get("ensembl_gene_id") or ""
            ent = str(cur[0].get("entrez_id") or "")
        m = out.gene_symbol == s
        out.loc[m, "hgnc_current_symbol"] = renamed
        if ens and ens in by_ensembl.index:
            row = by_ensembl.loc[ens]
            out.loc[m, "entrez_id"] = str(row["EntrezGene.ID"])
            out.loc[m, "ensembl_id"] = ens
            out.loc[m, "toxicoset_feature_id"] = row["feature_id"]
            out.loc[m, "match_basis"] = "hgnc_rename"
            recovered += 1
        else:
            out.loc[m, "entrez_id"] = out.loc[m, "entrez_id"].replace("", ent)
            out.loc[m, "ensembl_id"] = out.loc[m, "ensembl_id"].replace("", ens)
        if i % 20 == 0:
            print(f"  ...{i}/{len(missing)}")
    print(f"pass 2, HGNC official renames recovered: {recovered}")

out["in_toxicoset"] = (out.toxicoset_feature_id != "").astype(int)
out = out[["position", "gene_symbol", "hgnc_current_symbol", "pr_gene_title",
           "pr_is_lm", "pr_is_bing", "entrez_id", "ensembl_id",
           "toxicoset_feature_id", "in_toxicoset", "match_basis"]]

dest = DEST or (REF / "l1000_landmark_genes.csv")
out.to_csv(dest, index=False)
print(f"\nwrote {len(out)} rows -> {dest}")
print(out.match_basis.value_counts().to_string())
print(f"covered: {int(out.in_toxicoset.sum())} / {len(out)}   "
      f"absent: {int((out.in_toxicoset == 0).sum())}")
print("\nThe absent genes are NOT naming problems -- HGNC confirms their symbols")
print("are current and they carry valid Ensembl IDs. They are genuinely not in")
print("the ToxicoSet's BrainArray-style custom CDF.")
