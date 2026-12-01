# Benchmark build scripts

Everything that produces a file in `reference/` or `data/`, plus the analyses
behind the write-ups there. Nothing here modifies the ToxicoSet.

Two external inputs are assumed present and are **not** in the repo:

| input | where |
|---|---|
| `ToxicoSet_TGGATES_human_CoreGx2.16.rds` | `benchmark/` (353 MB) |
| `cel_file_attributes.parquet` | Databricks volume `/Volumes/revalia_external/tggates_20120704/raw/parquet/`, fetched with `databricks fs cp` |
| `Lincs_L1000.h5ad` | `benchmark/` (3.6 GB, Zenodo) — the pretraining corpus |

The DILI build needs an authenticated Databricks CLI. GEO's
`GSE92742_pert_info.txt.gz` and `GSE70138_pert_info.txt.gz` are needed only by
the superseded `build_lincs_overlap.py`.

## Order

The R dumps come first; the Python builds read their CSVs. Several steps hit
public APIs (PubChem, HGNC) and are rate-limited by design.

```
# 0. dumps out of the ToxicoSet
Rscript scripts/dump_tggates_rowdata.R      <rds> rowdata.csv
Rscript scripts/dump_tggates_coldata.R      <rds> coldata.csv
Rscript scripts/dump_tggates_sensitivity.R  <rds> sens_long.csv
Rscript scripts/dump_tggates_profiles.R     <rds> sens_profiles.csv

# 1. gene space  -> reference/l1000_landmark_genes.csv
python scripts/build_gene_reference.py rowdata.csv

# 2. chemistry   -> reference/tggates_compounds.csv      (slow: PubChem)
python scripts/resolve_smiles.py compound_list.csv reference/tggates_compounds.csv cache.json

# 3. doses       -> reference/tggates_doses.csv
python scripts/build_tggates_doses.py coldata.csv cel_file_attributes.parquet

# 4. E1/E2       -> reference/tggates_lincs_overlap.csv
python scripts/build_lincs_overlap_zenodo.py ../benchmark/Lincs_L1000.h5ad
# (build_lincs_overlap.py is the superseded GEO-based fallback; see below)

# 5. expression  -> data/tggates_human_lincs978.h5ad    (gitignored)
python scripts/build_tggates_h5ad.py

# 6. labels      -> reference/tggates_labels.csv, tggates_viability.csv
echo "SELECT ... FROM revalia_external.ltkb.dili_compound_matches WHERE in_dilirank" \
  | python scripts/dbsql.py dilirank_matched.csv
echo "SELECT ... WHERE in_dilist" | python scripts/dbsql.py dilist_matched.csv
python scripts/build_tggates_labels.py sens_long.csv dilirank_matched.csv dilist_matched.csv

# 7. covariates  -> reference/tggates_compound_covariates.csv
python scripts/build_tggates_covariates.py sens_profiles.csv

# 8. analysis only -> reference/tggates_ldh_assessment.md
python scripts/assess_ldh_dna.py coldata.csv
```

Steps 1, 3 and 4 depend on 2 only for molecular weights and InChIKeys, so 2 is
the one to run first if you are rebuilding selectively.

## Reconstructed scripts

`build_gene_reference.py`, `build_tggates_doses.py` and `assess_ldh_dna.py` were
written after the files they generate, from the companion READMEs and the
original working scripts. All three were verified to reproduce the committed
output **byte-identically** before being committed. If you change one, diff its
output against the committed CSV rather than trusting it.

`build_tggates_labels.py` supersedes the original two-step DILIrank match; the
earlier scratch version is not kept.

## Things that will bite you

**Never pass `comment="#"` to `pd.read_csv` on these files.** `#` is a triple
bond in SMILES. It silently truncates the field, and the result often still
parses: `Terbinafine` became `CC(C)(C)C` — neopentane — a valid molecule that is
the wrong one. All reference CSVs are plain, with provenance in sidecar
`*.README.md` files, for exactly this reason.

**Gene order is the contract with the checkpoint.** `position` in
`l1000_landmark_genes.csv` is the column index into PRnet's `X`. Never re-sort.
`build_gene_reference.py` refuses to write if the symbol-list SHA256 changes.

**Use `concentration_um`, never the volume's `dose`.** The volume column is
rounded to whole μM and rounds 34 real doses to zero. PRnet treats `dose == 0`
as a control, so building from it silently reclassifies perturbed arrays.

**Barcodes are strings.** The ToxicoSet's `Low` and `High` columns carry NaNs,
so pandas types them `float64` and a barcode arrives as `"3016011029.0"`, which
matches nothing. `Control` and `Middle` have no NaNs and arrive as `int64` and
match fine — so the failure is partial and looks like a data problem rather than
a dtype one. `build_tggates_h5ad.py` has `_barcode()` for this.

**Normalisation is applied twice on purpose.** See `CLAUDE.md` and
`KNOWN_ISSUES.md` §3 before touching the pipeline's `normalize_total`/`log1p`.

**Use `build_lincs_overlap_zenodo.py`, not `build_lincs_overlap.py`.** The
latter matches against GEO's full perturbagen list, a superset that answers "is
this compound anywhere in LINCS" rather than "was it in the training file". It
over-assigned E1 by one compound (Chlorpropamide). It is kept only because it
needs no 3.6 GB download; the Zenodo script is authoritative.
