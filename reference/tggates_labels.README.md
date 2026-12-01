# tggates_labels.csv / tggates_viability.csv

Toxicity targets for the two property heads: binary DILI risk (classification)
and % cell viability (regression).

Built by `scripts/build_tggates_labels.py`, which reads
`scripts/dump_tggates_sensitivity.R`'s output plus a DILIrank export. Neither
script modifies the ToxicoSet or any existing reference file.

## Why two files

The two targets are not at the same grain.

DILI is a property of the **compound** — one label each, 144 rows in
`tggates_labels.csv`.

Viability is measured per **compound x duration x replicate x dose arm**. That
tuple is exactly one array, so viability resolves to a per-array value and lives
in `tggates_viability.csv` (2,354 rows). It is not a compound-level quantity and
cannot be stored as one without discarding the dose-response that makes it
useful as a regression target. `tggates_labels.csv` carries only summaries
(`viability_n`, `viability_min`, `viability_median`, `viability_max`,
`viability_high_dose_median`); train against the per-array file.

## DILI source and version

`revalia_external.ltkb.dilirank` in Databricks (Unity Catalog), owner
`ross.markello@revaliabio.com`, table comment: *"DILIrank: drugs ranked by DILI
concern from FDA labeling... LTKB, FDA National Center for Toxicological
Research. One-time manual import; not updated."*

The upstream release is FDA/NCTR **DILIrank**, from the Liver Toxicity Knowledge
Base. No explicit version string is recorded in the table, so the version is
inferred from its contents:

- 1,336 compounds (`ltkbid` non-null; the table also holds ~98k all-null rows
  from the spreadsheet import, which must be filtered out).
- A `comment` column recording change-since-previous-release: 987 `Unchanged`,
  300 `New`, 49 `Revised`. A change column at all means this is **not** the
  original 2016 release but a later revision of it.
- `ltkbid` values span `LT00003`..`LT03915`.

Treat "DILIrank, revised release, 1,336 compounds, imported to
`revalia_external.ltkb` and not since updated" as the citable provenance. If an
exact upstream version number is needed for publication, it has to come from
whoever performed the import — it is not recoverable from the table.

Structures come from `revalia_external.ltkb.dili_compound_matches`, a
pre-existing resolution of LTKB names to PubChem/ChEMBL (the import had already
done the name-to-structure step this task would otherwise require). 1,228 of the
1,336 DILIrank compounds carry an InChIKey; **108 carry none** and are therefore
unreachable by structure matching.

`revalia_external.ltkb.dilist` (DILI-positive/negative) was not used. DILIrank's
four-class scheme was requested because it keeps the binarisation visible.

## Matching

Structure first, name only as a flagged fallback:

1. Full InChIKey.
2. InChIKey block 1 — the connectivity layer. It ignores stereochemistry and
   protonation but **not** extra covalent components, so a salt and its free
   base have different block 1s.
3. Block 1 of the TG-GATEs parent (desalted) structure.
4. Name, normalised to alphanumerics and lower-cased. Always flagged,
   `match_confidence = low`.

Of the 102 matches, **99 landed at step 1** (`inchikey_full`) and **3 at step 3**
(`inchikey_block1_parent`): Doxepin Hydrochloride, Ethambutol Hydrochloride and
Fluoxetine hydrochloride, where TG-GATEs supplies the salt and the match is made
on the desalted parent's connectivity. All three agree on name as well, and
DILIrank's own entry is the same hydrochloride in each case. **No compound
matched at step 2 and none by name**, so there is no low-confidence match in the
file.

For every structural match the compound name is cross-checked
(`dili_name_crosscheck`: `agree` / `differ`). Two differ and are flagged, both
benign synonym cases: Rifampicin -> `Rifampin`, Nicotinic acid -> `Niacin`.

## Binarisation

One dict in the script, so the rule stays changeable:

| DILIrank class | `dili_binary` |
|---|---|
| vMost-DILI-concern | 1 |
| vLess-DILI-concern | 1 |
| vNo-DILI-concern | 0 |
| Ambiguous-DILI-concern | *(blank)* |
| absent from DILIrank | *(blank)* |

Ambiguous and absent both yield **no label**, not a 0. Absence from DILIrank
means the compound was never assessed — DILIrank is built from FDA drug labels,
so withdrawn drugs, non-US drugs and research chemicals are simply out of scope.
It is not evidence of safety. `dili_class` keeps the original value so the rule
can be changed without rebuilding.

## Known near-miss, deliberately unlabelled

DILIrank holds **Tetracycline phosphate complex** (vLess-DILI-concern) but with
no SMILES, so it cannot be reached structurally; the TG-GATEs compound is plain
Tetracycline. A fragment-level rescan (largest organic fragment on both sides,
which is what would be needed to equate a complex with its free base) found no
candidate for any of the 42 unmatched compounds, this one included, because the
DILIrank row has no structure to fragment. It is recorded in `dili_flag_reason`
and left unlabelled rather than assigned by name.

## Viability

From the ToxicoSet's `@treatmentResponse` (`@sensitivity` pre-`updateObject`).
`$raw` is `670 x 4 x 2` — 670 compound/duration/replicate rows, four dose arms
(`Control`, `doses1`, `doses2`, `doses3`), two layers (`Dose`, `Viability`).
`$info` carries the array barcode for each arm in columns `Control`, `Low`,
`Middle`, `High`, positionally aligned with the `$raw` columns. Melting on that
alignment gives one row per array.

- 670 x 4 = 2,680 slots; 298 have an empty barcode (a dose arm never run) and
  are dropped. After removing Cyclosporin A and Tannic acid: **2,354 rows**.
- The barcode set is **identical** to the 2,354 arrays in
  `data/tggates_human_lincs978.h5ad`, with no duplicates.
- `dose_sens_raw` agrees exactly with `concentration_raw` in
  `tggates_doses.csv` for all 2,354 rows.
- **2,352 arrays have a viability value. 2 do not**: Methimazole, 8 h, High
  dose, both replicates (barcodes 3016061024, 3016061025). The arrays exist and
  the dose is recorded (10,000); only the viability reading is absent upstream.
  Flagged via `viability_missing`, not imputed.
- Values are kept **raw and unclipped**, range **-6.3 .. 244.7**. No
  normalisation is applied. Values above 100 are readings relative to vehicle
  control; values below 0 are assay noise at high toxicity. Clipping to [0, 100]
  is a modelling choice, deliberately not made here.
- `$profiles` (`slope_recomputed`, `auc_recomputed`) was not used — those are
  derived from the same four points and collapse the dose axis.
