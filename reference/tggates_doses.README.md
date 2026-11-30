# Per-array dose table — provenance

Companion to `tggates_doses.csv`. Read with a plain `pd.read_csv()`.

One row per CEL array in `ToxicoSet_TGGATES_human_CoreGx2.16.rds` (2,382 rows).
The ToxicoSet was not modified.

## Sources and join

- Per-array fields (`celfilename`, `drugid`, `concentration`, `dose_level`,
  `duration`, `exp_id`, `group_id`, `xptype`) from the ToxicoSet rna assay
  `colData`. `drugid` is the CoreGx-2.x `treatmentid` under its older name.
- `dose` and `dose_unit` joined from
  `/Volumes/revalia_external/tggates_20120704/raw/parquet/cel_file_attributes/`
  on CEL barcode (`celfilename` minus the `.CEL` suffix) ↔ `barcode`.
- **2,382 / 2,382 arrays joined cleanly.** No unmatched rows, no duplicate
  barcodes. 223 human in-vitro arrays in the volume are *not* in the
  ToxicoSet; they belong to the 12 compounds it omits (see below).

## Units

**All 2,382 arrays are dosed in μM.** No compound mixes units across its own
arrays. No mass→molar conversion was required, so `mw_as_supplied` from
`tggates_compounds.csv` was not used; `concentration_um` equals
`concentration_raw` and `conversion_method` is `none_already_um` throughout.

The mass units present in the wider volume (ng/mL 128 arrays, μg/mL 63,
μg/kg 32) belong entirely to the 223 excluded arrays — largely biologics
(LPS, TNFα, interferon alpha, interleukin 1β, interleukin 6, hepatocyte
growth factor, TGF-β1) plus aflatoxin B1, phalloidin, propranolol,
rosiglitazone maleate and tunicamycin. The conversion path is implemented in
the generating script should those ever be added.

## `concentration_raw` is authoritative; `dose_volume_parquet` is not

Both are retained. They agree for 2,216 of 2,382 arrays and disagree for 166
across 24 compounds. In every case the volume's `dose` is an integer and the
ToxicoSet's `concentration` is not: the volume column is **rounded to whole
μM**.

For 34 arrays across 6 compounds the rounding reaches zero:

| compound | true μM | arrays | dose levels |
| --- | --- | --- | --- |
| Fungizone | 0.08 | 8 | Low, Middle |
| Rotenone | 0.08 | 8 | Low, Middle |
| Cyclosporin A | 0.24 | 4 | Low |
| Amiodarone | 0.28 | 6 | Low |
| Doxorubicin | 0.40 | 4 | Low |
| Triazolam | 0.40 | 4 | Low |

PRnet treats `dose == 0` as a control (`data/Dataset.py`,
`trainer/_utils.py`). Building a dataset from the volume's `dose` would
silently reclassify these 34 perturbed arrays as controls, taking the control
count from 670 to 704. **Use `concentration_um`.**

## Flags (186 rows)

- 166 `volume_dose_disagrees(...)`, of which 34 note that the volume rounds a
  real dose to 0
- 28 `compound_removed_from_tggates_compounds.csv` — arrays for Cyclosporin A
  (16) and Tannic acid (12), removed from the curated compound set as
  chemically incompatible with the search space. They are kept here so the
  array inventory stays complete; filter them out when assembling a training
  set.

166 + 28 = 194 exceeds the 186 flagged rows because Cyclosporin A's 8
disagreement arrays also carry the removed-compound flag.

No rows are unconverted.
