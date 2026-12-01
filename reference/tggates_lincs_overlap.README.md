# TG-GATEs x LINCS overlap — provenance

Companion to `tggates_lincs_overlap.csv`. Read with a plain `pd.read_csv()`.
One row per compound in `tggates_compounds.csv` (144). No existing reference
file was modified.

## READ THIS FIRST: the repo cannot supply the pretraining compound list

PRnet's `lincs_best_epoch_all.pt` was trained on `Lincs_L1000.h5ad`
(1,665,114 observations per `demo.h5ad`'s `uns['cydata_pull']`). That file is
**not in the repo** and must be downloaded from Zenodo.

What the repo does ship:

| source | compound identifiers | coverage |
| --- | --- | --- |
| `dataset/demo.h5ad` `obs` | `pert_id` (BRD-), `pert_iname`, `canonical_smiles`, `SMILES`, `pert_type` | **354 compounds, 681 rows = 0.04% of the training corpus** |
| `dataset/l1000_data_w.csv` | none — it is a gene x gene inference-weight matrix | n/a |

So the demo is a usable *format* reference but useless as a *membership*
reference. Stratifying on it would label almost every TG-GATEs compound E2.

**This file therefore uses Broad's LINCS perturbagen metadata from GEO**
(`GSE92742_Broad_LINCS_pert_info.txt.gz` and
`GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz`) — the two series named as
`Parents` in `demo.h5ad`'s provenance. After filtering to `pert_type ==
trt_cp` with usable SMILES: **22,146 compound perturbagens, 22,130 parsed by
RDKit, 9,888 distinct InChIKey block1 values**.

### The consequence you must account for

GEO gives the **full LINCS perturbagen universe**, which is a *superset* of
whatever `Lincs_L1000.h5ad` actually retained after PRnet's authors filtered
it. So:

- **E2 is conservative and safe.** A compound absent from all of LINCS cannot
  have been in the training file. These 28 are solid.
- **E1 may be over-assigned.** A compound present in GEO LINCS may still have
  been dropped from `Lincs_L1000.h5ad` by filtering (cell lines, dose, QC).
  It would then be labelled E1 here while actually being unseen.

To make E1 exact, download `Lincs_L1000.h5ad` from Zenodo and re-run the match
against its own `obs` (which carries `pert_id` / `canonical_smiles`, as the
demo subset shows). Everything else in this file stays valid.

## Method

LINCS supplies `canonical_smiles`, so InChIKeys were **recomputed with RDKit**
rather than resolved by name. LINCS's own `inchi_key` was kept only as a
cross-check: RDKit agreed on the full key for 99.5% of entries and on block1
for 99.9%.

Matching is on **InChIKey block 1** (the connectivity layer). Block 1 ignores
stereochemistry and protonation but **not extra covalent components**, so a
hydrochloride has a different block 1 from its parent. Salts were therefore
also matched on the parent's block 1, recorded as `inchikey_block1_parent`.

## Strata

| stratum | n | meaning |
| --- | --- | --- |
| `E1` | 115 | present in LINCS |
| `E2` | 29 | absent from LINCS |

`in_lincs` is `True` exactly when `stratum == "E1"`. No rows remain in
`review_required`: the 5 ambiguous cases were curated on 2026-11-30 (see below),
and `match_confidence` is `curated` on those rows.

E1 breakdown: 104 exact full InChIKey, 7 block1 corroborated by name,
4 user-curated from name-only matches.

Full-InChIKey vs block1, for transparency: 104 matched on the exact full key,
5 on block1 only, 3 on the parent's block1, 4 on name only.

## The 5 review cases — resolved 2026-11-30

**`D-Galactosamine` → curated E2.** Its block1
(`MSWZFWKMSRAUBD`) matches LINCS `glucosamine`, but galactosamine and
glucosamine are C4 epimers: block1 ignores stereochemistry, so they collide.
A name search of LINCS finds `glucosamine` and **no galactosamine entry at
all**. This is a block1 false positive.

**`Acarbose`, `Chlormadinone`, `Meloxicam`, `Tetracycline` → curated E1.**
The name matches a LINCS entry but connectivity differs. Our structures were
checked against PubChem's current canonical records and match exactly
(acarbose CID 9811704, tetracycline CID 54675776, meloxicam CID 54677470), so
these are not our errors — LINCS registered a different representation:
meloxicam as the keto tautomer vs our enol, chlormadinone as the acetate
ester, acarbose and tetracycline as alternate stereo/connectivity forms.
Same compound in substance, different structure record.

## Name-based cross-check

`name_match` and `structure_match` are reported per row, with
`methods_disagree` flagging the 12 compounds where they differ. Most are
benign INN/USAN synonym pairs where the structure match is definitive and
should be trusted: paracetamol/Acetaminophen, indometacin/Indomethacin,
niacin/Nicotinic acid, chlorphenamine/Chlorpheniramine,
nitrofural/Nitrofurazone, and two LINCS entries named only by BRD id
(2-Nitrofluorene, acetamidofluorene).

For `D-Galactosamine` the rejected block1 hit is recorded in `stratum_reason`,
and `lincs_identifier` / `lincs_pert_iname` / `lincs_series` were cleared so a
downstream filter on those columns cannot pick up the false match. All five
decisions are itemised in `audit_trail.csv` with `action = stratum_assigned`
and `decided_by = user`.
