# tggates_compound_covariates.csv

Per-compound covariates for stratifying benchmark splits. 144 rows, built by
`scripts/build_tggates_covariates.py` from `tggates_viability.csv`,
`tggates_labels.csv`, `tggates_compounds.csv` and the ToxicoSet's
`@treatmentResponse$profiles` (dumped by `scripts/dump_tggates_profiles.R`).
Reads only; modifies no ToxicoSet and no existing reference file.

## Cytotoxicity

`viability_min` / `_median` / `_max` / `_n` are over every measured array for
the compound. `viability_high_2h`, `_8h`, `_24h` are the median at High dose
within each duration — cytotoxicity that appears only at 24 h is a different
phenotype from cytotoxicity at 2 h, and a split should not mix them.

### `response_class` does not work as a stratification variable

Binned on `viability_min` as specified (strong < 50, moderate 50–80,
inert > 80):

| | inert | moderate | strong |
|---|---|---|---|
| E1 | 101 | 14 | 0 |
| E2 | 26 | 2 | 1 |

**88% of compounds are in one bin, and three of the six cells are 0 or 1.** This
is not a binning mistake — TG-GATEs' human *in vitro* arm was dosed to be
sublethal so that transcriptional response could be read without killing the
cells. The distribution of `viability_min` says so directly: median **96.5**,
25th percentile 91.4, and only **16 of 144 compounds** ever drop below 80% at
any dose or duration. Just one compound reaches "strong": **Phorone** (E2,
viability_min −6.3).

No absolute threshold fixes this. Moving the cut to 90% still leaves 30 of 144
on one side, and E2 contributes only 4 of them.

### `response_tertile` is the usable alternative

The same quantity cut at its own tertiles (boundaries **94.20** and **98.50**):

| | most_responsive | mid | least_responsive |
|---|---|---|---|
| E1 | 43 | 38 | 34 |
| E2 | 6 | 10 | 13 |

Balanced by construction, every cell ≥ 6. It carries **no absolute
cytotoxicity meaning** — "most_responsive" here can mean viability 94% — so it
is a split variable, not a biological label. Both columns are in the file;
`response_class` is kept because it is interpretable and because the fact that
it collapses is itself a finding.

### `slope` and `auc` are not usable

From `@treatmentResponse$profiles` (`slope_recomputed`, `auc_recomputed`),
aggregated per compound. They are reported for completeness and should not be
used:

- Only **368 of 662** profile rows are non-null. A row is null when its dose
  series is incomplete, and 294 of the 670 source rows are missing their Low
  arm entirely.
- **75 of 144 compounds have no profile at all** (66 E1, 9 E2).
- Of the 69 that do, `slope_median` is **0.0 at the 75th percentile** — the
  median slope is zero for three quarters of them, and `slope_max` is 0 for 42
  compounds.

That follows from the cytotoxicity finding above: with viability flat near 100
across four dose arms, a fitted slope is zero and an AUC is uninformative.

## Chemistry

Fingerprints match PRnet's own settings exactly, from `data/_utils.py`
`Drug_dose_encoder`:

```python
AllChem.GetMorganFingerprintAsBitVect(mol, 2, useFeatures=True, nBits=1024)
```

Radius 2 with `useFeatures=True` is FCFP4. `useChirality` is left at its default
`False`, so stereoisomers collide — the same convention is kept here, so a
cluster means what the model's input means. Computed from `smiles_parent` where
the compound was desalted, otherwise `smiles_isomeric`. All 144 parse.

### Butina cutoff

Clustered on Tanimoto **distance** (1 − similarity). The sweep:

| cutoff | clusters | singletons | largest |
|---|---|---|---|
| 0.40 | 135 | 126 | 2 |
| 0.50 | 121 | 104 | 5 |
| 0.60 | 103 | 80 | 6 |
| **0.65** | **87** | **65** | **13** |
| 0.70 | 62 | 40 | 19 |
| 0.75 | 39 | 20 | 28 |
| 0.80 | 25 | 10 | 57 |

**0.65 was chosen.** The usual FCFP4 default of 0.4 is tuned for dense screening
libraries and is simply wrong here: it returns 135 clusters for 144 compounds,
126 of them singletons, which is no grouping at all. Going the other way, 0.80
collapses 57 of 144 into one cluster and stops separating anything. 0.65 is the
last cutoff before the largest cluster runs away (13 → 19 → 28 → 57) while still
grouping a third of the set.

At 0.65: **87 clusters**, 65 singletons, largest 13, median size 1.

| cluster size | 1 | 2 | 3 | 4 | 5 | 6 | 13 |
|---|---|---|---|---|---|---|---|
| n clusters | 65 | 10 | 4 | 3 | 2 | 2 | 1 |

This is a chemically diverse panel, which is expected of a toxicology reference
set — it is chosen to span mechanisms, not scaffolds.

## Carried through

`stratum` (E1/E2), `dili_binary_combined` and `dili_label_source` from
`tggates_labels.csv`. See `tggates_labels.README.md`.

## Usability as stratification variables — summary

**`response_class`: no.** Three of six `stratum × response_class` cells hold 0
or 1 compound (E1×strong = 0, E2×strong = 1, E2×moderate = 2). Nothing can be
drawn from those. Adding DILI makes it worse: `E2 × moderate × DILI=0` is empty,
`E2 × strong` is a single unlabelled compound.

**`response_tertile`: yes**, as a split variable only. Smallest cell is E2 ×
most_responsive at 6. Crossing it with DILI leaves `E2 × * × DILI=0` holding 0,
0 and 1 — but that is the DILI negative shortage already reported, not a defect
of the tertile.

**`cluster_id`: yes for grouping, no for stratifying.** 87 clusters over 144
compounds cannot balance a split, and 77 of them sit in a single stratum. Its
real use is as a *grouping* constraint — keeping a cluster's members on one side
of a split so an analogue in train does not leak into test. Only 10 clusters
span E1 and E2, so that constraint costs little.

The practical recommendation: stratify on `stratum × response_tertile`, group by
`cluster_id`, and treat DILI balance as a reporting check rather than a
stratification key, since E2 holds a single DILI negative.
