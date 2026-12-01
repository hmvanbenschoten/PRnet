# LDH and DNA as regression targets

Assessment of the per-array `LDH` and `DNA` columns in the ToxicoSet's
`colData`, against the viability target in `reference/tggates_viability.csv`.

Analysis only — no data file was created or modified. Source: `colData` of
`ToxicoSet_TGGATES_human_CoreGx2.16.rds`, joined to `tggates_viability.csv` on
array barcode (`samplename`), 2,354 arrays, 144 compounds.

**Conclusion first: none of the three is a sound primary continuous endpoint.**
Viability and LDH are the same numbers. LDH's apparent dynamic range is one
compound. DNA is the only readout with real distributed signal, and it is
missing for 26 compounds including 12 of the 29 E2 compounds. Details below.

---

## 1. Viability is LDH. Not a transform — the same values

The object's own name is `TGGATES Human LDH`, and the suspicion is correct in
the strongest possible form.

Joining `@treatmentResponse$raw[,,"Viability"]` to `colData$LDH` on barcode, over
all 2,352 arrays where both exist:

```
max |viability - LDH|  =  0.0
rows differing          =  0
Pearson = Spearman      =  1.000000
```

Not a correlation — **bit-for-bit identity**. The same two arrays are missing in
both (Methimazole, 8 h, High, both replicates). Per-compound correlation is
degenerate for the same reason and is not worth tabulating.

**LDH carries no additional dynamic range over viability, because it is
viability.** Anything said below about LDH applies equally to the existing
viability target. They are one endpoint with two names, not two options.

## 2. Distribution and scale

Both are **percent of concurrent vehicle control**, not raw absorbance and not
fold-change. The control rows prove the convention: for both readouts the
control mean is **exactly 100.000**.

| | n | missing | min | median | IQR | max |
|---|---|---|---|---|---|---|
| LDH (= viability) | 2,352 | 2 | −6.3 | 100.3 | 99.7 – 101.6 | 244.7 |
| DNA | 1,992 | 362 | 73.2 | 99.5 | 96.8 – 101.9 | 122.7 |

Control rows only — this is the noise floor:

| | n | mean | median | SD | min | max | 1st–99th pct |
|---|---|---|---|---|---|---|---|
| LDH | 662 | 100.000 | 100.0 | **3.178** | 78.4 | 121.6 | 90.7 – 109.3 |
| DNA | 568 | 100.000 | 100.0 | **2.504** | 91.7 | 108.3 | 94.0 – 106.0 |

Two things follow. The scaling is per-experiment, so a value is only
interpretable against its own controls. And the control spread is **large
relative to the treated spread**: LDH's interquartile range across *all* arrays
is 99.7–101.6, narrower than the SD of its own controls. Most of the LDH column
is baseline noise.

Directionality differs: LDH is released by damaged cells so damage **raises** it
(above 100); DNA content falls with cell loss so damage **lowers** it. Both
directions are handled accordingly throughout.

### Missingness

**LDH**: 2 arrays, Methimazole 8 h High, both replicates. Negligible.

**DNA**: 362 arrays, and the structure is clean — **entirely by compound,
all-or-nothing**:

- 118 compounds have DNA on **every** array.
- 26 compounds have DNA on **none**.
- 0 compounds are partial.
- Within compounds that have DNA, missingness by dose level is 0/568 Control,
  0/288 Low, 0/568 Middle, 0/568 High. Not structured by dose or duration at
  all.

The 26 are exactly the compounds with no 2 h arm. Their stratum split is **14
E1 / 12 E2** — so DNA loses 41% of E2 (12 of 29) against 12% of E1.

(A duration-wise table shows 0% missing at 2 h and ~17–19% at 8/24 h, which
looks like duration structure but is not: only 48 of 144 compounds were run at
2 h at all, and all 48 have complete DNA.)

## 3. Dynamic range, against a threshold the controls justify

A compound's response is the most extreme of its ~18 treated arrays. That is an
**extreme-order statistic**, so it drifts away from 100 under pure noise, and a
fixed "3 × control SD" cut would credit that drift as signal.

The defensible null is to apply **the same extreme statistic to each compound's
own control arrays**, which received no compound, centring each on the mean of
the remaining controls. The 95th percentile of that null is the threshold.

| | null median | null 95th (= threshold) | observed median | responders |
|---|---|---|---|---|
| LDH | 2.53 | **12.11** | 4.30 | **26 / 144 (18%)** |
| DNA | 3.48 | **8.00** | 8.30 | **61 / 118 (52%)** |

The LDH line is the finding: the typical compound's largest LDH excursion
(4.30) is **about a third of what its own control arrays produce by chance**
(12.11). For DNA the typical compound (8.30) sits just above its null (8.00).

By the earlier fixed 3 × SD cut these would have read 35/144 and 68/118 — the
calibrated threshold is stricter for both and changes LDH's picture most.

### LDH's range is one compound

Decomposing total sum of squares by compound:

| | top 1 | top 5 | top 10 | top 20 |
|---|---|---|---|---|
| **LDH** | **34.5%** | 57.0% | 69.3% | 83.0% |
| DNA | 2.7% | 12.5% | 22.5% | 37.9% |

**Methimazole alone is 34.5% of all LDH variance** (its maximum reaches 244.7,
a delta of +144.7 over its own controls; the next largest is Furosemide at
+83.6). The top 20 compounds hold 83% of it.

This matters because a naive variance decomposition flatters LDH. On treated
arrays, replicate noise is 10% of LDH's total variance, implying a **0.90 R²
ceiling** — but that ceiling is almost entirely the few extreme compounds. **A
model that predicts Methimazole's spike and returns ~100 for everything else
would post a high R² while being uninformative for 118 of 144 compounds.**
DNA's equivalent ceiling is far lower (**0.53**) but spread across the panel,
which is the more honest number.

Replicate variance here is the within-group sum of squares over
`n − n_groups` degrees of freedom, grouping by compound × duration × dose
level. Every group has exactly 2 replicates, so dividing the residual sum of
squares by `n − 1` instead — the obvious thing to do, and what an earlier draft
of this file did — understates replicate variance by a factor of 2 and inflates
both ceilings (it gave 0.95 for LDH and 0.77 for DNA). The figures above are
the corrected ones.

## 4. Dose-response

Spearman correlation between dose level (Control < Low < Middle < High) and the
median readout at that level, per compound. With four points, 50% would show a
positive trend by chance.

| | assessable | trend in damage direction | strong (ρ ≥ 0.8) | opposite direction | flat |
|---|---|---|---|---|---|
| LDH | 144 | 86 (60%) | 38 (26%) | 53 (37%) | 5 |
| DNA | 118 | 83 (70%) | 28 (24%) | 35 (30%) | 0 |

LDH at 60% is barely above chance, and 53 compounds trend the *wrong* way —
LDH decreasing as dose rises, which has no toxicological reading and is
consistent with noise. DNA at 70% is better but not strong.

## 5. E1/E2 coverage

Responders by the calibrated threshold:

| | E1 | E2 |
|---|---|---|
| LDH | 22/115 (19%) | 4/29 (14%) |
| DNA | 54/101 (53%) | 7/17 (41%) |

**Responsiveness is not concentrated by stratum the way DILI was.** E1 and E2
respond at broadly similar rates for both readouts, and the E2 shortfall is
modest rather than categorical — unlike the DILI labels, where E2 held a single
negative. The constraint on E2 is *coverage*, not responsiveness: 12 of 29 E2
compounds have no DNA at all, leaving 17, of which 7 respond.

## 6. LDH and DNA are independent — and disagree

| | Pearson | Spearman |
|---|---|---|
| all arrays (n=1,990) | **−0.007** | −0.007 |
| treated arrays only (n=1,422) | −0.008 | −0.032 |
| within compound (median) | −0.049 | IQR −0.357 … 0.278 |

Essentially **zero correlation**. DNA is genuinely independent information, not
a second view of the same damage.

Responder agreement is correspondingly poor (118 compounds with both):

| | DNA responder | DNA not |
|---|---|---|
| **LDH responder** | 11 | 15 |
| **LDH not** | 50 | 42 |

They agree on 53 of 118. Fifty compounds register on DNA but not LDH.

For independence this is almost too clean — a membrane-integrity assay and a
cell-count assay on the same wells should correlate *somewhat* under real
cytotoxicity. Near-exactly zero is more consistent with at least one of them
being dominated by noise, which §3 says LDH is.

## 7. Recommendation

**None of the three is a sound primary continuous endpoint. Do not pick the
least bad one and present it as a cytotoxicity target.**

- **Viability and LDH are not separate options.** They are identical values.
  Replacing viability with LDH changes nothing.
- **LDH/viability should not be the primary endpoint.** 18% of compounds clear
  their own control-derived null; one compound is a third of the variance; 37%
  of compounds trend the wrong way with dose; the interquartile range across all
  arrays is narrower than the SD of the controls. Its high apparent R² ceiling
  is an artifact of a few extreme compounds and will reward a model that learns
  almost nothing.
- **DNA is the only readout with distributed signal** — 52% responders, variance
  spread across the panel, 70% with a dose trend, and uncorrelated with LDH so
  it adds information. But it covers 118 of 144 compounds and **17 of 29 E2**,
  which disqualifies it as the *primary* endpoint for a benchmark whose point is
  E2 generalization. Its effect sizes are also small (§8) and its per-array R²
  ceiling is **0.53**.

## 8. DNA response magnitude, ceiling and cluster spread

Detail on the 118 compounds that have DNA, and the 61 responders among them.

### Magnitude: real but small

Among responders, `delta` is the drop from the compound's own control mean to
its lowest treated array, in percentage points:

| | min | 10th | 25th | median | 75th | 90th | max |
|---|---|---|---|---|---|---|---|
| delta (pp) | 8.2 | 8.8 | 9.8 | **11.3** | 13.8 | 19.8 | 26.8 |
| lowest DNA reached | 73.2 | 80.2 | 86.2 | **88.7** | 90.2 | 91.2 | 91.8 |

The median responder bottoms out at **88.7% of control** — an 11-point drop.
Where the 61 responders' minima land:

| < 80 | 80–85 | 85–90 | 90–95 | > 95 |
|---|---|---|---|---|
| 6 | 5 | 34 | 16 | 0 |

**Only 6 of 61 fall below 80%, and 50 of 61 stay above 85%.** The largest
response in the whole panel is Hydroxyzine at 73.2. So "responder" here means a
detectable 10–15 point deflection, not cytotoxicity — consistent with the
sublethal dosing design, and a much narrower range than the −6.3 to 244.7 that
LDH's handful of outliers spans.

Per-array spread shows the same thing — responder arrays separate from controls,
but the distributions overlap heavily:

| | n | median | IQR | 5th–95th | min |
|---|---|---|---|---|---|
| control arrays | 568 | 100.00 | 98.3 – 101.7 | 95.9 – 104.1 | 91.7 |
| treated, responder compounds | 768 | 97.80 | 94.3 – 101.3 | 88.1 – 107.0 | 73.2 |
| treated, non-responder compounds | 656 | 100.10 | 97.4 – 103.2 | 94.1 – 109.9 | 92.0 |

Responder arrays sit 2.2 points below control at the median. Their IQR still
straddles 100, because a responder compound is only responsive at its top dose
and longest duration — most of its own arrays look like controls.

### Achievable R², given replicate noise

Replicate variance from within-group residuals (compound × duration × dose,
2 replicates each), over `n − n_groups` degrees of freedom:

| subset | n | total var | replicate var | **R² ceiling** |
|---|---|---|---|---|
| all arrays, 118 compounds | 1,992 | 25.05 | 14.41 | **0.425** |
| treated arrays only | 1,424 | 32.30 | 15.17 | **0.530** |
| treated, responder compounds | 768 | 35.65 | 16.51 | 0.537 |
| treated, non-responder compounds | 656 | 23.24 | 13.60 | 0.415 |

**A perfect model cannot exceed R² ≈ 0.53 on treated arrays**, and ≈ 0.43 if
controls are included. Replicate SD is **3.89 pp** (treated arrays, matching the 0.53 ceiling), against a median responder
effect of 11.3 pp — roughly a 3:1 effect-to-noise ratio at the *best* dose of a
*responding* compound, and ~1:1 or worse elsewhere.

Notably the ceiling is barely higher among responders (0.537) than
non-responders (0.415): the extra variance responders carry is partly matched by
extra noise.

Predicting the **replicate-averaged** value instead of individual arrays halves
the noise and lifts the ceiling to **0.78**. If a DNA head is built, averaging
replicates into one target per compound × duration × dose is the single biggest
improvement available, and costs only the ability to score per array.

### Responders stay spread across chemical space

The 118 compounds span **71 of the 87** Butina clusters.

- **46 of 71 clusters contain at least one responder.**
- **29 of the 61 responders are the sole member of their cluster.**
- Most responders per single cluster: **7**; 37 clusters hold exactly one.
- The 5 biggest-contributing clusters hold **26%** of responders.
- Among the 19 multi-member clusters, only 2 are wholly responder and 3 wholly
  non-responder; the rest are mixed, with per-cluster rates scattered from 0.2
  to 0.67 around the 52% overall rate.

**Responsiveness is not concentrated in a few scaffolds.** Unlike DILI, this
variable is distributed across chemical space, so a cluster-grouped split will
not strand the responders on one side. That is the one clearly favourable
property DNA has.

What the data supports:

1. **Treat the transcriptional response as the primary endpoint.** That is what
   TG-GATEs' human in-vitro arm was dosed for — sublethal exposure chosen so
   gene expression could be read without killing the cells. The flat viability
   documented in `tggates_compound_covariates.README.md` is that design working
   as intended, not a defect, and the same design is why no cytotoxicity readout
   here has range.
2. **If a continuous property head is required, use DNA, on the 118 compounds
   that have it, and report it as a secondary endpoint** with its coverage
   stated — including that it omits 12 of 29 E2 compounds. Do not impute the 26.
3. **Keep LDH/viability as a covariate, not a target.** It is still useful for
   flagging the ~26 genuinely cytotoxic compounds, where transcriptional
   response may be confounded by cell death rather than by pharmacology.
4. Methimazole deserves a look before any use of LDH. It is 34.5% of the
   column's variance, reaches 244.7% of control, and is the one compound whose
   LDH is missing at 8 h High — a combination worth confirming against the
   source rather than modelling.
