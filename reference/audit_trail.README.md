# Audit trail — provenance

Companion to `audit_trail.csv`. Read the CSV with a plain `pd.read_csv()`;
do not pass `comment="#"` (some `old_value`/`new_value` fields hold SMILES,
which can contain `#` as a triple bond).

One row per entity that was **removed, modified, or flagged** while building
`l1000_landmark_genes.csv`, `tggates_compounds.csv` and
`tggates_lincs_overlap.csv`. Nothing here is a
derived statistic — each row records a specific change to a specific entity,
so any filtering decision can be reconstructed or reversed.

## Columns

| column | meaning |
| --- | --- |
| `entity_type` | `gene` or `compound` |
| `identifier` | gene symbol as shipped by LINCS, or curated compound `drugid` |
| `secondary_id` | gene position (0-indexed) or compound abbreviation |
| `action` | see below |
| `field` | column affected, or `(whole row)` for removals |
| `old_value` | value before the change |
| `new_value` | value after the change |
| `reason` | why |
| `method_source` | the database/tool that supports it |
| `decided_by` | `automatic` (rule-based) or `user` (human instruction) |
| `date` | when applied |

## Actions

| action | n | entity | meaning |
| --- | --- | --- | --- |
| `no_tggates_feature` | 53 | gene | symbol is current per HGNC but has no feature in the ToxicoSet's 19,939-feature custom CDF. Not a naming problem — genuinely unmeasured. |
| `identifier_updated` | 28 | gene | LINCS-era symbol superseded; renamed via HGNC `prev_symbol` to map onto the TG-GATEs feature space. Gene order and `position` are unaffected. |
| `flagged_for_review` | 9 | compound | resolved to a structure, but identity needs human confirmation. |
| `modified` | 11 | compound | field-level edits, all to `butylated hydroxyanisole` (one row per changed field). |
| `removed` | 2 | compound | dropped from the compound set; structure retained here so the removal is reversible. |
| `desalted` | 3 | compound | multi-fragment structure; parent recorded alongside the as-supplied form. Nothing was discarded. |
| `stratum_assigned` | 5 | compound | E1/E2 benchmark stratum set by hand where structure and name matching disagreed. 4 to E1, 1 to E2. |

Total 111 rows.

## What is *not* here

Compounds that resolved cleanly and genes that mapped by exact symbol match
are not listed — they are unchanged, and appear only in the two reference CSVs.
