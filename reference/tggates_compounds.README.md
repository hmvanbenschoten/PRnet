# TG-GATEs compound structures — provenance

Companion to `tggates_compounds.csv`.

> **Read the CSV with a plain `pd.read_csv()`.** Do **not** pass
> `comment="#"`: four SMILES contain `#` (triple bonds) and would be
> silently truncated — `Terbinafine` becomes `CC(C)(C)C` (neopentane)
> and `Cimetidine` loses its nitrile, both still parsing as valid but
> wrong molecules. This is why the provenance lives here, not in the CSV.

---

 TG-GATEs compound structures for the 146 compounds in the ToxicoSet

 SOURCE OF THE COMPOUND LIST
   benchmark/ToxicoSet_TGGATES_human_CoreGx2.16.rds
   @treatment (146 x 3) joined to @curation$treatment on unique.treatmentid.
   Column names here use the pre-CoreGx-2.x vocabulary (drugid / dataset_drugid)
   as requested; in the updated object these are treatmentid / dataset_treatmentid.
   The ToxicoSet itself was NOT modified.

 RESOLUTION METHOD
   1. PubChem PUG-REST: name -> CID -> SMILES, InChIKey, formula, MW.
      Rate-limited to <=5 requests/sec. All 146 resolved on the curated
      `drugid`; the `dataset_drugid` fallback was never needed.
   2. ChEMBL molecule search as fallback (2 compounds, no PubChem CID).
   NOTE: PubChem renamed the IsomericSMILES property; the value in
   smiles_isomeric is what PUG-REST now returns under the key "SMILES",
   which is the isomeric (stereo-bearing) form.

 DESALTING
   RDKit SaltRemover, then the largest remaining fragment is taken as the
   parent. smiles_parent and mw_parent are populated ONLY where the supplied
   structure has more than one fragment; otherwise blank and the as-supplied
   form is the parent. 4 compounds have a distinct parent.

 COUNTS
   resolved cleanly   : 135
   resolved + flagged : 9
   removed            : 2   (Cyclosporin A, Tannic acid)
   unresolved         : 0
   TOTAL in file      : 144   (from 146 resolved)
   All 146 smiles_isomeric values parse under RDKit; no duplicate InChIKeys.

 review_needed = 1 means a human should confirm before use. Reasons used:
   - curated name does not match the resolved structure's primary name
     (brand names such as Pepcid/Xolegel/Fungizone, synonyms, or an
     unspecified stereoisomer such as Ethionine -> L-Ethionine)
   - salt / multi-component structure (parent recorded separately)
   - mixture of distinct organic components
   - high molecular weight: may not suit a fingerprint-based model
   - resolved only via ChEMBL (no PubChem CID), lower confidence

 NOT PRESENT in this ToxicoSet, though they appear in the wider TG-GATEs
   release: LPS, TNFa, and the "1% cholesterol + 0.25% sodium cholate"
   mixture. No biologic or formulated-mixture rows needed flagging here.

 CAVEAT: name-based resolution is not structure-verified. A correct-looking
   CID can still be the wrong salt, stereoisomer or tautomer for what
   TG-GATEs actually dosed. The flagged rows are the ones most at risk, but
   an unflagged row is not proof of correctness.

 Generated 2026-11-30

---

## Curation applied 2026-11-30

Every change below is itemised in `audit_trail.csv`.

### Removed (2) — user decision
`Cyclosporin A` (cyclic undecapeptide, MW 1202.63, CID 5284373) and
`Tannic acid` (polyphenol, MW 1701.21, CID 16129778) were removed as not
chemically compatible with the modelling search space. Both had been flagged
automatically by the high-MW rule. They remain in `audit_trail.csv` with their
structures so the removal is reversible.

### Modified (1) — user decision
`butylated hydroxyanisole` was resolved by ChEMBL to the commercial 2-/3-tert-butyl
isomer **mixture** (`COc1ccc(O)c(C(C)(C)C)c1.COc1ccc(O)cc1C(C)(C)C`, MW 360.49).
The **3-tert-butyl isomer** was selected: PubChem CID 8456,
InChIKey `MRBKEAMVRSLQPH-UHFFFAOYSA-N`, MW 180.25.

Isomer identity was confirmed rather than assumed: both mixture fragments were
canonicalised with RDKit and matched by InChIKey against PubChem's records for
3-tert-butyl-4-hydroxyanisole (CID 8456) and 2-tert-butyl-4-hydroxyanisole
(CID 6932). Fragment A matched the 3-isomer. `smiles_parent` is now blank
because the structure is single-component.

### Still flagged (9)
Brand-name mappings (Pepcid, Xolegel, Fungizone, Glyburide), remaining salts
(Doxepin / Ethambutol / Fluoxetine hydrochloride, parents recorded), and two
name/source checks (Buthionine sulfoximine, acetamidofluorene).
