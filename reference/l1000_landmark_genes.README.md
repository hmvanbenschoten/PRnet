# L1000 landmark gene list — provenance

Companion to `l1000_landmark_genes.csv`.

> **Read the CSV with a plain `pd.read_csv()`.** Do not pass `comment="#"`.
> No field in this file currently contains `#`, so that flag happens to be
> harmless here today — but it silently truncates any field containing the
> comment character, including inside quoted fields. The companion file
> `tggates_compounds.csv` was bitten by exactly this (four SMILES carry `#`
> as a triple bond; `Terbinafine` truncated to `CC(C)(C)C`, neopentane,
> and still parsed). Both files now keep their provenance out of the data.

---

 L1000 landmark gene list for PRnet (x_dimension = 978)

 ORDERING SOURCE (authoritative, established from PRnet repo contents only):
   Two independent files in the repo give the identical 978 symbols in the
   identical order; this file preserves that order verbatim.
     1. dataset/demo.h5ad  -> adata.var index (978 rows)
     2. dataset/l1000_data_w.csv -> header columns 3..980 (after the unnamed
        index column and the OFFSET column)
   Verified element-wise equal. SHA256 of the newline-joined gene_symbol list:
   db4d0c230c057bba371b929a267ce4ea501a7efb94823079a36ff7b05d0d184b
   Row order is UNCHANGED from the first version of this file.

 UPSTREAM PROVENANCE (from demo.h5ad adata.uns['cydata_pull']):
   FileName : GSE92742-GSE70138_Broad_LINCS_Level3_landmarks.h5ad
   Species  : human     Nvars: 978
   pr_gene_title / pr_is_lm / pr_is_bing are the GEO GSE92742 gene-info
   fields carried through. All 978 rows have pr_is_lm = 1.

 CHECKPOINT AGREEMENT (checkpoint/lincs_best_epoch_all.pt):
   encoder.FC.L0.weight           (128, 1042) = 978 genes + 64 comb_dimension
   decoder.recon_decoder.0.weight (1956, 128) = 978 * 2 (mean + variance)
   The checkpoint fixes the COUNT only; it cannot prove the ORDER. The order
   rests on the two repo files agreeing.

 IDENTIFIER MAPPING (ANNOTATION ONLY - not from the PRnet repo)
   Target: benchmark/ToxicoSet_TGGATES_human_CoreGx2.16.rds, whose rna
   assay has 19,939 Ensembl-keyed features (BrainArray-style custom CDF).
   Two passes:
     1. exact gene_symbol match against ToxicoSet rowData   -> 897 genes
     2. HGNC official rename (prev_symbol) for the remainder -> 28 genes
   TOTAL COVERED: 925 / 978   (53 absent)

   HGNC rule: a mapping was accepted ONLY where the LINCS symbol appears in
   the target gene's HGNC prev_symbol field (an official symbol change),
   each hit re-fetched by hgnc_id to confirm. ALIAS matches were REJECTED:
   an alias often belongs to a DIFFERENT gene (e.g. "MIF" is an alias of
   S100A9, "EBP" of GLB1, "ALDOA" of LINC00632). An earlier mygene.info pass
   using alias scope produced 10 such false positives, which would have put
   the wrong gene's expression at those positions. Do not re-introduce them.

   The 53 genes with in_toxicoset=0 are NOT naming problems: HGNC
   confirms their symbols are current and they have valid Ensembl IDs. They
   are genuinely not represented in the ToxicoSet's custom CDF (ribosomal,
   glycolytic, HLA and paralog-rich families are over-represented there).
   Three of them are renames whose current gene is still absent:
   WRB->GET1, HIST1H2BK->H2BC12, TMEM110->STIMATE.

 CAVEAT: renames were validated at the symbol level via HGNC. They were NOT
   verified against the probe-level identity of the 2017 LINCS measurement.

 COLUMNS
   position              0-indexed; column index into PRnet's X. DO NOT RE-SORT.
   gene_symbol           symbol as shipped by LINCS (authoritative)
   hgnc_current_symbol   current HGNC symbol where it has been renamed; blank
                         if gene_symbol is still the current symbol
   pr_gene_title         gene description from LINCS metadata
   pr_is_lm, pr_is_bing  LINCS landmark / BING flags (both 1 for all rows)
   entrez_id, ensembl_id best available identifiers (ToxicoSet rowData for
                         exact matches, HGNC otherwise); may be blank
   toxicoset_feature_id  rowname in the ToxicoSet rna assay (ENSG....._at);
                         blank if the gene is absent. JOIN ON THIS.
   in_toxicoset          1 if present in the ToxicoSet, else 0
   match_basis           exact_symbol | hgnc_rename | absent_from_toxicoset

 Generated 2026-11-30
