# Known issues

Issues found after the analyses for the manuscript were run. The code and data in this repository are kept exactly as used for the paper; fixes are described here for anyone reusing the pipeline.

## 1. Species-level coverage flags in `refdb_<M>_local_coverage.tsv` are all FALSE

**Files:** `Data/derived/refdb_12S_local_coverage.tsv`, `Data/derived/refdb_16S_local_coverage.tsv` (written by stage 00, read by stage 03).

**What is wrong.** The column `in_refdb` is `FALSE` for all 1,280 species of the Zambian checklist, in both files, and the two files are identical. The true species-level coverage of the reference databases is 45.2 % (12S) and 46.8 % (16S), as reported in Table 2 of the manuscript. The column `genus_in_refdb` is correct.

**Cause.** In `code/00_reference_database.Rmd` (section "Check species-level coverage") the exported table is built from the raw checklist, where names are written with a space (`Equus grevyi`), while the reference-database lookup stores names with an underscore (`Equus_grevyi`). The comparison `species %in% taxonomy_lookup$species` therefore never matches. Genus names are single words, so the genus comparison works. The coverage percentages printed to the console a few lines earlier use the underscored, GBIF-harmonised list and are correct; Table 2 was taken from those.

**Fix** (one line in stage 00): build `coverage_df` from the harmonised list with underscored names, or convert before comparing:

```r
coverage_df <- zambia_species %>%
  mutate(species_key = gsub(" ", "_", species, fixed = TRUE),
         genus = str_extract(species, "^\\S+"),
         in_refdb = species_key %in% taxonomy_lookup$species,
         genus_in_refdb = genus %in% taxonomy_lookup$genus) %>%
  select(-species_key)
```

**Effect on the classification.** Stage 03 uses these files for one rule. An OTU whose best hit is a single species that does not occur in Zambia (`unambiguous_nonlocal`) is re-categorised as `nonlocal_local_congener_missing` and kept as a genus-level local detection if the genus contains a Zambian species that lacks a reference sequence; the idea is that the read may come from an unreferenced local relative. With `in_refdb` always `FALSE`, every Zambian species counts as unreferenced, so the rule fires for any non-local hit whose genus has at least one Zambian member, not only for genera where a local species truly lacks a reference. The error is one-directional: it can move OTUs from the excluded `unambiguous_nonlocal` category into the genus-level `nonlocal_local_congener_missing` category, never the reverse, and it cannot create species-level records.

The maximum exposure is the size of that category in the manuscript (Table 3): 37 12S OTUs, no 16S OTUs, 4.5 % of reads, 18 genus-level taxa out of 137 reported taxa. The actual number of wrongly retained genera is likely lower, because the NCBI-nt re-BLAST step, the occurrence filter (GBIF, eBird, iNaturalist, field observations, literature) and the manual curation stage act on the same OTUs afterwards, but it has not been quantified. Re-running stage 00 with the fix above, then stages 03 to 06, and comparing `Data/derived/12S_otu_classification.tsv` with the archived version is the way to quantify it.

**Status.** Documented, not corrected in the archived run. Any reuse of the pipeline should apply the fix.
