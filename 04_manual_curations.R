#!/usr/bin/env Rscript
# =============================================================================
# 04 · MANUAL CURATIONS  (the ONLY non-rule-based step in the pipeline)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
# Applies a short list of expert, site-specific corrections that the rule-based
# classifier (stage 03) cannot derive from the data alone. Everything else
# (taxonomy, the 10-category scheme, contamination, domestic, re-BLAST recovery,
# occurrence check) is rule-based and lives in stage 03.
#
# Two kinds of correction, both read from Data/derived/manual_corrections.tsv:
#   - rename  : relabel a species to the locally correct one (e.g. Papio ursinus
#               -> P. cynocephalus; Chlorocebus aethiops -> C. pygerythrus).
#   - exclude : drop a taxon (species or genus) that the rules accept but an
#               expert knows is absent from the study area / out of habitat.
#
# Input : Data/derived/<marker>_otu_classification.tsv  (per-OTU output of stage 03)
# Output: Data/derived/curated_accepted_taxa.tsv        (final accepted taxon list)
# =============================================================================
suppressMessages({ library(readr); library(dplyr); library(stringr); library(here) })

MARKERS       <- c("12S", "16S")
ACCEPTED_CATS <- c("unambiguous_local", "arbitrated_local", "local_ambiguous_genus",
                   "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing")

# ---- 1. accepted + occurrence-supported OTUs from stage 03 (both markers) ----
# Stage 03 already applied the occurrence filter (kept only taxa in the curated occurrence
# table); we take its occurrence_supported OTUs. (Falls back to the accepted categories if an
# older classification file without that column is present.)
oc <- bind_rows(lapply(MARKERS, function(m)
  read_tsv(here("Data", "derived", paste0(m, "_otu_classification.tsv")),
           col_types = cols(marker = "c", reblast_recovered = "l",
                            is_species_level_assignment = "l", occurrence_supported = "l",
                            .default = "c"))))
oc <- if ("occurrence_supported" %in% names(oc)) {
  # occurrence-validated AND not off-target fish AND not an OTU-level contaminant (stage 03 flags)
  if (!all(c("is_fish","is_contaminant_otu") %in% names(oc))) { oc$is_fish <- FALSE; oc$is_contaminant_otu <- FALSE }
  oc %>% filter(occurrence_supported %in% TRUE, !(is_fish %in% TRUE), !(is_contaminant_otu %in% TRUE), !is.na(final_species))
} else {
  oc %>% filter(assignment_category %in% ACCEPTED_CATS, !is.na(final_species))
}

# ---- 2. expert corrections --------------------------------------------------
corr <- read_tsv(here("Data", "derived", "manual_corrections.tsv"), show_col_types = FALSE)
rename_map <- setNames(corr$new_value[corr$action == "rename"], corr$taxon[corr$action == "rename"])
excl_sp    <- corr$taxon[corr$action == "exclude" & corr$scope == "species"]
excl_gen   <- corr$taxon[corr$action == "exclude" & corr$scope == "genus"]

oc <- oc %>%
  mutate(final_species = ifelse(final_species %in% names(rename_map),
                                rename_map[final_species], final_species),
         genus = str_extract(final_species, "^[^_ ]+")) %>%
  filter(!(final_species %in% excl_sp), !(genus %in% excl_gen))

# ---- 3. curated accepted taxa (one row per taxon, union across markers) ------
# Rank is set by CATEGORY, not the is_species_level flag: the genus-level accepted categories carry
# a nearest-reference species label (e.g. "Anas melleri" for a local Anas) but are genus detections.
GENUS_CATS <- c("local_ambiguous_genus", "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing")
oc <- oc %>%
  mutate(rank  = if_else(assignment_category %in% GENUS_CATS, "genus", "species"),
         taxon = if_else(rank == "genus", genus, final_species))

# Read counts per OTU (for transparent reporting — no reads go silently missing).
reads_per_otu <- bind_rows(lapply(MARKERS, function(m) {
  w <- read_tsv(here("Data", "derived", paste0(m, "_OTU_table_curated.tsv")),
                col_types = cols(marker = "c", sample = "c", .default = "d"))
  o <- setdiff(names(w), c("marker", "sample"))
  tibble(marker = m, query_id = o, reads = as.numeric(colSums(w[o], na.rm = TRUE)))
}))
oc <- oc %>% left_join(reads_per_otu, by = c("marker", "query_id"))

# Fold-for-counting, WITHOUT deleting: a genus-level detection whose genus already has an accepted
# congeneric SPECIES is the same lineage at coarser resolution, so it is REPORTED (with its OTUs and
# reads) but flagged `counted_as_taxon = FALSE` so it does not inflate richness. Everything else counts.
sp_genera <- unique(oc$genus[oc$rank == "species"])
sp_genera <- sp_genera[!is.na(sp_genera)]

curated_taxa <- oc %>%
  group_by(taxon, rank, genus) %>%
  summarise(markers  = paste(sort(unique(marker)), collapse = "+"),
            n_otus   = n(),
            reads    = sum(reads, na.rm = TRUE), .groups = "drop") %>%
  mutate(counted_as_taxon = !(rank == "genus" & genus %in% sp_genera),
         note = if_else(counted_as_taxon, "",
                        "subsumed under a congeneric species (reported, not counted)")) %>%
  arrange(desc(counted_as_taxon), rank, taxon) %>%
  select(taxon, rank, markers, n_otus, reads, counted_as_taxon, note)

write_tsv(curated_taxa, here("Data", "derived", "curated_accepted_taxa.tsv"))
cnt <- curated_taxa[curated_taxa$counted_as_taxon, ]
cat(sprintf("04 manual curations: renamed %d, excluded %d sp + %d gen.\n", length(rename_map), length(excl_sp), length(excl_gen)))
cat(sprintf("  COUNTED taxa (richness): %d (%d species, %d genera)\n",
            nrow(cnt), sum(cnt$rank == "species"), sum(cnt$rank == "genus")))
cat(sprintf("  subsumed genus-level detections (reported, not counted): %d\n",
            sum(!curated_taxa$counted_as_taxon)))
