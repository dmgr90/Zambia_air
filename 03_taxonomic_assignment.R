#!/usr/bin/env Rscript
# =============================================================================
# 03 . TAXONOMIC ASSIGNMENT  (rule-based classification of the curated OTUs)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
# WHAT IT DOES  (deterministic; the ONLY hand-curated step is stage 04)
#   curated OTU seqs --> vsearch vs MIDORI2 reference DB --> 10-category rule
#   cascade --> NCBI-nt re-BLAST recovery --> occurrence filter --> fish +
#   negative-control contamination flags --> per-OTU classification.
#
# INPUT  (per marker M in {12S,16S}, all under Data/derived/)
#   <M>_OTU_table_curated.tsv, <M>_OTU_seqs_curated.fa        (from stage 02)
#   refdb_<M>_gbif.udb, refdb_<M>_taxonomy.tsv                (reference DB)
#   refdb_<M>_local_coverage.tsv                              (local-species coverage)
#   zambia_species_list_gbif_harmonized.tsv                  (local checklist)
#   domestic_species_list.tsv                                (domestic/human taxa)
#   occurrence_validated_taxa.tsv                            (curated occurrence table)
#   ncbi_nt_reblast_hits.tsv                                 (re-BLAST cache; regen live if absent)
#   metadata_samples.tsv                                     (negative-control flags)
# TOOL   vsearch  (on $PATH, or set VSEARCH_PATH)
#
# OUTPUT (per marker, Data/derived/)
#   <M>_otu_classification.tsv    per-OTU category + reblast/occurrence/fish/contam flags
#   <M>_occurrence_excluded.tsv   accepted taxa dropped by the occurrence filter
#   <M>_contamination_report.tsv  per-OTU contamination assessment (feeds Table S5)
# =============================================================================
suppressMessages({library(Biostrings); library(readr); library(dplyr); library(tidyr)
                  library(stringr); library(tibble)})

PROJ    <- Sys.getenv("ZAMBIA_AIR_ROOT", unset = here::here())   # project root; override with env var
here    <- function(...) file.path(PROJ, ...)
VSEARCH_PATH <- Sys.getenv("VSEARCH_PATH", unset = Sys.which("vsearch"))
MARKERS <- c("12S", "16S")

is_species_level_label <- function(x)
  !is.na(x) & x != "" & !str_detect(x, " sp\\.$") & !str_detect(x, "\\(unresolved\\)")

safe_col_metric <- function(mat, metric_fn, target_cols) {
  if (nrow(mat) == 0) return(setNames(rep(0, length(target_cols)), target_cols))
  metric_fn(mat)[target_cols]
}

classify <- function(marker) {
  ## ---- load stage-02 curated OTUs + reference data for this marker ----------
  otu_raw <- read_tsv(here("Data","derived",paste0(marker,"_OTU_table_curated.tsv")),
                      col_types = cols(marker="c", sample="c", .default="d"))
  otu_table_curated <- as.matrix(otu_raw[,-(1:2)]); rownames(otu_table_curated) <- otu_raw$sample
  storage.mode(otu_table_curated) <- "integer"
  curated_otu_ids  <- colnames(otu_table_curated)
  swarm_seed_seqs  <- readDNAStringSet(here("Data","derived",paste0(marker,"_OTU_seqs_curated.fa")))
  refdb_taxonomy   <- read_tsv(here("Data","derived",paste0("refdb_",marker,"_taxonomy.tsv")), show_col_types=FALSE)
  local_species    <- str_trim(read_tsv(here("Data","derived","zambia_species_list_gbif_harmonized.tsv"), show_col_types=FALSE)$species)
  refdb_coverage   <- read_tsv(here("Data","derived",paste0("refdb_",marker,"_local_coverage.tsv")), show_col_types=FALSE)
  local_species_missing_from_refdb <- refdb_coverage %>% filter(!in_refdb & genus_in_refdb) %>%
                                      mutate(genus = str_extract(species, "^[^_\\s]+"))
  metadata <- read_tsv(here("Data","derived","metadata_samples.tsv"), show_col_types=FALSE)

  ## ---- reference lists (domestic list, local genera, gender-tolerant matcher) ---
# --- Adaptable reference lists (edit these TSVs, not the code, to reuse the pipeline) ---
# Domestic / human-associated species: an OTU whose best hit ties to one of these is
# conservatively called `domestic` (it cannot be told apart from livestock/commensals).
domestic_taxa <- read_tsv(here("Data", "derived", "domestic_species_list.tsv"),
                          show_col_types = FALSE)$species

# Local checklist: species and the genera derived from them (Zambia terrestrial vertebrates).
local_genera <- unique(str_extract(local_species, "^[^_\\s]+"))
local_genera <- local_genera[!is.na(local_genera) & local_genera != ""]

# Gender-tolerant local-species matcher. NCBI-nt and MIDORI2 sometimes disagree on the Latin
# gender ending of an epithet (e.g. nt "Coracias caudata" vs reference "Coracias caudatus").
# For a *binomial* nt name, normalise the -us/-a/-um ending and map it back to the reference
# species when it matches; bare genus names are never gender-matched (avoids false collapses).
.gender_norm <- function(x) {
  g <- sub("_.*$", "", x); e <- sub("^[^_]+_?", "", x)
  paste0(tolower(g), "_", sub("(us|a|um)$", "", tolower(e)))
}
.local_norm_lookup <- setNames(local_species, .gender_norm(local_species))
canonical_local_species <- function(sp) {
  out   <- ifelse(sp %in% local_species, sp, NA_character_)
  binom <- grepl("^[A-Za-z]+_[A-Za-z]+$", sp) & is.na(out)
  gg    <- .gender_norm(sp)
  hit   <- binom & gg %in% names(.local_norm_lookup)
  out[hit] <- .local_norm_lookup[gg[hit]]
  out
}

  ## ---- curated OTU sequences -> fasta for vsearch ------------------
# Representative sequences of the curated OTUs (from the stage-02 handoff)
curated_otu_ids  <- colnames(otu_table_curated)
curated_otu_seqs <- swarm_seed_seqs[curated_otu_ids]

# Fresh temp dir for intermediate vsearch files (portable; no hardcoded paths)
temp_dir <- file.path(tempdir(), paste0("stage03_", marker))
dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)

curated_fasta_path <- file.path(temp_dir, paste0(marker, "_curated_otus.fa"))
writeXStringSet(curated_otu_seqs, curated_fasta_path, format = "fasta")

refdb_udb_path <- here("Data", "derived", paste0("refdb_", marker, "_gbif.udb"))

  ## ---- vsearch --usearch_global against the MIDORI2 reference DB ---
blast_output_path <- file.path(temp_dir, paste0(marker, "_curated_blast.txt"))

system2(VSEARCH_PATH,
  args = c(
    "--usearch_global", shQuote(curated_fasta_path),
    "--db", shQuote(refdb_udb_path),
    "--id", "0.90",
    "--query_cov", "0.80",
    "--maxaccepts", "0",
    "--maxrejects", "128",
    "--blast6out", shQuote(blast_output_path),
    "--threads", "4"
  ),
  stdout = TRUE, stderr = TRUE
)

if (file.exists(blast_output_path) && file.info(blast_output_path)$size > 0) {
  blast_results <- read.table(
    blast_output_path, sep = "\t", header = FALSE, stringsAsFactors = FALSE,
    col.names = c(
      "query_id", "subject_id", "pct_identity", "alignment_length", "mismatches",
      "gap_opens", "q_start", "q_end", "s_start", "s_end", "evalue", "bit_score"
    )
  )
} else {
  blast_results <- tibble(
    query_id = character(), subject_id = character(), pct_identity = numeric(),
    alignment_length = numeric(), mismatches = numeric(), gap_opens = numeric(),
    q_start = numeric(), q_end = numeric(), s_start = numeric(), s_end = numeric(),
    evalue = numeric(), bit_score = numeric()
  )
}

  ## ---- keep hits >=97% id and >=90% query coverage -----------------
otu_lengths <- width(curated_otu_seqs)
names(otu_lengths) <- names(curated_otu_seqs)

MIN_IDENTITY  <- 97
MIN_QUERY_COV <- 90

blast_filtered <- blast_results %>%
  mutate(
    query_length = otu_lengths[query_id],
    query_cov = alignment_length / query_length * 100
  ) %>%
  filter(pct_identity >= MIN_IDENTITY, query_cov >= MIN_QUERY_COV)

  ## ---- best-hit set per OTU (max id, within 99% of top bit score) ---
best_blast <- blast_filtered %>%
  group_by(query_id) %>%
  filter(pct_identity == max(pct_identity)) %>%
  filter(bit_score >= max(bit_score) * 0.99) %>%
  ungroup() %>%
  left_join(refdb_taxonomy, by = c("subject_id" = "seq_id")) %>%
  select(
    query_id, subject_id, pct_identity, query_cov, bit_score,
    kingdom, phylum, class, order, family, genus, species
  ) %>%
  distinct()

  ## ---- taxonomy LCA cascade + 10-category decision tree ------------
# Rank-wise consensus (LCA): once a rank is not unique, that rank and all lower ranks -> NA.
find_lca <- function(taxa_rows) {
  if (nrow(taxa_rows) == 1) return(taxa_rows[1, ])
  ranks <- intersect(c("kingdom","phylum","class","order","family","genus","species"), names(taxa_rows))
  lca_row <- taxa_rows[1, ]
  consensus_broken <- FALSE
  for (rank in ranks) {
    values <- unique(as.character(taxa_rows[[rank]]))
    values <- values[!is.na(values) & values != ""]
    if (consensus_broken || length(values) != 1) {
      lca_row[[rank]] <- NA_character_; consensus_broken <- TRUE
    } else lca_row[[rank]] <- values[1]
  }
  if (all(c("genus","species") %in% ranks)) {
    if (!is.na(lca_row$species) && lca_row$species != "") {
      species_genus <- stringr::str_extract(lca_row$species, "^[^_\\s]+")
      if (is.na(lca_row$genus) || lca_row$genus == "" || is.na(species_genus) || species_genus != lca_row$genus) {
        lca_row$species <- NA_character_
      }
    }
  }
  lca_row
}

missing_by_genus <- local_species_missing_from_refdb %>%
  group_by(genus) %>%
  summarise(missing_local_species = paste(species, collapse = "; "), .groups = "drop")

taxonomy_with_hits <- if (nrow(best_blast) > 0) {
  best_blast %>%
    group_by(query_id) %>%
    group_modify(function(hits, key) {
      best_identity <- max(hits$pct_identity)
      best_bit_score <- max(hits$bit_score)
      best_query_cov <- max(hits$query_cov)
      n_hits <- nrow(hits)

      unique_species <- unique(hits$species[!is.na(hits$species) & hits$species != ""])
      n_species_total <- length(unique_species)

      top_hits <- hits %>% filter(bit_score == best_bit_score)
      top_domestic_hits <- top_hits %>% filter(species %in% domestic_taxa)
      has_top_domestic <- nrow(top_domestic_hits) > 0
      has_any_domestic <- any(hits$species %in% domestic_taxa)
      has_any_nondomestic <- any(!(hits$species %in% domestic_taxa))

      species_local_status <- tibble(sp = unique_species) %>%
        mutate(is_local = sp %in% local_species) %>%
        arrange(desc(is_local), sp) %>%
        mutate(label = if_else(is_local, paste0(sp, " [local]"), sp))
      candidate_species_str <- if (nrow(species_local_status) > 0) paste(species_local_status$label, collapse = "; ") else NA_character_

      # local hits among all hits (used for reporting metadata; reassigned inside the else below)
      local_hits <- hits %>% filter(species %in% local_species)

      # --- 10-category decision cascade (Table 1) ---
      if (has_top_domestic) {
        # DOMESTIC first (conservative): a domestic/human-associated species ties for the best hit,
        # so the OTU cannot be told apart from livestock/commensal DNA (e.g. sheep vs. blue duiker).
        result <- find_lca(top_domestic_hits)
        assignment_category <- "domestic"
      } else {
        # If domestic hits exist but are not top-scoring, resolve on the non-domestic hits only
        # (this folds the old `mixed_*` case away — no separate category).
        res_hits <- if (has_any_domestic && has_any_nondomestic) hits %>% filter(!(species %in% domestic_taxa)) else hits
        rh_species <- unique(res_hits$species[!is.na(res_hits$species) & res_hits$species != ""])
        n_species_total <- length(rh_species)
        local_hits <- res_hits %>% filter(species %in% local_species)
        n_local_species <- length(unique(local_hits$species[!is.na(local_hits$species) & local_hits$species != ""]))
        n_nonlocal_species <- n_species_total - n_local_species

        if (n_species_total == 0) {
          # No retained hit carries a species epithet (reference labelled only to genus/family).
          result <- find_lca(res_hits)
          g <- result$genus
          has_genus  <- !is.na(g) && g != ""
          has_family <- !is.na(result$family) && result$family != ""
          assignment_category <- if (has_genus && g %in% local_genera) {
            "local_ambiguous_genus"       # local genus, no species label -> genus level (local)
          } else if (has_genus || has_family) {
            "nonlocal_ambiguous_genus"    # non-local genus/family, no species label
          } else {
            "no_reference_match"          # nothing usable
          }
        } else if (n_local_species > 0) {
          result <- find_lca(local_hits)
          has_species <- !is.na(result$species) && result$species != ""
          if (n_species_total == 1 && n_local_species == 1 && has_species) {
            assignment_category <- "unambiguous_local"
          } else if (n_species_total > 1 && n_local_species == 1 && has_species) {
            assignment_category <- "arbitrated_local"
          } else if (n_nonlocal_species > 0) {
            assignment_category <- "arbitrated_ambiguous_genus"
          } else {
            assignment_category <- "local_ambiguous_genus"
          }
        } else {
          result <- find_lca(res_hits)
          has_species <- !is.na(result$species) && result$species != ""
          assignment_category <- if (n_species_total == 1 && has_species) "unambiguous_nonlocal" else "nonlocal_ambiguous_genus"
        }
      }

      result$assignment_category <- assignment_category
      result$pct_identity <- best_identity
      result$bit_score <- best_bit_score
      result$query_cov <- best_query_cov
      result$n_hits <- n_hits
      result$n_local_hits <- nrow(local_hits)
      result$n_species_matched <- length(unique_species)
      result$candidate_species <- candidate_species_str
      result
    }) %>%
    ungroup()
} else {
  tibble(
    query_id = character(), kingdom = character(), phylum = character(), class = character(),
    order = character(), family = character(), genus = character(), species = character(),
    assignment_category = character(), pct_identity = numeric(), bit_score = numeric(),
    query_cov = numeric(), n_hits = integer(), n_local_hits = integer(),
    n_species_matched = integer(), candidate_species = character()
  )
}

# Congener-missing: a non-local single-species hit whose genus has local species absent from the refdb.
taxonomy_with_hits <- taxonomy_with_hits %>%
  mutate(
    assigned_genus = str_extract(species, "^[^_\\s]+"),
    local_congener_missing = assigned_genus %in% missing_by_genus$genus & assignment_category == "unambiguous_nonlocal"
  ) %>%
  left_join(missing_by_genus %>% dplyr::rename(assigned_genus = genus), by = "assigned_genus") %>%
  mutate(assignment_category = if_else(local_congener_missing, "nonlocal_local_congener_missing", assignment_category))

# Target / contaminant flags and reportable names
taxonomy_with_hits <- taxonomy_with_hits %>%
  mutate(
    is_vertebrate = !is.na(kingdom) & kingdom == "Animalia" & !is.na(phylum) & phylum == "Chordata",
    is_human = !is.na(species) & species == "Homo sapiens",
    is_nontarget = !is_vertebrate,
    is_contaminant = FALSE,  # contamination is assessed from negative controls in Section 2.7, not here
    final_species = case_when(
      assignment_category %in% c("unambiguous_local","arbitrated_local","unambiguous_nonlocal","nonlocal_local_congener_missing","domestic") ~ species,
      str_detect(assignment_category, "ambiguous_genus") & !is.na(genus) & genus != "" ~ paste0(genus, " sp."),
      str_detect(assignment_category, "ambiguous_genus") & !is.na(family) & family != "" ~ paste0(family, " (unresolved)"),
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(
    # A family-level LCA (species span several genera, with no single resolved genus) is genus-ambiguous
    # and non-local -> reclassify as nonlocal_ambiguous_genus (excluded). Only genus and species count.
    assignment_category = if_else(str_detect(coalesce(final_species, ""), "\\(unresolved\\)"),
                                  "nonlocal_ambiguous_genus", assignment_category)
  )

# Add curated OTUs with no retained hit so every curated OTU is represented.
taxonomy_resolved <- tibble(query_id = curated_otu_ids) %>%
  left_join(
    taxonomy_with_hits %>%
      select(query_id, pct_identity, query_cov, bit_score, kingdom, phylum, class, order, family,
             genus, species, final_species, assignment_category, is_contaminant, is_vertebrate,
             is_human, is_nontarget, n_hits, n_local_hits, n_species_matched, candidate_species,
             local_congener_missing, missing_local_species),
    by = "query_id"
  ) %>%
  mutate(
    assignment_category = coalesce(assignment_category, "no_reference_match"),
    n_hits = coalesce(as.integer(n_hits), 0L),
    n_local_hits = coalesce(as.integer(n_local_hits), 0L),
    n_species_matched = coalesce(as.integer(n_species_matched), 0L),
    is_contaminant = coalesce(is_contaminant, FALSE),
    is_vertebrate = coalesce(is_vertebrate, FALSE),
    is_human = coalesce(is_human, FALSE),
    is_nontarget = coalesce(is_nontarget, FALSE),
    local_congener_missing = coalesce(local_congener_missing, FALSE),
    final_taxonomy_note = NA_character_,
    is_species_level_assignment = is_species_level_label(final_species)
  )

  ## ---- NCBI-nt re-BLAST function (only runs live if the cache is absent) ---
REBLAST_POOL   <- c("unambiguous_nonlocal", "nonlocal_ambiguous_genus", "no_reference_match")
MIN_NT_ID      <- 97
MIN_NT_QCOV    <- 90   # query coverage floor for nt hits (mirrors the primary vsearch step)
NUMT_RE        <- "MTRNR2|NUMT|nuclear mitochond|pseudogene|MT-RNR2|uncharacterized LOC"
REBLAST_HITS_FILE <- here("Data", "derived", "ncbi_nt_reblast_hits.tsv")

# --- live NCBI-nt blastn of a DNAStringSet -> data.frame(OTU, nt_pct_id, nt_bits, nt_species, nt_is_numt)
# Called ONLY when the cache is absent. Batched, polling, retrying. Text report parsed directly
# (species + identity + bits from the "Sequences producing significant alignments" block).
ncbi_nt_blast <- function(seqs, batch = 40) {
  BASE <- "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
  clean_sp <- function(desc) {
    d <- sub("^PREDICTED: ", "", desc); d <- sub("^(TPA|MAG|UNVERIFIED):\\s*", "", d)
    t <- strsplit(trimws(d), "\\s+")[[1]]; t <- t[t != ""]
    if (length(t) < 1) return(NA_character_)
    g <- t[1]; if (!grepl("^[A-Z][a-z]+$", g)) return(NA_character_)
    sp <- if (length(t) >= 2) tolower(t[2]) else NA_character_
    if (!is.na(sp) && grepl("^[a-z]+$", sp) &&
        !sp %in% c("sp","cf","aff","isolate","voucher","strain","clone","mitochondrion",
                   "mitochondrial","genome","complete","dna","sequence"))
      paste0(g, "_", sp) else g
  }
  # Parse the per-alignment blocks (not the summary): each subject reports
  # `Identities = A/B (C%)` (B = alignment length) and the query length is on the
  # `Length=` line, so identity = A/B and query coverage = B / query_length (the
  # same coverage definition the primary vsearch step uses).
  parse_text <- function(txt) {
    ln <- strsplit(txt, "\n")[[1]]; qidx <- grep("^Query= ", ln); if (length(qidx) == 0) return(NULL)
    qidx <- c(qidx, length(ln) + 1); res <- list()
    for (k in seq_len(length(qidx) - 1)) {
      seg <- ln[qidx[k]:(qidx[k + 1] - 1)]; qid <- sub("^Query= (\\S+).*", "\\1", seg[1])
      qlen <- suppressWarnings(as.integer(sub("^Length=", "", grep("^Length=", seg, value = TRUE)[1])))
      if (is.na(qlen) || qlen == 0) next
      subj <- grep("^>", seg); if (!length(subj)) next
      subj2 <- c(subj, length(seg) + 1)
      for (j in seq_along(subj)) {
        blk  <- seg[subj[j]:(subj2[j + 1] - 1)]
        desc <- sub("^>\\S+\\s*", "", blk[1])
        bl   <- grep("Score = ", blk, value = TRUE)[1]
        bits <- suppressWarnings(as.numeric(sub(".*Score = *([0-9.]+) bits.*", "\\1", bl)))
        il   <- grep("Identities = ", blk, value = TRUE)[1]
        m    <- regmatches(il, regexec("Identities = ([0-9]+)/([0-9]+)", il))[[1]]
        if (length(m) < 3) next
        A <- as.numeric(m[2]); B <- as.numeric(m[3])
        res[[length(res) + 1]] <- data.frame(OTU = qid,
          nt_pct_id = round(A / B * 100, 1), nt_bits = bits,
          nt_query_cov = round(B / qlen * 100, 1), desc = desc, stringsAsFactors = FALSE)
      }
    }
    if (length(res)) do.call(rbind, res) else NULL
  }
  run_batch <- function(ids, ss) {
    q <- paste(sprintf(">%s\n%s", ids, as.character(ss)), collapse = "\n")
    r <- POST(BASE, body = list(CMD = "Put", PROGRAM = "blastn", DATABASE = "nt", HITLIST_SIZE = "20", QUERY = q), encode = "form")
    rid <- sub("^\\s*RID = (\\S+).*", "\\1", grep("^\\s*RID = ", strsplit(content(r, "text", encoding = "UTF-8"), "\n")[[1]], value = TRUE)[1])
    if (is.na(rid) || rid == "") return(NULL)
    for (i in 1:120) { Sys.sleep(20)
      s <- content(GET(BASE, query = list(CMD = "Get", RID = rid, FORMAT_OBJECT = "SearchInfo")), "text", encoding = "UTF-8")
      if (grepl("Status=READY", s)) break; if (grepl("Status=(FAILED|UNKNOWN)", s)) return(NULL) }
    parse_text(content(GET(BASE, query = list(CMD = "Get", RID = rid, FORMAT_TYPE = "Text")), "text", encoding = "UTF-8"))
  }
  ids <- names(seqs); out <- list()
  for (k in split(seq_along(ids), ceiling(seq_along(ids) / batch))) {
    r <- NULL; for (a in 1:2) { r <- tryCatch(run_batch(ids[k], seqs[k]), error = function(e) NULL); if (!is.null(r)) break; Sys.sleep(10) }
    if (!is.null(r)) out[[length(out) + 1]] <- r
  }
  if (!length(out)) return(NULL)
  df <- dplyr::bind_rows(out)
  data.frame(OTU = df$OTU, nt_pct_id = df$nt_pct_id, nt_bits = df$nt_bits,
             nt_query_cov = df$nt_query_cov,
             nt_species = vapply(df$desc, clean_sp, ""),
             nt_is_numt = grepl(NUMT_RE, df$desc, ignore.case = TRUE), stringsAsFactors = FALSE)
}

  ## ---- re-BLAST hits: read shipped cache or generate live ----------
# Cache-or-live: read the shipped multi-hit table, or generate it live for this marker.
if (file.exists(REBLAST_HITS_FILE)) {
  # Explicit column types — marker MUST be character, else "12S"/"16S" get type-guessed to 12/16.
  reblast_hits <- read_tsv(REBLAST_HITS_FILE, col_types = cols(
      marker = "c", OTU = "c", nt_pct_id = "d", nt_bits = "d",
      nt_query_cov = "d", nt_species = "c", nt_is_numt = "l"))
  if (!"nt_query_cov" %in% names(reblast_hits)) stop(
    "ncbi_nt_reblast_hits.tsv lacks the nt_query_cov column; delete it to regenerate with query coverage.")
  reblast_hits <- reblast_hits %>% filter(marker == !!marker)
} else {
  pool_ids  <- taxonomy_resolved %>% filter(assignment_category %in% REBLAST_POOL) %>% pull(query_id)
  reblast_hits <- ncbi_nt_blast(curated_otu_seqs[pool_ids])
  if (!is.null(reblast_hits)) {
    reblast_hits$marker <- marker
    write_tsv(reblast_hits, REBLAST_HITS_FILE,
              append = file.exists(REBLAST_HITS_FILE), col_names = !file.exists(REBLAST_HITS_FILE))
  } else reblast_hits <- tibble(marker = character(), OTU = character(), nt_pct_id = double(),
                                nt_bits = double(), nt_query_cov = double(),
                                nt_species = character(), nt_is_numt = logical())
}

reblast_hits <- reblast_hits %>%
  filter(nt_pct_id >= MIN_NT_ID, nt_query_cov >= MIN_NT_QCOV, !coalesce(nt_is_numt, FALSE)) %>%
  mutate(nt_genus = str_extract(nt_species, "^[^_]+"))

  ## ---- re-BLAST recovery: local-preference arbitration of co-best nt hits ---
# Co-best set per OTU (within 99 % of the top bit score) + local-preference arbitration.
cobest <- reblast_hits %>%
  group_by(query_id = OTU) %>%
  filter(nt_bits >= max(nt_bits, na.rm = TRUE) * 0.99) %>%
  ungroup()

otu_nt <- cobest %>%
  group_by(query_id) %>%
  summarise(
    top_dom       = { d <- nt_species[nt_bits == max(nt_bits) & nt_species %in% domestic_taxa]; if (length(d)) d[1] else NA_character_ },
    best_local_sp = { s <- canonical_local_species(nt_species); s <- s[!is.na(s)]; if (length(s)) s[1] else NA_character_ },
    .groups = "drop"
  )

# Taxa already detected by the primary cascade (used only to LABEL recoveries as fold vs new in the
# summary; NOT part of the recovery decision — the rule is identical at all read depths).
detected_species <- taxonomy_resolved %>%
  filter(assignment_category %in% c("unambiguous_local", "arbitrated_local"), is_species_level_assignment) %>%
  pull(final_species) %>% unique()
detected_genera <- taxonomy_resolved %>%
  filter(assignment_category %in% c("unambiguous_local", "arbitrated_local", "local_ambiguous_genus",
                                    "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing")) %>%
  mutate(.g = str_extract(final_species, "^[^_ ]+")) %>% pull(.g) %>% unique()
detected_genera <- detected_genera[!is.na(detected_genera) & detected_genera != ""]

taxonomy_resolved <- taxonomy_resolved %>%
  left_join(otu_nt, by = "query_id") %>%
  mutate(
    reblast_source_category = assignment_category,
    .elig   = assignment_category %in% REBLAST_POOL,
    .is_dom = .elig & !is.na(top_dom),                        # top nt hit is a domestic species -> excluded
    .sp_ok  = .elig & is.na(top_dom) & !is.na(best_local_sp), # co-best nt hit is a local reference SPECIES
    reblast_recovered = .is_dom | .sp_ok,
    assignment_category = case_when(
      .is_dom ~ "domestic",
      .sp_ok  ~ "unambiguous_local",   # species-level recovery only (new + already-detected fold here)
      TRUE    ~ assignment_category
    ),
    final_species = case_when(
      .is_dom ~ top_dom,
      .sp_ok  ~ best_local_sp,
      TRUE    ~ final_species
    ),
    is_vertebrate = if_else(reblast_recovered, TRUE, is_vertebrate),
    is_nontarget  = if_else(reblast_recovered, FALSE, is_nontarget),
    is_species_level_assignment = is_species_level_label(final_species)
  ) %>%
  select(-top_dom, -best_local_sp, -.elig, -.is_dom, -.sp_ok)

  ## ---- occurrence filter + fish + OTU-level contamination + write classification ---
ACCEPTED_CATS <- c("unambiguous_local", "arbitrated_local", "local_ambiguous_genus",
                   "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing")
# Genus-level accepted categories: matched on genus (the species label they carry is only the
# nearest reference hit, e.g. "Anas melleri" for a local Anas whose species lacks a reference).
GENUS_CATS <- c("local_ambiguous_genus", "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing")
.valfile <- here("Data", "derived", "occurrence_validated_taxa.tsv")
if (file.exists(.valfile)) {
  .val  <- read_tsv(.valfile, show_col_types = FALSE)
  .norm <- function(x) tolower(gsub("[ _]+", "_", trimws(x)))
  .val_species <- .norm(.val$taxon[.val$rank == "species"])
  .val_genera  <- unique(c(.norm(.val$taxon[.val$rank == "genus"]),
                           .norm(str_extract(.val$taxon[.val$rank == "species"], "^[^ _]+"))))
  taxonomy_resolved <- taxonomy_resolved %>%
    mutate(
      .gen = assignment_category %in% GENUS_CATS,
      .gk  = if_else(.gen, .norm(str_extract(final_species, "^[^_ ]+")), .norm(final_species)),
      occurrence_supported = (assignment_category %in% ACCEPTED_CATS) &
        if_else(.gen, .gk %in% .val_genera, .gk %in% .val_species)
    ) %>% select(-.gen, -.gk)
} else {
  message("occurrence_validated_taxa.tsv not found — occurrence filter skipped (all accepted taxa kept).")
  taxonomy_resolved <- taxonomy_resolved %>%
    mutate(occurrence_supported = assignment_category %in% ACCEPTED_CATS)
}
message(sprintf("[%s] occurrence filter: %d/%d accepted OTUs supported; %d accepted OTUs dropped as unsupported.",
        marker, sum(taxonomy_resolved$occurrence_supported),
        sum(taxonomy_resolved$assignment_category %in% ACCEPTED_CATS),
        sum(taxonomy_resolved$assignment_category %in% ACCEPTED_CATS & !taxonomy_resolved$occurrence_supported)))

# Accepted taxa removed by the occurrence filter — tallied as an EXCLUDED group for Table 3
# (so they are reported as "excluded, not occurrence-validated", not silently dropped).
taxonomy_resolved %>%
  filter(assignment_category %in% ACCEPTED_CATS, !occurrence_supported) %>%
  mutate(marker = marker,
         .gen = assignment_category %in% GENUS_CATS,
         taxon = if_else(.gen, str_extract(final_species, "^[^_ ]+"), final_species),
         rank  = if_else(.gen, "genus", "species"),
         exclusion_reason = "not_occurrence_validated") %>%
  filter(!is.na(taxon), taxon != "") %>%
  count(marker, taxon, rank, exclusion_reason, name = "n_otus") %>%
  write_tsv(here("Data", "derived", paste0(marker, "_occurrence_excluded.tsv")))

# ---------------------------------------------------------------------------
# Off-target FISH removal + OTU-LEVEL contamination (rule-based). Both flag OTUs for removal
# from the accepted set (stage 04) and are reported as their own rows in Table 3.
# ---------------------------------------------------------------------------
FISH_ORDERS <- c("Siluriformes","Cypriniformes","Cyprinodontiformes","Cichliformes","Perciformes",
                 "Characiformes","Salmoniformes","Osteoglossiformes","Anguilliformes","Clupeiformes",
                 "Beloniformes","Gonorynchiformes","Synbranchiformes","Gobiiformes","Mugiliformes")
FISH_GENERA <- c("Clarias","Oreochromis","Labeo","Tropheus","Haplochromis","Barbus","Carassius","Cyprinus",
                 "Alburnus","Abramis","Barbichthys","Coregonus","Perca","Sarotherodon","Tilapia","Cichla",
                 "Enteromius","Raiamas","Coptodon","Marcusenius","Systomus")

# OTU-level contamination from negative controls. Same rules as before but applied PER OTU, and it
# KEEPS the sample-count ("Xenopus") rule: an OTU in the negatives that is not present in MORE
# biological samples than negative-control samples is treated as carry-over.
.neg  <- metadata %>% filter(is_negative_control | str_detect(sample_type, regex("blank|negative", ignore_case = TRUE))) %>% pull(sample_id) %>% unique()
.negm <- unique(c(.neg, paste(marker, .neg, sep = "_")))
.negp <- intersect(rownames(otu_table_curated), .negm)
.biop <- setdiff(rownames(otu_table_curated), .negp)
.z    <- setNames(rep(0, ncol(otu_table_curated)), colnames(otu_table_curated))
.rn <- if (length(.negp)) colSums(otu_table_curated[.negp, , drop = FALSE])       else .z   # reads in negatives
.rb <- if (length(.biop)) colSums(otu_table_curated[.biop, , drop = FALSE])       else .z   # reads in biological
.nn <- if (length(.negp)) colSums(otu_table_curated[.negp, , drop = FALSE] > 0)   else .z   # n negative samples
.nb <- if (length(.biop)) colSums(otu_table_curated[.biop, , drop = FALSE] > 0)   else .z   # n biological samples
otu_contam <- tibble(query_id = colnames(otu_table_curated),
  contam_reason = dplyr::case_when(
    .rn > 0 & .rb == 0        ~ "only_in_negatives",
    .rn > 0 & .rn >= .rb      ~ "dominant_in_negatives",
    .rn > 0 & .nb <= .nn      ~ "fewer_bio_than_neg_samples",
    TRUE                      ~ "keep"))

taxonomy_resolved <- taxonomy_resolved %>%
  left_join(otu_contam, by = "query_id") %>%
  mutate(is_fish            = coalesce(order %in% FISH_ORDERS | genus %in% FISH_GENERA, FALSE) &
                              assignment_category != "domestic",              # domestic/human are not fish
         contam_reason      = coalesce(contam_reason, "keep"),
         # OTU-level contamination applies to ASSIGNED OTUs only (unassigned no-hit OTUs stay 'no_reference_match')
         is_contaminant_otu = contam_reason != "keep" & assignment_category != "no_reference_match")
message(sprintf("[%s] fish OTUs: %d | contamination OTUs (OTU-level): %d",
        marker, sum(taxonomy_resolved$is_fish), sum(taxonomy_resolved$is_contaminant_otu)))

# Per-OTU classification (final, post-reblast) — used downstream and for auditing
taxonomy_resolved %>%
  mutate(marker = marker) %>%
  select(marker, query_id, assignment_category, reblast_source_category,
         reblast_recovered, final_species, is_species_level_assignment, occurrence_supported,
         is_fish, is_contaminant_otu, contam_reason) %>%
  write_tsv(here("Data", "derived", paste0(marker, "_otu_classification.tsv")))

  ## ---- aggregate OTUs to taxa (pre-contamination) ------------------
taxonomy_final_precontam <- taxonomy_resolved %>%
  filter(query_id %in% colnames(otu_table_curated)) %>%
  select(
    query_id,
    final_species,
    assignment_category,
    is_contaminant,
    kingdom,
    phylum,
    class,
    order,
    family,
    genus,
    species,
    pct_identity,
    is_vertebrate,
    candidate_species,
    final_taxonomy_note
  ) %>%
  mutate(
    is_species_level = is_species_level_label(final_species),
    taxon_id = if_else(is_species_level, final_species, paste0(marker, "_", query_id))
  )

otu_long_precontam <- otu_table_curated %>%
  as.data.frame() %>%
  rownames_to_column("sample") %>%
  pivot_longer(cols = -sample, names_to = "query_id", values_to = "count") %>%
  left_join(
    taxonomy_final_precontam %>% select(query_id, final_species, taxon_id),
    by = "query_id"
  ) %>%
  filter(!is.na(final_species))

taxon_table_precontam <- otu_long_precontam %>%
  group_by(sample, taxon_id) %>%
  summarise(abundance = sum(count), .groups = "drop") %>%
  pivot_wider(names_from = taxon_id, values_from = abundance, values_fill = 0) %>%
  column_to_rownames("sample") %>%
  as.matrix()

storage.mode(taxon_table_precontam) <- "integer"

taxon_metadata_precontam <- taxonomy_final_precontam %>%
  group_by(taxon_id) %>%
  summarise(
    final_species = dplyr::first(final_species),
    assignment_category = dplyr::first(assignment_category),
    is_contaminant_taxon = any(is_contaminant, na.rm = TRUE),
    .groups = "drop"
  )

  ## ---- identify negative-control samples ---------------------------
negative_samples <- metadata %>%
  filter(is_negative_control | str_detect(sample_type, regex("blank|negative", ignore_case = TRUE))) %>%
  pull(sample_id) %>%
  unique()

negative_samples_with_marker <- unique(c(
  negative_samples,
  paste(marker, negative_samples, sep = "_")
))

negative_samples_present <- intersect(rownames(taxon_table_precontam), negative_samples_with_marker)
biological_samples <- setdiff(rownames(taxon_table_precontam), negative_samples_present)

  ## ---- quantify per-taxon contamination from negatives -------------
taxon_table_neg <- taxon_table_precontam[rownames(taxon_table_precontam) %in% negative_samples_present, , drop = FALSE]
taxon_table_bio <- taxon_table_precontam[rownames(taxon_table_precontam) %in% biological_samples, , drop = FALSE]

taxon_cols <- colnames(taxon_table_precontam)
reads_in_negatives <- safe_col_metric(taxon_table_neg, colSums, taxon_cols)
reads_in_biological <- safe_col_metric(taxon_table_bio, colSums, taxon_cols)
num_neg_samples <- safe_col_metric(taxon_table_neg, function(x) colSums(x > 0), taxon_cols)
num_bio_samples <- safe_col_metric(taxon_table_bio, function(x) colSums(x > 0), taxon_cols)
max_reads_per_neg <- safe_col_metric(taxon_table_neg, function(x) apply(x, 2, max), taxon_cols)

taxon_reads_precontam <- tibble(
  taxon_id = colnames(taxon_table_precontam),
  total_reads = colSums(taxon_table_precontam)
)

contamination_report <- taxon_reads_precontam %>%
  mutate(
    reads_in_negatives = reads_in_negatives[taxon_id],
    reads_in_biological = reads_in_biological[taxon_id],
    num_neg_samples = num_neg_samples[taxon_id],
    num_bio_samples = num_bio_samples[taxon_id],
    max_reads_per_neg = max_reads_per_neg[taxon_id]
  ) %>%
  left_join(taxon_metadata_precontam, by = "taxon_id") %>%
  mutate(
    removal_reason = case_when(
      is_contaminant_taxon ~ "known_contaminant",
      reads_in_negatives > 0 & reads_in_biological == 0 ~ "only_in_negatives",
      reads_in_negatives > 0 & reads_in_negatives >= reads_in_biological ~ "dominant_in_negatives",
      # present in negatives but NOT in more biological samples than negative controls -> carry-over
      reads_in_negatives > 0 & num_bio_samples <= num_neg_samples ~ "fewer_bio_than_neg_samples",
      TRUE ~ "keep"
    ),
    query_id = taxon_id
  ) %>%
  arrange(desc(reads_in_negatives), desc(total_reads))

  ## ---- write contamination report ----------------------------------
contamination_report %>%
  mutate(marker = marker) %>%
  select(
    marker,
    query_id,
    taxon_id,
    final_species,
    assignment_category,
    total_reads,
    reads_in_negatives,
    reads_in_biological,
    num_neg_samples,
    num_bio_samples,
    max_reads_per_neg,
    removal_reason
  ) %>%
  write_tsv(here("Data", "derived", paste0(marker, "_contamination_report.tsv")))
}

for (marker in MARKERS) { classify(marker); cat(marker, 'done\n') }
