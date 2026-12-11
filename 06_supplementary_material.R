#!/usr/bin/env Rscript
# =============================================================================
# 06 · SUPPLEMENTARY MATERIAL   (Tables S3-S6)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
# Builds the supplementary read-tracking, OTU, contamination and taxa tables.
#
# INPUT  (Data/derived/ and the stage-05 supplementary inputs)
#   cluster_reads.txt, <M>_read_stats.tsv, <M>_OTU_table_curated.tsv
#   master_OTU_disposition_FULL.tsv, <M>_contamination_report.tsv
#   <M>_taxonomy_arbitrated.tsv, <M>_OTU_seqs_curated.fa
#   valid_taxa_full_list.tsv, fig3_detection_data.tsv, TableS8_occurrence_verification.tsv
# OUTPUT (manuscript_revision/supplementary/)
#   TableS3_read_statistics(_FULL).tsv, TableS4_OTU_table.tsv,
#   TableS5_contamination.tsv, TableS6_taxa_camera.tsv
#
# The table formats reproduce, byte-for-byte, the manuscript's original
# supplementary-table scripts (build_TableS3_FULL.py, build_TableS3_readtracking.py,
# S4_otu_table.py, S5_contamination.py, S6_taxa_camera.py); the data logic is identical.
#
# Notes on exact-output fidelity:
#   * S3 scripts write with plain "\t".join + "\n"  -> LF line endings.
#   * S4/S5/S6 use Python csv.writer                -> CRLF line endings.
#   * Empty cells stay "" (not NA); the string "NA" stays "NA"  (na = character()).
#   * Percentages formatted like Python f"{x:.1f}"  -> sprintf("%.1f", x).
#   * Read counts rendered as plain integers via sprintf("%.0f", .) to avoid
#     integer overflow / scientific notation on large sums.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages(library(readr))

D <- "/Users/daniel.gygax/Desktop/Zambia_eDNA_rerun"

# read a tab file exactly as Python csv.DictReader would for quote-free data:
# everything character, empty stays "", literal tab split (quote disabled).
load <- function(p) {
  as.data.frame(
    read_tsv(p, col_types = cols(.default = col_character()),
             na = character(), quote = "", progress = FALSE),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

fmt_int <- function(x) sprintf("%.0f", as.numeric(x))
fmt_pct <- function(x) sprintf("%.1f", x)

# write rows (list of character vectors) with a given line terminator, UTF-8.
write_rows <- function(rows, path, eol) {
  lines <- vapply(rows, function(r) paste0(as.character(r), collapse = "\t"),
                  character(1))
  txt <- paste0(paste(lines, collapse = eol), eol)
  # NB: R here runs in the C locale, where enc2utf8() would mangle already-UTF-8
  # bytes (e.g. the em dash "—") into literal "<e2>" escapes. charToRaw()
  # returns the raw string bytes unchanged, which is exactly what we want.
  con <- file(path, open = "wb")
  writeBin(charToRaw(txt), con)
  close(con)
}

VALID <- c("unambiguous_local", "arbitrated_local", "local_ambiguous_genus",
           "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing",
           "recovered_local")

# build set keys, but yield character(0) for an empty vector (R's paste() would
# otherwise coerce a zero-length arg to "" and emit a spurious "<marker>\x1f").
key <- function(m, v) if (length(v)) paste(m, v, sep = "\x1f") else character(0)

# ============================================================================
## ---- Table S3 (full) ----  build_TableS3_FULL.py
# ============================================================================
{
  CLUSTER <- file.path(D, "Data", "derived", "cluster_reads.txt")

  # ---- cluster upstream stages, keyed by paste(marker, short_sample) ----
  clu <- list()
  for (ln in readLines(CLUSTER)) {
    p <- strsplit(trimws(ln), "\\s+")[[1]]
    if (length(p) >= 6 && p[1] %in% c("12S", "16S")) {
      clu[[paste(p[1], p[2], sep = "\x1f")]] <- as.numeric(p[3:6])  # demux,filt,derep,uniq
    }
  }

  N_VALID_TAXA <- length(readLines(file.path(D, "Data/supplementary/valid_taxa_full_list.tsv"))) - 1

  # ---- disposition: (marker,OTU) -> (final_category, valid taxon label) ----
  dispDF <- load(file.path(D, "category_analysis/web_blast/master_OTU_disposition_FULL.tsv"))
  disp_cat <- character(0); disp_tax <- character(0)
  for (i in seq_len(nrow(dispDF))) {
    sp <- dispDF$final_species[i]; gu <- dispDF$genus_used[i]
    fc <- dispDF$final_category[i]
    taxon <- if (fc %in% c("unambiguous_local", "arbitrated_local") && !(sp %in% c("", "NA"))) sp
             else if (!(gu %in% c("", "NA"))) paste0(gu, " sp.") else sp
    k <- paste(dispDF$marker[i], dispDF$OTU[i], sep = "\x1f")
    disp_cat[k] <- fc; disp_tax[k] <- taxon
  }
  getcat <- function(k) { v <- disp_cat[k]; v[is.na(v)] <- ""; unname(v) }
  gettax <- function(k) { v <- disp_tax[k]; v[is.na(v)] <- ""; unname(v) }

  short <- function(marker, sample) {
    if (startsWith(sample, paste0(marker, "_"))) substr(sample, nchar(marker) + 2, nchar(sample)) else sample
  }

  hdr <- c("sample_id", "marker", "sampler_id", "day", "demux_amplicons",
           "filtered_reads", "reads_after_derep", "reads_into_clustering",
           "reads_after_mumu", "reads_after_contaminant_removal",
           "otus_after_mumu", "otus_after_contaminant", "otus_final_valid",
           "num_taxa_final", "pct_reads_retained")
  SUMKEYS <- c("demux_amplicons", "filtered_reads", "reads_after_derep",
               "reads_into_clustering", "reads_after_mumu", "reads_after_contaminant_removal")

  out <- list(hdr)
  Tsum <- setNames(rep(0, length(SUMKEYS)), SUMKEYS)
  miss <- character(0)
  distinct_all <- character(0); distinct_contam <- character(0); distinct_valid <- character(0)

  for (m in c("12S", "16S")) {
    rsDF <- load(file.path(D, sprintf("Data/derived/%s_read_stats.tsv", m)))
    rs <- setNames(as.numeric(rsDF$total_reads), rsDF$sample)
    ct <- load(file.path(D, sprintf("Data/derived/%s_OTU_table_curated.tsv", m)))
    otucols <- setdiff(names(ct), c("marker", "sample"))
    ctm <- as.matrix(ct)
    for (i in seq_len(nrow(ct))) {
      samp <- ct$sample[i]; sid <- short(m, samp)
      p <- strsplit(sid, "_", fixed = TRUE)[[1]]
      sampler <- if (length(p) > 1) p[2] else "NA"
      day <- if (length(p) > 2) p[3] else "NA"
      cl <- clu[[paste(m, sid, sep = "\x1f")]]
      if (is.null(cl)) { miss <- c(miss, paste(m, sid)); cl <- c(0, 0, 0, 0) }
      demux <- cl[1]; filt <- cl[2]; derep <- cl[3]
      into <- if (!is.na(rs[samp])) rs[[samp]] else 0

      rowvals <- ctm[i, otucols]
      valnum <- suppressWarnings(as.numeric(rowvals))
      keep <- !(rowvals %in% c("", "NA")) & !is.na(valnum) & valnum > 0
      pcols <- otucols[keep]; pvals <- trunc(valnum[keep])

      mumu <- sum(pvals)
      cats <- getcat(paste(m, pcols, sep = "\x1f"))
      contam_mask <- cats == "contamination"
      contam_otus <- pcols[contam_mask]
      after_contam <- mumu - sum(pvals[contam_mask])
      valid_mask <- cats %in% VALID
      valid_otus <- pcols[valid_mask]
      o_mumu <- length(pcols); o_contam <- length(pcols) - length(contam_otus); o_final <- length(valid_otus)
      vtax <- gettax(paste(m, valid_otus, sep = "\x1f"))
      taxa <- unique(vtax[!(vtax %in% c("", "NA"))])

      distinct_all <- c(distinct_all, key(m, pcols))
      distinct_valid <- c(distinct_valid, key(m, valid_otus))
      distinct_contam <- c(distinct_contam, key(m, contam_otus))

      pct <- if (into != 0) 100 * after_contam / into else 0
      out[[length(out) + 1]] <- c(sid, m, sampler, day, fmt_int(demux), fmt_int(filt),
        fmt_int(derep), fmt_int(into), fmt_int(mumu), fmt_int(after_contam),
        as.character(o_mumu), as.character(o_contam), as.character(o_final),
        as.character(length(taxa)), fmt_pct(pct))
      for (kv in list(c("demux_amplicons", demux), c("filtered_reads", filt),
                      c("reads_after_derep", derep), c("reads_into_clustering", into),
                      c("reads_after_mumu", mumu), c("reads_after_contaminant_removal", after_contam))) {
        Tsum[kv[1]] <- Tsum[[kv[1]]] + as.numeric(kv[2])
      }
    }
  }
  n_all <- length(unique(distinct_all)); n_contam <- length(unique(distinct_contam))
  n_valid <- length(unique(distinct_valid))
  out[[length(out) + 1]] <- c("TOTAL", "all", "NA", "NA",
    fmt_int(Tsum[["demux_amplicons"]]), fmt_int(Tsum[["filtered_reads"]]),
    fmt_int(Tsum[["reads_after_derep"]]), fmt_int(Tsum[["reads_into_clustering"]]),
    fmt_int(Tsum[["reads_after_mumu"]]), fmt_int(Tsum[["reads_after_contaminant_removal"]]),
    as.character(n_all), as.character(n_all - n_contam), as.character(n_valid),
    as.character(N_VALID_TAXA),
    fmt_pct(100 * Tsum[["reads_after_contaminant_removal"]] / Tsum[["reads_into_clustering"]]))

  write_rows(out, file.path(D, "manuscript_revision/supplementary/TableS3_read_statistics_FULL.tsv"), "\n")
  cat("wrote TableS3_read_statistics_FULL.tsv | missing cluster rows:",
      if (length(miss)) paste(miss, collapse = ", ") else "none", "\n")
}

# ============================================================================
## ---- Table S3 (read tracking) ----  build_TableS3_readtracking.py
# ============================================================================
{
  dispDF <- load(file.path(D, "category_analysis/web_blast/master_OTU_disposition_FULL.tsv"))
  disp_cat <- character(0); disp_tax <- character(0)
  for (i in seq_len(nrow(dispDF))) {
    sp <- dispDF$final_species[i]; gu <- dispDF$genus_used[i]; fc <- dispDF$final_category[i]
    taxon <- if (fc %in% c("unambiguous_local", "arbitrated_local") && !(sp %in% c("", "NA"))) sp
             else if (!(gu %in% c("", "NA"))) paste0(gu, " sp.") else sp
    k <- paste(dispDF$marker[i], dispDF$OTU[i], sep = "\x1f")
    disp_cat[k] <- fc; disp_tax[k] <- taxon
  }
  getcat <- function(k) { v <- disp_cat[k]; v[is.na(v)] <- ""; unname(v) }
  gettax <- function(k) { v <- disp_tax[k]; v[is.na(v)] <- ""; unname(v) }

  parse_sample <- function(marker, sample) {
    s <- if (startsWith(sample, paste0(marker, "_"))) substr(sample, nchar(marker) + 2, nchar(sample)) else sample
    p <- strsplit(s, "_", fixed = TRUE)[[1]]
    list(sid = s, sampler = if (length(p) > 1) p[2] else "NA", day = if (length(p) > 2) p[3] else "NA")
  }

  hdr <- c("sample_id", "marker", "sampler_id", "day", "reads_input",
           "reads_after_swarm", "reads_after_mumu", "reads_after_contaminant_removal",
           "num_otus_final", "num_taxa_final", "pct_reads_retained")
  out <- list(hdr)
  totkeys <- c("reads_input", "reads_after_swarm", "reads_after_mumu",
               "reads_after_contaminant_removal", "num_otus_final")
  tot <- setNames(rep(0, length(totkeys)), totkeys)

  for (m in c("12S", "16S")) {
    rsDF <- load(file.path(D, sprintf("Data/derived/%s_read_stats.tsv", m)))
    rs <- setNames(as.numeric(rsDF$total_reads), rsDF$sample)
    ct <- load(file.path(D, sprintf("Data/derived/%s_OTU_table_curated.tsv", m)))
    otucols <- setdiff(names(ct), c("marker", "sample"))
    ctm <- as.matrix(ct)
    for (i in seq_len(nrow(ct))) {
      samp <- ct$sample[i]; ps <- parse_sample(m, samp)
      rowvals <- ctm[i, otucols]
      valnum <- suppressWarnings(as.numeric(rowvals))
      keep <- !(rowvals %in% c("", "NA")) & !is.na(valnum) & valnum > 0
      pcols <- otucols[keep]; pvals <- trunc(valnum[keep])
      reads_input <- if (!is.na(rs[samp])) rs[[samp]] else 0
      reads_mumu <- sum(pvals)
      cats <- getcat(paste(m, pcols, sep = "\x1f"))
      contam_reads <- sum(pvals[cats == "contamination"])
      reads_contam <- reads_mumu - contam_reads
      valid_otus <- pcols[cats %in% VALID]
      n_otus <- length(valid_otus)
      vtax <- gettax(paste(m, valid_otus, sep = "\x1f"))
      taxa <- unique(vtax[!(vtax %in% c("", "NA"))])
      pct <- if (reads_input != 0) 100 * reads_contam / reads_input else 0
      out[[length(out) + 1]] <- c(ps$sid, m, ps$sampler, ps$day, fmt_int(reads_input),
        fmt_int(reads_input), fmt_int(reads_mumu), fmt_int(reads_contam),
        as.character(n_otus), as.character(length(taxa)), fmt_pct(pct))
      tot["reads_input"] <- tot[["reads_input"]] + reads_input
      tot["reads_after_swarm"] <- tot[["reads_after_swarm"]] + reads_input
      tot["reads_after_mumu"] <- tot[["reads_after_mumu"]] + reads_mumu
      tot["reads_after_contaminant_removal"] <- tot[["reads_after_contaminant_removal"]] + reads_contam
      tot["num_otus_final"] <- tot[["num_otus_final"]] + n_otus
    }
  }
  distinct_valid_otus <- sum(disp_cat %in% VALID)
  distinct_valid_taxa <- length(readLines(file.path(D, "Data/supplementary/valid_taxa_full_list.tsv"))) - 1
  out[[length(out) + 1]] <- c("TOTAL", "all", "NA", "NA", fmt_int(tot[["reads_input"]]),
    fmt_int(tot[["reads_after_swarm"]]), fmt_int(tot[["reads_after_mumu"]]),
    fmt_int(tot[["reads_after_contaminant_removal"]]), as.character(distinct_valid_otus),
    as.character(distinct_valid_taxa),
    fmt_pct(100 * tot[["reads_after_contaminant_removal"]] / tot[["reads_input"]]))

  write_rows(out, file.path(D, "manuscript_revision/supplementary/TableS3_read_statistics.tsv"), "\n")
  cat("wrote TableS3_read_statistics.tsv\n")
}

# ============================================================================
## ---- Table S4 (full OTU table) ----  S4_otu_table.py
# ============================================================================
{
  read_fasta <- function(p) {
    seq <- character(0); k <- NULL
    for (ln in readLines(p)) {
      ln <- sub("[ \t\r\n]+$", "", ln)
      if (startsWith(ln, ">")) { k <- strsplit(substring(ln, 2), "\\s+")[[1]][1]; seq[k] <- "" }
      else if (!is.null(k)) seq[k] <- paste0(seq[k], ln)
    }
    seq
  }

  dispDF <- load(file.path(D, "category_analysis/web_blast/master_OTU_disposition_FULL.tsv"))
  dkey <- paste(dispDF$marker, dispDF$OTU, sep = "\x1f")
  disp_idx <- setNames(seq_len(nrow(dispDF)), dkey)

  ntDF <- load(file.path(D, "category_analysis/web_blast/verdict_table_all.tsv"))
  ntkey <- paste(ntDF$marker, ntDF$OTU, sep = "\x1f")
  nt_best <- setNames(ntDF$nt_best_hit, ntkey)
  nt_id <- setNames(ntDF$nt_id, ntkey)

  norm <- function(s) {
    if (is.null(s) || is.na(s)) s <- ""
    w <- strsplit(gsub("_", " ", s), "\\s+")[[1]]
    w <- w[w != ""]
    tolower(paste(head(w, 2), collapse = " "))
  }
  gen1 <- function(s) {
    if (is.null(s) || is.na(s) || s == "") return("")
    w <- strsplit(gsub("_", " ", s), "\\s+")[[1]]
    w <- w[w != ""]
    if (length(w) == 0) "" else tolower(w[1])
  }
  occDF <- load(file.path(D, "manuscript_revision/supplementary/TableS8_occurrence_verification.tsv"))
  occ <- character(0); occ_gen <- character(0)
  for (i in seq_len(nrow(occDF))) {
    occ[norm(occDF$taxon[i])] <- occDF$confirmation[i]
    occ_gen[gen1(occDF$taxon[i])] <- occDF$confirmation[i]
  }

  VERDICT_LABEL <- c(LOCAL_recovered = "recovered_to_local_genus", DB_gap = "database_gap",
                     `100pct_check` = "high_identity_nonlocal", CONTAMINANT_remove = "nt_confirmed_domestic")
  FOLD <- c(recovered_local = "nonlocal_local_congener_missing", excluded = "unassigned",
            ambiguous_genus_no_species_label = "unassigned")
  KEPT_SP <- c("unambiguous_local", "arbitrated_local")
  KEPT_GN <- c("local_ambiguous_genus", "arbitrated_ambiguous_genus", "nonlocal_local_congener_missing")
  # em dash as raw UTF-8 bytes with "unknown" encoding (NOT a UTF-8-marked
  # \u escape): under the C locale, paste() re-encodes UTF-8-marked strings to
  # native and would mangle "\u2014" into literal "<e2>". Raw bytes pass through intact.
  em <- rawToChar(as.raw(c(0xe2, 0x80, 0x94)))
  FATE <- c(domestic = paste0("removed ", em, " domestic"),
            contamination = paste0("removed ", em, " contamination (negative controls)"),
            unambiguous_nonlocal = paste0("removed ", em, " non-local (no local taxon)"),
            nonlocal_ambiguous_genus = paste0("removed ", em, " non-local (no local taxon)"),
            unassigned = paste0("removed ", em, " unassigned / rule-based exclusion"),
            fish = paste0("removed ", em, " fish (off-target)"))

  or_ <- function(...) {
    for (a in list(...)) if (!(is.null(a) || is.na(a) || a == "")) return(a)
    ""
  }
  g <- function(v) if (is.na(v)) "" else v  # value or "" (never NULL from named-vector lookup)

  reported_taxon <- function(m, otu, di) {
    fc <- dispDF$final_category[di]
    fs <- dispDF$final_species[di]
    if (fc != "domestic") return(gsub("_", " ", or_(fs)))
    if (!is.na(dispDF$blast_verdict[di]) && dispDF$blast_verdict[di] == "CONTAMINANT_remove") {
      k <- paste(m, otu, sep = "\x1f")
      nb <- if (!is.na(nt_best[k])) nt_best[[k]] else ""
      return(gsub("_", " ", or_(nb, fs)))
    }
    gsub("_", " ", or_(fs))
  }

  HDR <- c("marker", "OTU", "reads", "midori2_pct_identity", "midori2_query_cov",
           "midori2_bit_score", "kingdom", "phylum", "class", "order", "family",
           "genus", "midori2_species", "arbitrated_label", "classification_category",
           "reblast_verdict", "nt_best_hit", "nt_pct_id", "occurrence_check",
           "reported_taxon", "rank", "ultimate_fate", "sequence")
  out <- list(HDR)
  for (m in c("12S", "16S")) {
    tax <- load(file.path(D, sprintf("Data/derived/%s_taxonomy_arbitrated.tsv", m)))
    seqs <- read_fasta(file.path(D, sprintf("Data/derived/%s_OTU_seqs_curated.fa", m)))
    for (i in seq_len(nrow(tax))) {
      otu <- tax$query_id[i]; k <- paste(m, otu, sep = "\x1f")
      di <- disp_idx[k]
      if (is.na(di)) next
      di <- unname(di)
      fc0 <- dispDF$final_category[di]
      cat_ <- if (!is.na(FOLD[fc0])) FOLD[[fc0]] else fc0
      rep_ <- reported_taxon(m, otu, di)
      rank <- if (cat_ %in% KEPT_SP) "species" else if (cat_ %in% KEPT_GN) "genus" else ""
      fate <- if (cat_ %in% KEPT_SP) paste0("kept ", em, " species")
              else if (cat_ %in% KEPT_GN) paste0("kept ", em, " genus")
              else if (!is.na(FATE[cat_])) FATE[[cat_]] else cat_
      bv <- dispDF$blast_verdict[di]
      reblast <- if (!is.na(bv) && !is.na(VERDICT_LABEL[bv])) VERDICT_LABEL[[bv]] else g(bv)
      ntbh <- if (!is.na(nt_best[k])) nt_best[[k]] else ""
      ntpid <- if (!is.na(nt_id[k])) nt_id[[k]] else ""
      if (cat_ %in% KEPT_SP) {
        occ_check <- { v <- occ[norm(rep_)]; if (is.na(v)) "" else v }
      } else if (cat_ %in% KEPT_GN) {
        gk <- gen1(or_(dispDF$genus_used[di], rep_))
        occ_check <- { v <- occ_gen[gk]; if (is.na(v)) "" else v }
      } else occ_check <- ""
      sq <- if (!is.na(seqs[otu])) seqs[[otu]] else ""
      out[[length(out) + 1]] <- c(m, otu, g(dispDF$reads[di]),
        g(tax$pct_identity[i]), g(tax$query_cov[i]), g(tax$bit_score[i]),
        g(tax$kingdom[i]), g(tax$phylum[i]), g(tax$class[i]), g(tax$order[i]),
        g(tax$family[i]), g(tax$genus[i]), g(tax$species[i]), g(tax$final_species[i]),
        cat_, reblast, ntbh, ntpid, unname(occ_check), rep_, rank, fate, sq)
    }
  }
  write_rows(out, file.path(D, "manuscript_revision/supplementary/TableS4_OTU_table.tsv"), "\r\n")
  cat("wrote TableS4_OTU_table.tsv |", length(out) - 1, "OTUs\n")
}

# ============================================================================
## ---- Table S5 (contamination) ----  S5_contamination.py
# ============================================================================
{
  out <- list(c("marker", "OTU", "final_species", "reads_in_negatives",
                "reads_in_biological", "num_neg_samples", "num_bio_samples",
                "max_reads_per_neg", "removal_reason", "final_decision"))
  for (m in c("12S", "16S")) {
    cr <- load(file.path(D, sprintf("Data/derived/%s_contamination_report.tsv", m)))
    for (i in seq_len(nrow(cr))) {
      if (as.integer(cr$reads_in_negatives[i]) <= 0) next
      fs <- cr$final_species[i]; rr <- cr$removal_reason[i]
      specific <- grepl("_", fs, fixed = TRUE) && !grepl("sp.", fs, fixed = TRUE) &&
                  !grepl("unresolved", fs, fixed = TRUE) && !grepl("(", fs, fixed = TRUE)
      decision <- if (rr %in% c("only_in_negatives", "dominant_in_negatives") && specific)
                    "removed (contamination)"
                  else if (rr == "known_contaminant") "removed (domestic/anthropogenic)"
                  else "kept (sample-dominant / wild taxon)"
      out[[length(out) + 1]] <- c(m, cr$query_id[i], cr$final_species[i],
        cr$reads_in_negatives[i], cr$reads_in_biological[i], cr$num_neg_samples[i],
        cr$num_bio_samples[i], cr$max_reads_per_neg[i], cr$removal_reason[i], decision)
    }
  }
  # sort data rows by -int(reads_in_negatives), stable (ties keep insertion order)
  if (length(out) > 1) {
    body <- out[-1]
    neg <- vapply(body, function(r) as.numeric(r[4]), numeric(1))
    ord <- order(-neg, method = "radix")
    out <- c(out[1], body[ord])
  }
  write_rows(out, file.path(D, "manuscript_revision/supplementary/TableS5_contamination.tsv"), "\r\n")
  cat("wrote TableS5_contamination.tsv |", length(out) - 1, "OTUs seen in negatives\n")
}

# ============================================================================
## ---- Table S6 (taxa + camera) ----  S6_taxa_camera.py
# ============================================================================
{
  taxa <- load(file.path(D, "Data/supplementary/valid_taxa_full_list.tsv"))
  fig3 <- load(file.path(D, "manuscript_revision/figures/fig3_detection_data.tsv"))
  cam_yes <- unique(fig3$taxon[fig3$camera == "TRUE"])
  ord <- order(taxa$class, taxa$order, taxa$taxon, method = "radix")
  taxa <- taxa[ord, , drop = FALSE]
  out <- list(c("taxon", "rank", "class", "order", "family", "marker_source",
                "total_reads", "n_samples", "airborne_eDNA", "camera_trap"))
  for (i in seq_len(nrow(taxa))) {
    cam <- if (taxa$taxon[i] %in% cam_yes) "yes" else "no"
    out[[length(out) + 1]] <- c(taxa$taxon[i], taxa$rank[i], taxa$class[i],
      taxa$order[i], taxa$family[i], taxa$markers[i], taxa$reads[i],
      taxa$n_samples[i], "yes", cam)
  }
  write_rows(out, file.path(D, "manuscript_revision/supplementary/TableS6_taxa_camera.tsv"), "\r\n")
  nc <- sum(vapply(out[-1], function(r) r[10] == "yes", logical(1)))
  cat("wrote TableS6_taxa_camera.tsv |", length(out) - 1, "valid taxa | camera-detected:", nc, "\n")
}
