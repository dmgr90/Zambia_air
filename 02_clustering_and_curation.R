#!/usr/bin/env Rscript
# =============================================================================
# 02 · CLUSTERING & CURATION   (Swarm denoising  +  mumu/LULU curation)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
# WHAT IT DOES  (taxonomy-blind, no manual steps)
#   dereplicated reads --> Swarm (d=1) OTUs --> mumu/LULU curation --> curated OTUs
#
# INPUT  (per marker M in {12S, 16S})
#   Data/<M>/<M>_pooled.uniques.nochim.fa   dereplicated, chimera-free reads;
#                                           headers: <seqid>;size=<N>;sample=<S>
# TOOLS   swarm, vsearch, mumu   (found on $PATH, or set SWARM_PATH / VSEARCH_PATH)
#
# OUTPUT (per marker, written to Data/derived/)
#   <M>_read_stats.tsv         per-sample read totals + low-read QC flag
#   <M>_OTU_table_curated.tsv  curated OTU table  (rows = sample, cols = OTU)
#   <M>_OTU_seqs_curated.fa    representative sequence of each curated OTU
#
# Taxonomy is assigned later, in stage 03.
# =============================================================================
# Biostrings first so the tidyverse verbs (slice/rename/count) are not masked by IRanges.
suppressMessages({library(Biostrings); library(readr); library(dplyr); library(tidyr)
                  library(stringr); library(tibble)})

MARKERS <- c("12S", "16S")
SWARM   <- Sys.getenv("SWARM_PATH",   unset = Sys.which("swarm"))
VSEARCH <- Sys.getenv("VSEARCH_PATH", unset = Sys.which("vsearch"))
# mumu/LULU parameters, tuned for Nanopore error variants (see manuscript Methods):
# minimum_match 97 = merge daughters within 3% of a parent; minimum_ratio 3 = parent
# must be >= 3x more abundant; cooccurrence 1.0 = daughter must co-occur with parent.
MATCH <- 97; RATIO <- 3; COOCC <- 1.0

curate <- function(M) {
  tmp <- tempfile(paste0(M, "_")); dir.create(tmp)
  dir.create("Data/derived", showWarnings = FALSE, recursive = TRUE)

  ## 1. load dereplicated reads -> sample x unique-sequence abundance table -----
  seqs <- readDNAStringSet(file.path("Data", M, paste0(M, "_pooled.uniques.nochim.fa")))
  hdr  <- tibble(h = names(seqs),
                 seq_id = str_extract(h, "^[^;]+"),
                 size   = as.numeric(str_extract(h, "(?<=size=)\\d+")),
                 sample = str_extract(h, "(?<=sample=)[^;]+")) %>% filter(!is.na(sample))
  uniq <- hdr %>% count(sample, seq_id, wt = size, name = "ab") %>%
          pivot_wider(names_from = seq_id, values_from = ab, values_fill = 0) %>%
          column_to_rownames("sample") %>% as.matrix()

  ## 2. per-sample read statistics ---------------------------------------------
  rs <- tibble(marker = M, sample = rownames(uniq),
               total_reads = rowSums(uniq), num_uniques = rowSums(uniq > 0)) %>%
        mutate(qc_flag_low_reads = total_reads < median(total_reads) / 5)
  write_tsv(rs, file.path("Data/derived", paste0(M, "_read_stats.tsv")))

  ## 3. Swarm d=1 --fastidious  (input fasta must be sorted by decreasing size) -
  ab  <- colSums(uniq); ord <- names(sort(ab, decreasing = TRUE))
  s2s <- setNames(as.character(seqs), str_extract(names(seqs), "^[^;]+"))
  fa  <- file.path(tmp, "in.fa")
  writeLines(vapply(ord, function(i) paste0(">", i, ";size=", ab[i], "\n", s2s[i]), character(1)), fa)
  otu <- file.path(tmp, "otu.txt"); seed <- file.path(tmp, "seeds.fa")
  system2(SWARM, c(shQuote(fa), "-d", "1", "--fastidious",
                   "-o", shQuote(otu), "-w", shQuote(seed), "-z"), stdout = FALSE, stderr = FALSE)
  memb <- tibble(line = readLines(otu)) %>% mutate(swarm_otu = paste0("swarm_", row_number())) %>%
          separate_rows(line, sep = " ") %>% mutate(seq_id = str_extract(line, "^[^;]+"))
  seed_of <- memb %>% group_by(swarm_otu) %>% slice(1) %>% ungroup()   # first member = seed

  ## 4. sample x Swarm-OTU table ------------------------------------------------
  s2o   <- setNames(memb$swarm_otu, memb$seq_id)
  swarm <- as_tibble(uniq, rownames = "sample") %>%
           pivot_longer(-sample, names_to = "seq_id", values_to = "n") %>%
           mutate(swarm_otu = s2o[seq_id]) %>%
           group_by(sample, swarm_otu) %>% summarise(n = sum(n), .groups = "drop") %>%
           pivot_wider(names_from = swarm_otu, values_from = n, values_fill = 0)

  ## 5. representative sequences, renamed to their Swarm-OTU id ------------------
  rep <- readDNAStringSet(seed); names(rep) <- str_extract(names(rep), "^[^;]+")
  names(rep) <- setNames(seed_of$swarm_otu, seed_of$seq_id)[names(rep)]

  ## 6. vsearch self-match of the seeds -> match list for mumu ------------------
  cf <- file.path(tmp, "seeds.fa"); writeXStringSet(rep, cf)
  ml <- file.path(tmp, "match.txt")
  system2(VSEARCH, c("--usearch_global", shQuote(cf), "--db", shQuote(cf), "--self",
                     "--id", "0.95", "--query_cov", "0.90", "--iddef", "1",
                     "--userout", shQuote(ml), "--userfields", "query+target+id",
                     "--maxaccepts", "0", "--maxrejects", "128"), stdout = FALSE, stderr = FALSE)

  ## 7. mumu / LULU curation -> merged (curated) OTU table ----------------------
  mo <- file.path(tmp, "mumu_in.tsv")
  swarm %>% pivot_longer(-sample) %>% pivot_wider(names_from = sample, values_from = value) %>%
    rename(OTU_ID = name) %>% write_tsv(mo)
  new <- file.path(tmp, "mumu_out.tsv"); lg <- file.path(tmp, "mumu.log")
  system2("mumu", c("--otu_table", shQuote(mo), "--match_list", shQuote(ml),
                    "--minimum_match", MATCH, "--minimum_ratio", RATIO,
                    "--minimum_relative_cooccurrence", COOCC,
                    "--log", shQuote(lg), "--new_otu_table", shQuote(new)), stdout = FALSE, stderr = FALSE)

  ## 8. write curated OTU table (sample x OTU) + surviving representative seqs ---
  cur     <- read_tsv(new, show_col_types = FALSE)          # OTU_ID + one col per sample
  curated <- cur %>% pivot_longer(-OTU_ID, names_to = "sample", values_to = "n") %>%
             pivot_wider(names_from = OTU_ID, values_from = n) %>%
             mutate(marker = M) %>% relocate(marker, sample)
  write_tsv(curated, file.path("Data/derived", paste0(M, "_OTU_table_curated.tsv")))
  writeXStringSet(rep[cur$OTU_ID], file.path("Data/derived", paste0(M, "_OTU_seqs_curated.fa")))

  cat(sprintf("%s: %d uniques -> %d Swarm OTUs -> %d curated OTUs | %s reads\n",
              M, ncol(uniq), ncol(swarm) - 1, nrow(cur), format(sum(uniq), big.mark = ",")))
}

for (M in MARKERS) curate(M)
