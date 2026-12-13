#!/usr/bin/env Rscript
# =============================================================================
# 05 · TABLES AND FIGURES (single script)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
#   Part 1: build figure/plot input tables from stage 03/04 output
#   Part 2: render Figures 2A-D, 3, and the supplementary accumulation curves
#   Part 3: build the supplementary inputs (full OTU disposition, cluster_reads, TableS8)
# Run after 04. Feeds 06 (supplementary tables).
#
# INPUT  (Data/derived/, per marker M in {12S,16S})
#   <M>_otu_classification.tsv, <M>_OTU_table_curated.tsv   (stage 03 / 02)
#   refdb_<M>_taxonomy.tsv, manual_corrections.tsv, metadata_samples.tsv
#   occurrence_validated_taxa.tsv, S7_occurrence_validation_154.tsv
#   Supplementary Data 1.xlsx (camera-trap detections)
# TOOL   R (iNEXT, ggplot2, svglite)
# OUTPUT
#   figure inputs: valid_taxa_full_list.tsv, plot_taxon_by_sample.tsv, master_OTU_disposition.tsv
#   figures (PDF + SVG): Figure2A-D, Figure3_reduced/full_supp, SuppFig_accumulation_*
#   supplementary inputs: master_OTU_disposition_FULL.tsv, cluster_reads.txt, TableS8_*
# =============================================================================

## ==== PART 1 · FIGURE INPUTS (was 05a) ======================================
# Rebuild the three figure-input files from the NEW stage-03/04 outputs, in the EXACT
# formats the existing 05 figure code expects. Backs up the old ones.
suppressMessages({library(readr);library(dplyr);library(stringr);library(tidyr)})
setwd(here::here())   # project root
GEN<-c("local_ambiguous_genus","arbitrated_ambiguous_genus","nonlocal_local_congener_missing")
PREC<-c("unambiguous_local","arbitrated_local","local_ambiguous_genus","arbitrated_ambiguous_genus","nonlocal_local_congener_missing")
ren<-read_tsv("Data/derived/manual_corrections.tsv",show_col_types=FALSE)%>%filter(action=="rename");rmap<-setNames(ren$new_value,ren$taxon)
meta<-read_tsv("Data/derived/metadata_samples.tsv",show_col_types=FALSE);negbase<-meta$sample_id[meta$is_negative_control%in%c(TRUE,"TRUE")]
rt<-bind_rows(lapply(c("12S","16S"),function(m) read_tsv(sprintf("Data/derived/refdb_%s_taxonomy.tsv",m),show_col_types=FALSE)))
# reptiles are stored in the ref DB as class Squamata/Crocodylia with NA order; the figures expect
# class = Reptilia and order = Squamata/Crocodylia (as in the original valid_taxa list).
gcl<-rt%>%filter(!is.na(genus))%>%mutate(
    is_rept = class %in% c("Squamata","Crocodylia","Testudines","Lepidosauria","Rhynchocephalia"),
    cl  = case_when(class=="Amphibia"~"Amphibia",class=="Aves"~"Aves",class=="Mammalia"~"Mammalia",is_rept~"Reptilia",TRUE~as.character(class)),
    order = case_when(is_rept~class, !is.na(order)~order, TRUE~NA_character_))%>%
  distinct(genus,cl,order,family)%>%group_by(genus)%>%slice(1)%>%ungroup()

reads<-bind_rows(lapply(c("12S","16S"),function(m){w<-read_tsv(sprintf("Data/derived/%s_OTU_table_curated.tsv",m),col_types=cols(marker="c",sample="c",.default="d"));o<-setdiff(names(w),c("marker","sample"));tibble(marker=m,query_id=o,tot=as.numeric(colSums(w[o],na.rm=TRUE)))}))
oc<-bind_rows(lapply(c("12S","16S"),function(m) read_tsv(sprintf("Data/derived/%s_otu_classification.tsv",m),col_types=cols(.default="c"))))
acc<-oc%>%filter(occurrence_supported=="TRUE",is_fish!="TRUE",is_contaminant_otu!="TRUE")%>%
  mutate(fs=ifelse(final_species%in%names(rmap),rmap[final_species],final_species),rank=if_else(assignment_category%in%GEN,"genus","species"),
         g=str_extract(fs,"^[^_ ]+"),taxon=if_else(rank=="species",fs,g),prec=match(assignment_category,PREC))
sg<-unique(acc$g[acc$rank=="species"]);acc<-acc%>%filter(!(rank=="genus"&g%in%sg))%>%left_join(reads,by=c("marker","query_id"))

# ---- per-taxon x base_sample reads ----
long<-bind_rows(lapply(c("12S","16S"),function(m){w<-read_tsv(sprintf("Data/derived/%s_OTU_table_curated.tsv",m),col_types=cols(marker="c",sample="c",.default="d"));w%>%pivot_longer(-c(marker,sample),names_to="query_id",values_to="n")%>%filter(n>0)%>%mutate(marker=m,base=str_remove(sample,"^1[26]S_"))}))%>%
  filter(!(base%in%negbase),grepl("^A_[0-9]+_[0-9]+$",base))%>%inner_join(acc%>%select(marker,query_id,taxon),by=c("marker","query_id"))
BS<-sort(unique(long$base)); BS<-BS[order(as.integer(str_split_fixed(BS,"_",3)[,3]),as.integer(str_split_fixed(BS,"_",3)[,2]))]

# ---- per-taxon summary ----
tx<-acc%>%group_by(taxon,rank,g)%>%summarise(markers=paste(sort(unique(marker)),collapse="+"),reads=sum(tot,na.rm=TRUE),cat=PREC[min(prec)],.groups="drop")%>%
  left_join(gcl%>%rename(class=cl),by=c("g"="genus"))
nsamp<-long%>%group_by(taxon)%>%summarise(n_samples=n_distinct(base),.groups="drop")
tx<-tx%>%left_join(nsamp,by="taxon")%>%mutate(n_samples=coalesce(n_samples,0L),class=coalesce(class,"Unknown"),order=coalesce(order,"Unknown"),family=coalesce(family,"Unknown"))

# ---- 1) valid_taxa_full_list.tsv (taxon: species underscore, genus bare) ----
vt<-tx%>%transmute(rank,taxon,class,order,family,markers,reads,n_samples,category=cat)%>%arrange(class,order,family,taxon)
dir.create("Data/supplementary",showWarnings=FALSE,recursive=TRUE)
if(file.exists("Data/supplementary/valid_taxa_full_list.tsv")) file.copy("Data/supplementary/valid_taxa_full_list.tsv","Data/supplementary/valid_taxa_full_list.PRE137.bak",overwrite=TRUE)
write_tsv(vt,"Data/supplementary/valid_taxa_full_list.tsv")

# ---- 2) plot_taxon_by_sample.tsv (taxon LABEL: species underscore, genus "Genus sp.") ----
lab_of<-function(rank,taxon,g) if_else(rank=="species",taxon,paste0(g," sp."))
mat<-long%>%left_join(reads%>%rename(rr=tot),by=c("marker","query_id"))%>%
  group_by(taxon,base)%>%summarise(r=sum(rr,na.rm=TRUE),.groups="drop")%>%
  pivot_wider(names_from=base,values_from=r,values_fill=0)
for(b in setdiff(BS,names(mat))) mat[[b]]<-0
pts<-tx%>%transmute(taxon,label=lab_of(rank,taxon,g),rank,tier="Tier1",markers,total_reads=reads,n_samples)%>%
  left_join(mat,by="taxon")%>%mutate(across(all_of(BS),~coalesce(.,0)))%>%
  transmute(taxon=label,rank,tier,markers,total_reads,n_samples,across(all_of(BS)))
dir.create("Data/plot_ready",showWarnings=FALSE,recursive=TRUE)
if(file.exists("Data/plot_ready/plot_taxon_by_sample.tsv")) file.copy("Data/plot_ready/plot_taxon_by_sample.tsv","Data/plot_ready/plot_taxon_by_sample.PRE137.bak",overwrite=TRUE)
write_tsv(pts,"Data/plot_ready/plot_taxon_by_sample.tsv")

# ---- 3) master_OTU_disposition.tsv (OTU -> taxon; accepted counted OTUs get valid_species/valid_genus) ----
disp<-acc%>%transmute(marker,OTU=query_id,reads=coalesce(tot,0),category=assignment_category,blast_verdict="",
  final_species=if_else(rank=="species",taxon,paste0(g," sp.")),genus_used=g,order=NA_character_,
  disposition=if_else(rank=="species","valid_species","valid_genus"),final_category=assignment_category)
dir.create("Data/derived",showWarnings=FALSE,recursive=TRUE)
if(file.exists("Data/derived/master_OTU_disposition.tsv")) file.copy("Data/derived/master_OTU_disposition.tsv","Data/derived/master_OTU_disposition.PRE137.bak",overwrite=TRUE)
write_tsv(disp,"Data/derived/master_OTU_disposition.tsv")

cat("valid_taxa:",nrow(vt)," | plot_taxon:",nrow(pts)," | disposition rows:",nrow(disp)," | base samples:",length(BS),"\n")
cat("by class:\n");print(vt%>%count(class))
cat("DONE\n")

## ==== PART 2 · FIGURES (was 05b) ============================================
# 05 · MAIN TABLES + FIGURES (language port of four Python scripts, byte-identical behaviour)
# Ported, and RUN, in this order (mirrors the canonical Python pipeline quirk):
#   06_fig3_data.py            -> figures/fig3_detection_data.tsv        [first pass]
#   08_audit.py                -> GBIF backfill of valid_taxa order/family + consistency checks
#   06_fig3_data.py            -> figures/fig3_detection_data.tsv        [re-run after backfill]
#   02_table3_and_numbers.py   -> tables/Table3_results.tsv + numbers/key_numbers.md
#   14_table3.py               -> tables/Table3_results.tsv  (canonical Table 3, runs LAST)
# then sources the four figure R scripts so the whole stage runs as one:
#   09_figure2A.R, 10_figure2BC.R, 11_figure2D.R, 07_figure3.R
#
# Do NOT modify any Python script. Only revision/R/ and normal output paths are touched.
suppressWarnings(suppressMessages({
  library(readr); library(readxl); library(httr); library(jsonlite)
}))

D <- here::here()

## ---- helpers --------------------------------------------------------------
# read a tsv as ALL character, no NA coercion, empty cells kept as "" (== Python csv.DictReader)
load_tsv <- function(p) {
  as.data.frame(readr::read_tsv(p, col_types = readr::cols(.default = "c"),
                                na = character(0), progress = FALSE),
                stringsAsFactors = FALSE, check.names = FALSE)
}
# write pre-joined lines with a chosen EOL, binary (no platform translation)
write_lines_eol <- function(lines, path, eol) {
  con <- file(path, "wb"); on.exit(close(con))
  writeLines(lines, con, sep = eol)
}
# Counter-like: value for key or 0
cget <- function(counter, key) { v <- counter[[key]]; if (is.null(v)) 0L else v }
# "x or ''" python truthiness for an integer count (0 -> "")
or_blank <- function(x) if (identical(as.integer(x), 0L)) "" else as.character(x)
# most_common: order by count desc, ties by first-appearance (Python Counter.most_common)
most_common <- function(v) {
  first_idx <- tapply(seq_along(v), v, min)
  cnt <- table(v)
  keys <- names(cnt)
  ord <- order(-as.integer(cnt), as.integer(first_idx[keys]))
  data.frame(key = keys[ord], n = as.integer(cnt)[ord], stringsAsFactors = FALSE)
}

## ===========================================================================
## 06_fig3_data.py
## ===========================================================================
run_fig3_data <- function() {
  taxa <- load_tsv(file.path(D, "Data/supplementary/valid_taxa_full_list.tsv"))
  disp <- load_tsv(file.path(D, "Data/derived/master_OTU_disposition.tsv"))
  VALID <- c("valid_species","valid_genus","valid_genus_dbgap","valid_genus_recovered","genus_family")
  sp_taxa <- taxa$taxon[taxa$rank == "species"]
  gn_taxa <- taxa$taxon[taxa$rank == "genus"]
  plot_label <- function(rank, taxon) if (rank == "species") taxon else paste0(taxon, " sp.")
  disp_name  <- function(rank, taxon) if (rank == "species") gsub("_", " ", taxon)
                                       else paste0(strsplit(taxon, "_", fixed = TRUE)[[1]][1], " sp.")

  # 1) presence from plot_taxon_by_sample  (label -> set of base_samples with reads>0)
  pmeta <- c("taxon","rank","tier","markers","total_reads","n_samples")
  prows <- load_tsv(file.path(D, "Data/plot_ready/plot_taxon_by_sample.tsv"))
  psamps <- setdiff(names(prows), pmeta)
  present <- list()
  for (i in seq_len(nrow(prows))) {
    vals <- as.character(prows[i, psamps])
    keep <- !(vals %in% c("", "NA")) & suppressWarnings(as.numeric(vals)) > 0
    keep[is.na(keep)] <- FALSE
    present[[prows$taxon[i]]] <- psamps[keep]
  }

  # 2) OTU -> our taxon (label form)
  otu2lab <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(disp))) {
    if (!(disp$disposition[i] %in% VALID)) next
    if (disp$final_species[i] %in% sp_taxa) {
      otu2lab[[paste(disp$marker[i], disp$OTU[i], sep = "\r")]] <- disp$final_species[i]
    } else if (disp$genus_used[i] %in% gn_taxa) {
      otu2lab[[paste(disp$marker[i], disp$OTU[i], sep = "\r")]] <- paste0(disp$genus_used[i], " sp.")
    }
  }

  # 3) curated OTU tables -> per (label, marker, base_sample) reads
  mreads <- list(`12S` = list(), `16S` = list())
  for (m in c("12S","16S")) {
    rows <- load_tsv(file.path(D, paste0("Data/derived/", m, "_OTU_table_curated.tsv")))
    otucols <- setdiff(names(rows), c("marker","sample"))
    nummat <- suppressWarnings(vapply(rows[otucols], as.numeric, numeric(nrow(rows))))
    nummat[is.na(nummat)] <- 0
    for (ri in seq_len(nrow(rows))) {
      bs <- sub(paste0("^", m, "_"), "", rows$sample[ri])
      if (!grepl("^A_[0-9]+_[0-9]+$", bs)) next
      for (ci in seq_along(otucols)) {
        v <- nummat[ri, ci]
        if (v <= 0) next
        lab <- otu2lab[[paste(m, otucols[ci], sep = "\r")]]
        if (is.null(lab)) next
        cur <- mreads[[m]][[lab]]; if (is.null(cur)) cur <- list()
        prev <- cur[[bs]]; if (is.null(prev)) prev <- 0
        cur[[bs]] <- prev + v
        mreads[[m]][[lab]] <- cur
      }
    }
  }

  base_samples <- psamps[order(vapply(strsplit(psamps, "_"), function(x) as.integer(x[3]), 0L),
                               vapply(strsplit(psamps, "_"), function(x) as.integer(x[2]), 0L))]

  # camera overlay
  cam <- suppressMessages(read_excel(file.path(D, "Data/derived/Supplementary Data 1.xlsx"),
                                     sheet = "Camera_detection", col_names = FALSE, .name_repair = "minimal"))
  cam <- as.data.frame(cam, stringsAsFactors = FALSE, check.names = FALSE)
  chdr <- as.character(unlist(cam[1, ]))
  cam_det <- list()
  for (ri in 2:nrow(cam)) {
    sp <- cam[[1]][ri]
    if (is.na(sp) || !nzchar(as.character(sp))) next
    sp <- as.character(sp)
    for (j in 2:ncol(cam)) {
      val <- cam[[j]][ri]
      if (!is.na(val) && toupper(trimws(as.character(val))) %in% c("TRUE","1","YES")) {
        mo <- regmatches(as.character(chdr[j]), regexec("^Day\\s+(\\d+)\\.(\\d+)", as.character(chdr[j])))[[1]]
        if (length(mo) == 3) {
          key <- paste0("A_", mo[3], "_", mo[2])
          cam_det[[trimws(sp)]] <- unique(c(cam_det[[trimws(sp)]], key))
        }
      }
    }
  }

  out <- vector("list", 0L); k <- 0L
  for (i in seq_len(nrow(taxa))) {
    rank <- taxa$rank[i]; taxon <- taxa$taxon[i]
    lab <- plot_label(rank, taxon); dn <- disp_name(rank, taxon)
    pres <- present[[lab]]; if (is.null(pres)) pres <- character(0)
    camset <- unique(c(cam_det[[dn]], cam_det[[gsub("_", " ", taxon)]]))
    markers <- taxa$markers[i]
    for (bs in base_samples) {
      if (bs %in% pres) {
        h12 <- { v <- mreads[["12S"]][[lab]][[bs]]; !is.null(v) && v > 0 }
        h16 <- { v <- mreads[["16S"]][[lab]][[bs]]; !is.null(v) && v > 0 }
        if (!(h12 || h16)) {
          h12 <- grepl("12S", markers, fixed = TRUE)
          h16 <- grepl("16S", markers, fixed = TRUE) && !h12
        }
        code <- if (h12 && h16) "2" else if (h12) "0" else "1"
      } else code <- ""
      sampler <- strsplit(bs, "_")[[1]][2]; day <- strsplit(bs, "_")[[1]][3]
      k <- k + 1L
      out[[k]] <- c(taxon, dn, taxa$class[i], taxa$order[i], taxa$family[i], bs,
                    as.character(as.integer(sampler)), as.character(as.integer(day)),
                    code, if (bs %in% camset) "TRUE" else "FALSE", taxa$reads[i], taxa$n_samples[i])
    }
  }

  # CAMERA-ONLY species (camera yes, eDNA no)
  edna_disp <- unique(c(vapply(seq_len(nrow(taxa)), function(i) disp_name(taxa$rank[i], taxa$taxon[i]), ""),
                        gsub("_", " ", taxa$taxon)))
  edna_gen <- unique(vapply(strsplit(taxa$taxon, "_", fixed = TRUE), `[`, "", 1))
  CAMERA_ONLY_TAX <- list("Coracias caudatus" = c("Aves","Coraciiformes","Coraciidae"))
  for (sp in sort(names(cam_det))) {
    camset <- cam_det[[sp]]
    if (sp %in% edna_disp || strsplit(sp, " ")[[1]][1] %in% edna_gen) next
    cof <- CAMERA_ONLY_TAX[[sp]]; if (is.null(cof)) cof <- c("Aves","Unknown","Unknown")
    for (bs in base_samples) {
      sampler <- strsplit(bs, "_")[[1]][2]; day <- strsplit(bs, "_")[[1]][3]
      k <- k + 1L
      out[[k]] <- c(gsub(" ", "_", sp), sp, cof[1], cof[2], cof[3], bs,
                    as.character(as.integer(sampler)), as.character(as.integer(day)),
                    "", if (bs %in% camset) "TRUE" else "FALSE", "0", "0")
    }
    cat("added camera-only species:", sp, "\n")
  }

  hdr <- c("taxon","display","class","order","family","base_sample","sampler","day","code","camera","total_reads","n_samples")
  body <- vapply(out, function(r) paste(r, collapse = "\t"), "")
  write_lines_eol(c(paste(hdr, collapse = "\t"), body),
                  file.path(D, "Data/derived/figures/fig3_detection_data.tsv"), "\r\n")

  ndet <- length(unique(vapply(out, function(r) if (r[9] != "") paste(r[1], r[6], sep = "\r") else NA_character_, "")))
  codes <- vapply(out, function(r) r[9], ""); codes <- codes[codes != ""]
  cd <- table(codes)
  cat("taxa:", nrow(taxa), "| detections:", sum(!is.na(unique(vapply(out, function(r) if (r[9] != "") paste(r[1], r[6]) else NA_character_, "")))),
      "| code dist:", paste(sprintf("%s: %d", names(cd), as.integer(cd)), collapse = ", "), "\n")
  invisible(NULL)
}

run_fig3_data()

## ===========================================================================
## FIGURE — merged from 09_figure2A.R
## ===========================================================================
suppressMessages({library(readr);library(dplyr);library(ggplot2);library(svglite)})
D <- here::here()
vt <- read_tsv(file.path(D,"Data/supplementary/valid_taxa_full_list.tsv"),show_col_types=FALSE)

# counts: taxa per order (reptiles shown by their orders: Squamata, Crocodylia)
order_counts <- vt %>%
  group_by(class, order) %>% summarise(n_species=n(), .groups="drop") %>%
  rename(ClassName=class, OrderName=order)
cat("Taxa per order (FIGURE 2A):\n"); print(as.data.frame(order_counts))
cat("TOTAL:", sum(order_counts$n_species), "across", nrow(order_counts), "class-order rows\n")

class_levels <- c("Amphibia","Aves","Mammalia","Reptilia")
order_counts <- order_counts %>% mutate(ClassName=factor(ClassName,levels=class_levels))
plot_df <- order_counts %>% arrange(ClassName, desc(n_species), OrderName) %>%
  mutate(y_id=paste0(as.character(ClassName),"||",OrderName), x=" ")
y_levels <- plot_df$y_id
plot_df <- plot_df %>% mutate(y_id=factor(y_id, levels=rev(y_levels)))
label_map <- setNames(sub("^.*\\|\\|","",y_levels), y_levels)
legend_breaks <- pretty(plot_df$n_species, n=6)

FONT <- "Helvetica"  # metric-identical to Arial; renders in pdf + svg + png

base_theme <- theme_minimal(base_size=18) +
  theme(text=element_text(family=FONT, face="bold"),
        plot.title=element_text(hjust=0.5, size=28),
        panel.grid=element_blank(),
        axis.text.y=element_text(hjust=0, size=20),
        axis.text.x=element_blank(), axis.ticks=element_blank(),
        plot.margin=margin(t=12,r=38,b=14,l=12),
        legend.title=element_text(size=18), legend.text=element_text(size=16))

fig_2a <- ggplot(plot_df, aes(x=x, y=y_id, fill=n_species)) +
  geom_tile(color="white", linewidth=0.35) +
  scale_y_discrete(labels=label_map) +
  scale_fill_viridis_c(option="viridis", limits=c(0,max(plot_df$n_species)), breaks=legend_breaks) +
  labs(title="Figure 2A: Vertebrate Species by Order", x=NULL, y=NULL, fill="Number of species") +
  coord_fixed(ratio=1, clip="off") + base_theme +
  theme(legend.position="bottom", legend.direction="horizontal") +
  guides(fill=guide_colorbar(title.position="top", title.hjust=0.5, frame.colour="black",
        frame.linewidth=0.9, ticks.colour="black", ticks=TRUE,
        barwidth=unit(0.72,"npc"), barheight=unit(0.55,"cm")))

n_rows <- nlevels(plot_df$y_id); plot_h <- max(8.8, n_rows*0.38)+1.6; plot_w <- 10.5
ggsave(file.path(D,"Data/derived/figures/Figure2A.svg"), fig_2a, width=plot_w, height=plot_h, device=svglite::svglite, bg="white")
ggsave(file.path(D,"Data/derived/figures/Figure2A.pdf"), fig_2a, width=plot_w, height=plot_h, bg="white")
ggsave(file.path(D,"Data/derived/figures/Figure2A.png"), fig_2a, width=plot_w, height=plot_h, dpi=170, bg="white")
cat("Figure 2A saved (font:",FONT,"). rows:", n_rows, "\n")

## ===========================================================================
## FIGURE — merged from 10_figure2BC.R
## ===========================================================================
suppressMessages({library(readr);library(dplyr);library(tidyr);library(stringr);library(ggplot2);library(iNEXT);library(readxl);library(svglite)})
D <- here::here(); FIG <- file.path(D,"Data/derived/figures"); FONT<-"Helvetica"

get_coverage_richness <- function(inc, tc=0.98, cl=0.95)
  estimateD(inc, datatype="incidence_freq", base="coverage", level=tc, q=0, conf=cl) %>% filter(Order.q==0)
make_labels <- function(io, cov, conf_label="95%", x_pad=0.06, x_step=0.05, lab_gap=0.10, yj=0.03){
  ce <- io$iNextEst$size_based %>% filter(Order.q==0) %>% group_by(Assemblage) %>%
    slice_max(t,n=1,with_ties=FALSE) %>% ungroup() %>% transmute(Assemblage, x_end=t, y_end=qD)
  xs <- diff(range(io$iNextEst$size_based$t,na.rm=TRUE)); ys <- diff(range(io$iNextEst$size_based$qD,na.rm=TRUE))
  if(!is.finite(xs)||xs==0) xs<-1; if(!is.finite(ys)||ys==0) ys<-1
  ce %>% left_join(cov %>% transmute(Assemblage, qD_mean=qD, qD_lcl=qD.LCL, qD_ucl=qD.UCL), by="Assemblage") %>%
    arrange(desc(qD_mean),Assemblage) %>% mutate(rank_id=row_number(),
      x_point=x_end+xs*(x_pad+(rank_id-1)*x_step), y_point=qD_mean, x_label=x_point+xs*lab_gap,
      y_label=y_point+(rank_id-(n()+1)/2)*ys*yj,
      label_text=paste0(Assemblage,": ",sprintf("%.1f",qD_mean)," (",conf_label," CI ",sprintf("%.1f",qD_lcl),"-",sprintf("%.1f",qD_ucl),")"))
}

# eDNA long (146, from decontaminated plot table)
meta <- c("taxon","rank","tier","markers","total_reads","n_samples")
pt <- read_tsv(file.path(D,"Data/plot_ready/plot_taxon_by_sample.tsv"),show_col_types=FALSE)
samps <- setdiff(names(pt),meta)
edna <- pt %>% select(taxon,all_of(samps)) %>% pivot_longer(-taxon,names_to="s",values_to="r") %>%
  mutate(r=suppressWarnings(as.numeric(r))) %>% filter(!is.na(r),r>0) %>%
  mutate(sampler=as.integer(str_split_fixed(s,"_",3)[,2]), day=as.integer(str_split_fixed(s,"_",3)[,3]))
# camera long (strict species)
cam <- read_excel(file.path(D,"Data/derived/Supplementary Data 1.xlsx"),sheet="Camera_detection",col_types="text")
caml <- cam %>% pivot_longer(-Species,names_to="dc",values_to="det") %>%
  filter(toupper(trimws(det)) %in% c("TRUE","1","YES"), !str_detect(Species,"\\bsp\\.?\\b")) %>%
  mutate(day=as.integer(str_extract(dc,"(?<=Day )\\d+")), sampler=as.integer(str_extract(dc,"(?<=\\.)\\d+$")))

build <- function(unit){ # unit = "day" or "sampler"
  Te <- if(unit=="day") 4 else 6
  ef <- edna %>% group_by(taxon) %>% summarise(f=n_distinct(.data[[unit]]),.groups="drop") %>% filter(f>0) %>% pull(f)
  cf <- caml %>% group_by(Species) %>% summarise(f=n_distinct(.data[[unit]]),.groups="drop") %>% filter(f>0) %>% pull(f)
  Tc <- n_distinct(caml[[unit]])
  list(eDNA=c(Te,ef), Camera=c(Tc,cf))
}

make_fig <- function(unit, title, xlab, out){
  inp <- build(unit)
  cov <- get_coverage_richness(inp,0.98,0.95)
  io  <- iNEXT(inp, datatype="incidence_freq", q=0, conf=0.95)
  lab <- make_labels(io, cov)
  bs <- 18
  p <- ggiNEXT(io,type=1) +
    geom_segment(data=lab,aes(x=x_end,xend=x_point,y=y_end,yend=y_point,color=Assemblage),linewidth=0.35,linetype="dashed",inherit.aes=FALSE)+
    geom_errorbar(data=lab,aes(x=x_point,ymin=qD_lcl,ymax=qD_ucl,color=Assemblage),width=0.05,linewidth=0.45,inherit.aes=FALSE)+
    geom_point(data=lab,aes(x=x_point,y=y_point,color=Assemblage),size=2.3,inherit.aes=FALSE)+
    geom_text(data=lab,aes(x=x_label,y=y_label,color=Assemblage,label=label_text),size=4.2,hjust=0,show.legend=FALSE,inherit.aes=FALSE)+
    scale_x_continuous(expand=expansion(mult=c(0.02,0.55)))+
    labs(title=title,x=xlab,y="Species richness")+
    theme_classic(base_size=bs)+
    theme(text=element_text(family=FONT), legend.position="top",
          plot.title=element_text(size=bs*1.1,face="bold",hjust=0),
          axis.title=element_text(size=bs), axis.text=element_text(size=bs*0.9))
  ggsave(file.path(FIG,paste0(out,".svg")),p,width=8,height=5,device=svglite::svglite,bg="white")
  ggsave(file.path(FIG,paste0(out,".pdf")),p,width=8,height=5,bg="white")
  ggsave(file.path(FIG,paste0(out,".png")),p,width=8,height=5,dpi=200,bg="white")
  cat(out,": eDNA richness@98% =",round(cov$qD[cov$Assemblage=="eDNA"],1),
      "| camera =",round(cov$qD[cov$Assemblage=="Camera"],1),
      "| eDNA n=",length(inp$eDNA)-1,"camera n=",length(inp$Camera)-1,"\n")
}
make_fig("day","Figure 2B: Species Accumulation by Sampling Day","Number of sampling days","Figure2B_accumulation_days")
make_fig("sampler","Figure 2C: Species Accumulation by Sampler","Number of samplers","Figure2C_accumulation_samplers")

## ---- Supplementary accumulation curves: one line per sampler / per day ------
# Reuses edna, get_coverage_richness(), make_labels(), FIG and FONT defined above.
supp_input <- function(mode){ # "sampler": 6 curves over T=4 days | "day": 4 curves over T=6 samplers
  # NB: use .env for the loop variable — edna has a column named `s`, so a bare `s` in filter()
  # would resolve to that column, not the loop value.
  inp <- list()
  if(mode=="sampler"){ for(sm in sort(unique(edna$sampler))){
    f <- edna %>% filter(sampler==.env$sm) %>% group_by(taxon) %>% summarise(f=n_distinct(day),.groups="drop") %>% filter(f>0) %>% pull(f)
    inp[[paste0("Sampler_",sm)]] <- c(4,f) }
  } else { for(dy in sort(unique(edna$day))){
    f <- edna %>% filter(day==.env$dy) %>% group_by(taxon) %>% summarise(f=n_distinct(sampler),.groups="drop") %>% filter(f>0) %>% pull(f)
    inp[[paste0("Day_",dy)]] <- c(6,f) } }
  inp
}
supp_fig <- function(mode, title, xlab, out){
  inp <- supp_input(mode)
  io  <- iNEXT(inp, datatype="incidence_freq", q=0, conf=0.95)
  lab <- tryCatch(make_labels(io, get_coverage_richness(inp,0.98,0.95)), error=function(e) NULL)
  p <- ggiNEXT(io,type=1) + scale_x_continuous(expand=expansion(mult=c(0.02,0.60))) +
    labs(title=title,x=xlab,y="Species richness") +
    theme_classic(base_size=12) +
    theme(text=element_text(family=FONT), legend.position="right", legend.title=element_blank(),
          plot.title=element_text(size=12,face="bold",hjust=0))
  if(!is.null(lab)) p <- p +
    geom_segment(data=lab,aes(x=x_end,xend=x_point,y=y_end,yend=y_point,color=Assemblage),linewidth=0.3,linetype="dashed",inherit.aes=FALSE)+
    geom_errorbar(data=lab,aes(x=x_point,ymin=qD_lcl,ymax=qD_ucl,color=Assemblage),width=0.05,linewidth=0.4,inherit.aes=FALSE)+
    geom_point(data=lab,aes(x=x_point,y=y_point,color=Assemblage),size=2,inherit.aes=FALSE)+
    geom_text(data=lab,aes(x=x_label,y=y_label,color=Assemblage,label=label_text),size=2.5,hjust=0,show.legend=FALSE,inherit.aes=FALSE)
  ggsave(file.path(FIG,paste0(out,".svg")),p,width=9,height=5,device=svglite::svglite,bg="white")
  ggsave(file.path(FIG,paste0(out,".pdf")),p,width=9,height=5,bg="white")
  ggsave(file.path(FIG,paste0(out,".png")),p,width=9,height=5,dpi=200,bg="white")
  cat(out,": assemblages=",length(inp),"| coverage labels:",!is.null(lab),"\n")
}
supp_fig("sampler","Supplementary Figure: Species Accumulation by Sampler (per-sampler days)","Number of sampling days","SuppFig_accumulation_per_sampler")
supp_fig("day","Supplementary Figure: Species Accumulation by Day (per-day samplers)","Number of samplers","SuppFig_accumulation_per_day")

## ===========================================================================
## FIGURE — merged from 11_figure2D.R
## ===========================================================================
suppressMessages({library(readr);library(dplyr);library(ggplot2);library(svglite);library(RColorBrewer)})
D <- here::here(); FIG <- file.path(D,"Data/derived/figures"); FONT<-"Helvetica"
vt <- read_tsv(file.path(D,"Data/supplementary/valid_taxa_full_list.tsv"),show_col_types=FALSE) %>%
  mutate(num_samples=as.integer(n_samples),
         class=case_when(class=="Aves"~"Birds", class=="Mammalia"~"Mammals", TRUE~class))
lev <- c("1-4 samples","5-8 samples","9-12 samples","13-16 samples","17-20 samples","21-24 samples")
db <- vt %>% mutate(detection_bin=cut(num_samples, breaks=c(0,4,8,12,16,20,24), labels=lev)) %>%
  group_by(class,detection_bin) %>% summarise(n_taxa=n(),.groups="drop") %>%
  mutate(detection_bin=droplevels(detection_bin))

# 2D-by-class: stacked bar (faithful to original)
f1 <- ggplot(db, aes(x=reorder(class,-n_taxa,FUN=sum), y=n_taxa, fill=detection_bin)) +
  geom_col(position="stack", color="black", linewidth=0.25) +
  scale_fill_brewer(palette="YlOrRd", name="Detection frequency") +
  labs(title="Figure 2D: Species Detection Frequency by Class", x="Vertebrate Class", y="Number of Taxa") +
  theme_classic(base_size=14) +
  theme(text=element_text(family=FONT),
        plot.title=element_text(size=16,face="bold",hjust=0),
        axis.title=element_text(size=15,face="bold"),
        axis.text.x=element_text(size=16,face="bold",angle=30,hjust=1), axis.text.y=element_text(size=16),
        legend.position="top", legend.direction="horizontal", legend.box="vertical", legend.justification="left",
        legend.title=element_text(size=15,face="bold"), legend.text=element_text(size=15),
        plot.margin=margin(t=28,r=18,b=10,l=10)) +
  guides(fill=guide_legend(title.position="top", nrow=2, byrow=TRUE))
ggsave(file.path(FIG,"Figure2D_by_class.svg"),f1,width=6.2,height=9.2,device=svglite::svglite,bg="white")
ggsave(file.path(FIG,"Figure2D_by_class.pdf"),f1,width=6.2,height=9.2,bg="white")
ggsave(file.path(FIG,"Figure2D_by_class.png"),f1,width=6.2,height=9.2,dpi=200,bg="white")

# 2D-overall: histogram (faithful)
f2 <- ggplot(vt, aes(x=num_samples)) +
  geom_histogram(binwidth=1, fill="#08306B", color="black", linewidth=0.25) +
  scale_x_continuous(breaks=c(1,5,10,15,20,24), limits=c(0,25)) +
  labs(title="Overall Species Detection Frequency", x="Number of Samples Detected (max 24)", y="Number of Taxa") +
  theme_classic(base_size=12) +
  theme(text=element_text(family=FONT), plot.title=element_text(size=12,face="bold",hjust=0),
        axis.text=element_text(size=10), plot.margin=margin(10,10,10,10))
ggsave(file.path(FIG,"Figure2D_overall.svg"),f2,width=8.6,height=4.6,device=svglite::svglite,bg="white")
ggsave(file.path(FIG,"Figure2D_overall.pdf"),f2,width=8.6,height=4.6,bg="white")
ggsave(file.path(FIG,"Figure2D_overall.png"),f2,width=8.6,height=4.6,dpi=200,bg="white")

cat("Figure 2D taxa:", nrow(vt), "| max num_samples:", max(vt$num_samples), "\n")
cat("bins used:\n"); print(db %>% group_by(detection_bin) %>% summarise(n=sum(n_taxa)))

## ===========================================================================
## FIGURE — merged from 07_figure3.R
## ===========================================================================
suppressMessages({library(readr);library(dplyr);library(ggplot2);library(stringr);library(forcats)})
D <- here::here()
d <- read_tsv(file.path(D,"Data/derived/figures/fig3_detection_data.tsv"),show_col_types=FALSE) %>%
  mutate(code=as.integer(code))
# column order: by day then sampler; separators after each S6
col_ord <- d %>% distinct(base_sample,sampler,day) %>% arrange(day,sampler)
d$base_sample <- factor(d$base_sample, levels=col_ord$base_sample)
seps <- which(col_ord$sampler==6)+0.5
xlab <- setNames(col_ord$sampler, col_ord$base_sample)

make_plot <- function(df){
  sp_ord <- df %>% distinct(display,class,order,family) %>% arrange(class,order,family,display) %>% pull(display)
  df$display <- factor(df$display, levels=rev(unique(sp_ord)))
  ggplot(df, aes(base_sample, display)) +
    geom_tile(aes(fill=camera), color="grey90", linewidth=0.2) +
    geom_vline(xintercept=seps, color="grey45", linewidth=0.7) +
    geom_point(data=subset(df,!is.na(code)), aes(shape=factor(code)), size=2.1, color="black") +
    scale_fill_manual(values=c(`TRUE`="#CFE8FF",`FALSE`="white"), labels=c(`TRUE`="camera-trap",`FALSE`=""), name="Camera") +
    scale_shape_manual(values=c(`0`=16,`1`=17,`2`=18),
                       labels=c(`0`="12S",`1`="16S",`2`="both"), name="eDNA marker") +
    scale_x_discrete(labels=xlab) +
    labs(x="Sampler within day (S1-S6, repeated over 4 days)", y=NULL) +
    theme_classic(base_size=11) +
    theme(axis.text.y=element_text(face="bold.italic",size=13,hjust=0),
          axis.text.x=element_text(size=12,face="bold"),
          legend.position="top", panel.grid=element_blank())
}

# ---- REDUCED (main Fig 3): top 15 mammals + top 15 birds + all herps + ALL camera-trap species ----
pick <- function(cls,n){
  d %>% filter(class==cls) %>% distinct(taxon,n_samples) %>%
    arrange(desc(as.integer(n_samples))) %>% head(n) %>% pull(taxon)
}
camera_taxa <- d %>% filter(camera=="TRUE") %>% distinct(taxon) %>% pull(taxon)
herps <- d %>% filter(class %in% c("Amphibia","Reptilia")) %>% distinct(taxon) %>% pull(taxon)
force_add <- c("Panthera_leo","Orycteropus_afer","Lycaon_pictus")  # notable carnivores/aardvark shown despite low detection
drop_taxa <- c("Mus_minutoides")
sel <- setdiff(unique(c(pick("Mammalia",15), pick("Aves",15), herps, camera_taxa, force_add)), drop_taxa)
red <- d %>% filter(taxon %in% sel)
cat("camera-trap species (",length(camera_taxa),"):", paste(sort(camera_taxa),collapse=", "), "\n")
cat("camera species ADDED beyond top15+herps:",
    paste(sort(setdiff(camera_taxa, c(pick("Mammalia",15),pick("Aves",15),herps))), collapse=", "), "\n")
p_red <- make_plot(red)
ggsave(file.path(D,"Data/derived/figures/Figure3_reduced.pdf"), p_red, width=8.5, height=9)
ggsave(file.path(D,"Data/derived/figures/Figure3_reduced.svg"), p_red, width=8.5, height=9)
ggsave(file.path(D,"Data/derived/figures/Figure3_reduced.png"), p_red, width=8.5, height=9, dpi=200)

# ---- FULL (supplementary): all 146 ----
p_full <- make_plot(d)
ggsave(file.path(D,"Data/derived/figures/Figure3_full_supp.pdf"), p_full, width=9, height=18, limitsize=FALSE)
ggsave(file.path(D,"Data/derived/figures/Figure3_full_supp.png"), p_full, width=9, height=18, dpi=150, limitsize=FALSE)
ggsave(file.path(D,"Data/derived/figures/Figure3_full_supp.svg"), p_full, width=9, height=18, limitsize=FALSE)

cat("Figure 3 reduced taxa:", n_distinct(red$taxon),
    "| mammals", n_distinct(red$taxon[red$class=="Mammalia"]),
    "birds", n_distinct(red$taxon[red$class=="Aves"]),
    "herps", n_distinct(red$taxon[red$class %in% c("Amphibia","Reptilia")]), "\n")
cat("force-added present:", all(force_add %in% red$taxon), "| Mus_minutoides dropped:", !"Mus_minutoides" %in% red$taxon, "\n")
cat("Full supp taxa:", n_distinct(d$taxon), "\n")

## ==== PART 3 · SUPPLEMENTARY INPUTS (was 05c) ===============================
# Rebuild the three inputs that 06_supplementary_material.R needs, from the NEW
# stage-03/04 outputs, so the existing 06 script can be fed the current data:
#   (A) Data/derived/master_OTU_disposition_FULL.tsv  (ALL OTUs, mapped final_category)
#   (B) Data/derived/cluster_reads.txt        (upstream demux/filter/derep, unchanged by the 03/04 refactor)
#   (C) results/supplementary/TableS8_occurrence_verification.tsv  (137 accepted taxa + tier)
suppressMessages({library(readr);library(dplyr);library(stringr);library(tidyr)})
setwd(here::here())   # project root

MK   <- c("12S","16S")
ACC  <- c("unambiguous_local","arbitrated_local","local_ambiguous_genus",
          "arbitrated_ambiguous_genus","nonlocal_local_congener_missing")
GEN  <- c("local_ambiguous_genus","arbitrated_ambiguous_genus","nonlocal_local_congener_missing")

ren  <- read_tsv("Data/derived/manual_corrections.tsv",show_col_types=FALSE)%>%filter(action=="rename")
rmap <- setNames(ren$new_value,ren$taxon)

# per-OTU total reads (curated tables)
reads <- bind_rows(lapply(MK,function(m){
  w<-read_tsv(sprintf("Data/derived/%s_OTU_table_curated.tsv",m),col_types=cols(marker="c",sample="c",.default="d"))
  o<-setdiff(names(w),c("marker","sample")); tibble(marker=m,query_id=o,reads=as.numeric(colSums(w[o],na.rm=TRUE)))}))

# genus/order from ref taxonomy
rt <- bind_rows(lapply(MK,function(m) read_tsv(sprintf("Data/derived/refdb_%s_taxonomy.tsv",m),show_col_types=FALSE)))%>%
  filter(!is.na(genus))%>%distinct(genus,order)%>%group_by(genus)%>%slice(1)%>%ungroup()

oc <- bind_rows(lapply(MK,function(m) read_tsv(sprintf("Data/derived/%s_otu_classification.tsv",m),col_types=cols(.default="c"))))%>%
  left_join(reads,by=c("marker","query_id"))%>%
  mutate(reads=coalesce(reads,0),
         fs = ifelse(final_species %in% names(rmap), rmap[final_species], final_species),
         genus = str_extract(fs,"^[^_ ]+"),
         occ = occurrence_supported %in% c("TRUE","true"),
         fish= is_fish %in% c("TRUE","true"),
         con = is_contaminant_otu %in% c("TRUE","true"))

# ---- (A) full disposition: map final_category with precedence -------------------
oc <- oc %>% mutate(
  # Mutually-exclusive categories, same precedence as Table 3: an OTU that is both a
  # contaminant and domestic/fish is reported under domestic/fish, NOT contamination.
  final_category = case_when(
    assignment_category=="domestic"                ~ "domestic",
    fish                                           ~ "fish",
    con                                            ~ "contamination",
    assignment_category=="no_reference_match"      ~ "unassigned",
    assignment_category %in% ACC & !occ            ~ "excluded",
    TRUE                                           ~ assignment_category),
  rank = if_else(assignment_category %in% GEN,"genus","species"),
  disposition = case_when(
    final_category %in% ACC & rank=="species" ~ "valid_species",
    final_category %in% ACC & rank=="genus"   ~ "valid_genus",
    TRUE ~ final_category),
  genus_used = genus,
  final_species_out = if_else(final_category %in% ACC & rank=="genus", genus, fs)) %>%
  left_join(rt, by=c("genus"="genus"))

disp <- oc %>% transmute(marker, OTU=query_id, reads, category=assignment_category,
  blast_verdict = if_else(reblast_recovered %in% c("TRUE","true"),"LOCAL_recovered",""),
  final_species = final_species_out, genus_used, order = coalesce(order,""), disposition, final_category)
write_tsv(disp,"Data/derived/master_OTU_disposition_FULL.tsv")
cat("(A) full disposition rows:",nrow(disp),"\n"); print(disp%>%count(final_category)%>%as.data.frame())

# ---- (B) cluster_reads.txt -----------------------------------------------------
# cluster_reads.txt is normally written upstream by stage 01b and shipped in Data/derived/.
# The rebuild below from an earlier TableS3_FULL (a stage-06 output) is only used when that
# file exists; on a clean run stage 06 has not run yet, so the shipped cluster_reads.txt is kept.
if (file.exists("results/supplementary/TableS3_read_statistics_FULL.tsv")) {
  s3 <- read_tsv("results/supplementary/TableS3_read_statistics_FULL.tsv",
                 col_types=cols(.default="c")) %>% filter(sample_id!="TOTAL")
  cl  <- s3 %>% transmute(line = paste(marker, sample_id, demux_amplicons, filtered_reads,
                                       reads_after_derep, reads_after_derep))
  writeLines(cl$line,"Data/derived/cluster_reads.txt")
  cat("(B) cluster_reads.txt lines:",nrow(cl),"\n")
} else {
  cat("(B) cluster_reads.txt: keeping existing Data/derived/cluster_reads.txt\n")
}

# ---- (C) TableS8 occurrence verification (137 accepted taxa + tier) -------------
# S7_154 keys species as "Genus species" (space) and genus-rank as a bare word; valid_taxa uses
# "Genus_species" (underscore) for species and a bare word for genus. Normalise before joining.
vt <- read_tsv("Data/supplementary/valid_taxa_full_list.tsv",show_col_types=FALSE) %>%
  mutate(key = if_else(rank=="species", gsub("_"," ",taxon), taxon))
s7 <- read_tsv("Data/supplementary/S7_occurrence_validation_154.tsv",show_col_types=FALSE)
num <- function(x) coalesce(suppressWarnings(as.integer(x)),0L); yn<-function(x) coalesce(x=="yes",FALSE)
# tier precedence matches the manuscript: Luambe (site) > Literature > Luangwa Valley
s7 <- s7 %>% mutate(
  luambe = num(GBIF_Luambe_n)>0|num(eBird_Luambe_n)>0|num(iNaturalist_Luambe_n)>0|yn(`Field observation`)|yn(`Luambe checklist (2013)`),
  valley = num(GBIF_Luangwa_n)>0|num(eBird_Luangwa_n)>0|yn(`Luangwa Valley checklist (2013)`),
  lit    = !is.na(Literature)&Literature!="",
  onchk  = yn(`Luambe checklist (2013)`),
  tier   = case_when(luambe~"Luambe (site)", lit~"Literature", valley~"Luangwa Valley", TRUE~"unverified")) %>%
  distinct(Taxon, tier, onchk)
ts8 <- vt %>% left_join(s7, by=c("key"="Taxon")) %>%
  mutate(tier  = coalesce(tier,"unverified"),
         onchk = coalesce(onchk,FALSE),
         # Agapornis was accepted on 112 Luambe GBIF records but has no S7_154 row of its own.
         tier  = if_else(taxon=="Agapornis", "Luambe (site)", tier)) %>%
  transmute(taxon, rank, class, order, reads, n_samples,
            on_luambe_checklist=if_else(onchk,"yes","no"), confirmation=tier) %>%
  arrange(class, order, taxon)
if(any(ts8$confirmation=="unverified")) cat("  UNVERIFIED taxa:",paste(ts8$taxon[ts8$confirmation=="unverified"],collapse=", "),"\n")
write_tsv(ts8,"results/supplementary/TableS8_occurrence_verification.tsv")
cat("(C) TableS8 rows:",nrow(ts8),"| tiers:\n"); print(ts8%>%count(confirmation)%>%as.data.frame())
cat("DONE\n")
