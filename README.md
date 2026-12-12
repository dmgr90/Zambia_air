# Airborne eDNA monitoring of terrestrial vertebrates, Luangwa Valley, Zambia

Code and input files for the airborne environmental DNA (eDNA) metabarcoding workflow used in:

> Gygax D, Ramirez S, Riffel M, Ludwigs J-D, Zulu G, Riffel T, Roger F, Urban L.
> **Monitoring terrestrial vertebrates with airborne DNA in the Luangwa Valley, Zambia.**
> *PeerJ* (accepted, 2026). Preprint: bioRxiv, https://doi.org/10.64898/2026.03.11.711018

Code authors: Daniel Gygax and Fabian Roger.

Air was sampled for 24 h per deployment with portable air eDNA samplers (DNAir AG) in Luambe National Park, Zambia, in July 2025. DNA was extracted, amplified with two vertebrate markers (12S-V5, Riaz et al. 2011; 16Smam, Taylor 1996), multiplexed with 9 bp tagged primers and sequenced on a MinION Mk1D (SQK-LSK114) in a mobile laboratory set up on site; the data were analysed on a laptop in camp. This repository takes the workflow from basecalled reads to the taxon tables, detection statistics, figures and supplementary tables in the manuscript.

Archived copies of code, inputs and the on-site airborne DNA protocol: Zenodo, https://doi.org/10.5281/zenodo.21679755

## Repository layout

```
code/                      the pipeline, stages 00 to 06 (run in order)
Data/
  derived/                 inputs and intermediates of stages 00 to 06, one copy of each file
  12S/, 16S/               per-marker inputs: pooled non-chimeric uniques (input of stage 02);
                           MIDORI2 reference FASTA goes here too (not redistributed)
  supplementary/           occurrence-validation matrix (S7) and the accepted-taxa list
  metadata/                field sample metadata, primer tags, ngsfilter files for demultiplexing
category_analysis/, manuscript_revision/
                           where stages 05 and 06 read and write the OTU disposition, verdicts,
                           figures and supplementary tables (paths as used in the scripts)
results/                   final OTU x sample read matrices per marker (12S_OTU_table.tsv, 16S_OTU_table.tsv)
legacy/                    scripts of the preprint version, superseded (see legacy/README.md)
environment.yml            conda environment (command-line tools and R packages)
```

All intermediate files are included, so any stage can be run on its own from a clean clone: for example stages 03 to 06 reproduce the paper's tables and figures without re-processing the reads. Only the raw Nanopore reads (NCBI SRA, see [Data](#data)) and the MIDORI2 reference FASTA are not in the repository.

## Pipeline

`00 reference DB → 01 demultiplex → 01b filter, dereplicate, remove chimeras → 02 cluster & curate → 03 classify → 04 manual curation → 05 tables & figures → 06 supplementary tables`

Each stage reads the previous stage's outputs. `M` stands for the marker, `12S` or `16S`. Every script has an `INPUT` / `OUTPUT` block in its header naming its files.

| Stage | File | What it does | Main tools |
|---|---|---|---|
| 00 | `00_reference_database.Rmd` | Build curated 12S and 16S reference databases from MIDORI2 (Chordata only, N-filtered), harmonise taxonomy against the GBIF backbone, report coverage of the Zambian species list | `rgbif`, `vsearch --makeudb_usearch` |
| 01 | `01_demultiplexing_filtering.sh` | Remove sub-primer-length reads, demultiplex the 12S and 16S runs by sample tag (indel-tolerant primer matching, Hamming-tolerant tags, up to 2 primer errors) | `obimultiplex` (OBITools4 4.4.0) |
| 01b | `01b_filter_derep_chimera.sh` | Split reads per sample, quality filter (90 to 130 bp, maxEE 0.15), per-sample dereplication with singletons removed, pooled dereplication, UCHIME3 de novo chimera removal; writes the sample-tagged uniques for stage 02 and the read-tracking table for stage 06 | `obidistribute`, `vsearch` 2.28.1 |
| 02 | `02_clustering_and_curation.R` | Swarm clustering (d = 1, fastidious) and mumu/LULU post-clustering curation (min. match 97 %, abundance ratio 3, co-occurrence 1.0); writes per-sample read statistics, the curated OTU table and representative sequences | `swarm` 3.1.0, `vsearch`, `mumu` |
| 03 | `03_taxonomic_assignment.R` | Rule-based classification of curated OTUs: vsearch search against the reference database, 10-category decision cascade against the Zambian checklist, NCBI-nt re-BLAST recovery (through the NCBI web BLAST API; the hits used for the paper are shipped in `ncbi_nt_reblast_hits.tsv`, so the step runs offline), occurrence filter, domestic-species and negative-control contamination flags | `vsearch` 2.30.0, `httr` |
| 04 | `04_manual_curations.R` | The only hand-curated step: a short, versioned list of site-specific renames and exclusions (`manual_corrections.tsv`) applied to the stage-03 output | R |
| 05 | `05_tables_and_figures.R` | Figure input tables, Figures 2A to D and 3, species accumulation curves (iNEXT), inputs for stage 06 | R, `iNEXT`, `ggplot2` |
| 06 | `06_supplementary_material.R` | Supplementary Tables S3 to S6 (read tracking, OTU table, contamination, taxa vs camera traps) | R |

Stage 01b was not part of the Zenodo v2 archive; it is the vsearch half of the preprint script `legacy/01_demultiplex_filter_derep.sh`, run for both markers with the parameters reported in the manuscript Methods.

## How to run

1. Clone the repository. The project root is marked by `.here`, so `here::here()` resolves paths from any working directory; the bash stages are run from the root.
2. Create the software environment and install OBITools4:
   ```bash
   conda env create -f environment.yml
   conda activate zambia_air
   # OBITools4 (obimultiplex, obidistribute): https://github.com/metabarcoding/obitools4
   ```
3. To start from the reads, download the per-sample FASTQ files from SRA into `Data/raw/` (see [Data](#data)) and the MIDORI2 FASTA files into `Data/12S/` and `Data/16S/`. To start at stage 02 or later, nothing else is needed.
4. Run the stages in order:
   ```bash
   # from the SRA per-sample reads (already demultiplexed): skip stage 01
   PER_SAMPLE_DIR=Data/raw THREADS=8 ./code/01b_filter_derep_chimera.sh

   # from the original pooled Nanopore runs: stage 01, then 01b
   IN12=Data/raw/12S_reads.fastq.gz IN16=Data/raw/16S_reads.fastq.gz \
   CSV12=Data/metadata/vert12sv5_ngsfilter.csv CSV16=Data/metadata/mamm16_ngsfilter.csv \
   RUNDIR=Data/demultiplex THREADS=8 ./code/01_demultiplexing_filtering.sh
   RUNDIR=Data/demultiplex THREADS=8 ./code/01b_filter_derep_chimera.sh
   ```
   ```r
   rmarkdown::render("code/00_reference_database.Rmd")
   source("code/02_clustering_and_curation.R")
   source("code/03_taxonomic_assignment.R")
   source("code/04_manual_curations.R")
   source("code/05_tables_and_figures.R")
   source("code/06_supplementary_material.R")
   ```
   Stage 03 needs the vsearch index `Data/derived/refdb_<M>_gbif.udb`; stage 00 builds it, or build it once from the included FASTA: `vsearch --makeudb_usearch Data/derived/refdb_12S_gbif.fa --output Data/derived/refdb_12S_gbif.udb` (same for 16S).

## Data

Sequencing reads: NCBI BioProject [PRJNA1435361](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1435361) (29 BioSamples SAMN56444883 to SAMN56444911; 58 runs SRR37567460 to SRR37567517, one per sample and marker). Reads were basecalled with Dorado v1.0.2 (model `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, minimum Q10). The SRA deposit holds the reads **already demultiplexed per sample and marker**, i.e. the output of stage 01. To reproduce from SRA, download the per-sample files, name them `<M>_<sample>.fastq.gz` (e.g. `12S_A_1_1.fastq.gz`) and start at stage 01b with `PER_SAMPLE_DIR` pointing at that directory; stage 01 is only needed for the original pooled Nanopore runs.

Reference database: MIDORI2 `LONGEST_NUC_GB269` (GenBank release 269, https://www.reference-midori.info), filtered to Chordata and cleaned of sequences with more than ten or more than 5 % ambiguous bases, taxonomy harmonised against the GBIF Backbone Taxonomy. The curated databases produced by stage 00 (`Data/derived/refdb_<M>_gbif.fa`, `refdb_<M>_taxonomy.tsv`) are included.

Files in `Data/metadata/`:

| File | Content |
|---|---|
| `field_sample_metadata.tsv` | Sample metadata: date, sampler, coordinates, orientation, sample type, site |
| `primer_tags.tsv` | 9 bp sample tag per sample and marker (symmetrical tags, Barcode Generator) |
| `vert12sv5_ngsfilter.csv`, `mamm16_ngsfilter.csv` | obimultiplex sample descriptions (sample, tag, primer sequences) built from `primer_tags.tsv` |

Occurrence records: the GBIF and eBird records used for the occurrence validation were obtained from GBIF.org as one occurrence download, https://doi.org/10.15468/dl.fwv9cu (iNaturalist research-grade records are part of GBIF). The per-taxon support derived from them (record counts for Luambe National Park and the Luangwa Valley, plus field observations, literature and the 2013 Luambe and Luangwa Valley checklists) is `Data/supplementary/S7_occurrence_validation_154.tsv`, which stage 05 reads. The step from the raw download to the per-taxon counts was done outside the scripts; the download itself is not redistributed here. Taxonomic names are harmonised against the GBIF Backbone Taxonomy live through `rgbif` in stage 00; the harmonised checklist is included as `Data/derived/zambia_species_list_gbif_harmonized.tsv`.

Hand-curated inputs in `Data/derived/`: `zambia_species_list.tsv` (Zambian terrestrial vertebrate checklist), `domestic_species_list.tsv` (livestock, pets, human), `occurrence_validated_taxa.tsv` (taxa with occurrence support in the study region), `manual_corrections.tsv` (stage-04 renames and exclusions), `metadata_samples.tsv` (sample table with negative-control flags), `Supplementary Data 1.xlsx` (camera-trap detections), and `Data/supplementary/S7_occurrence_validation_154.tsv` (occurrence support per taxon: GBIF, eBird, iNaturalist, field observations, literature).

## Software versions

| Tool | Version | Stage |
|---|---|---|
| Dorado | 1.0.2 (`dna_r10.4.1_e8.2_400bps_sup@v4.3.0`) | basecalling, before 01 |
| OBITools4 | 4.4.0 | 01, 01b |
| vsearch | 2.28.1 (filtering, dereplication, chimeras), 2.30.0 (taxonomic assignment) | 01b, 02, 03 |
| Swarm | 3.1.0 (fastidious) | 02 |
| mumu | version not recorded | 02 |
| NCBI BLAST (web service, blastn vs nt) | BLAST+ 2.15.0 at the time of the analysis | 03 (cached results included) |

Community analyses reported in the paper (Jaccard PCoA, PERMANOVA with vegan 2.7-1) are not part of these scripts. The pipeline was run on a laptop (16 GB RAM, Intel Core i7) in the field camp; no cluster is needed.

## Citation

If you use this code or data, please cite the manuscript above (`CITATION.cff` has the metadata).

## License

MIT, see `LICENSE`.

## Contact

Daniel Gygax, dgygax90@gmail.com
