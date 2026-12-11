# Airborne eDNA monitoring of terrestrial vertebrates, Luangwa Valley, Zambia

Code and supporting files for the airborne environmental DNA (eDNA) metabarcoding workflow used in:

> Gygax D, Ramirez S, Riffel M, Ludwigs J-D, Zulu G, Riffel T, Roger F, Urban L.
> **Monitoring terrestrial vertebrates with airborne DNA in the Luangwa Valley, Zambia.**
> *PeerJ* (accepted, 2026). Preprint: bioRxiv, https://doi.org/10.64898/2026.03.11.711018

Air was sampled for 24 h per deployment with portable air eDNA samplers (DNAir AG) in Luambe National Park, Zambia, in July 2025. DNA was extracted, amplified with two vertebrate markers (12S rRNA, 16S rRNA), multiplexed with tagged primers and sequenced on a MinION Mk1D (SQK-LSK114) in a mobile laboratory set up on site; the data were analysed on a laptop in camp. This repository takes the workflow from basecalled reads to the taxon tables, detection statistics and figures in the manuscript.

An archived copy of the pipeline, supporting data and the on-site airborne DNA protocol is on Zenodo: https://doi.org/10.5281/zenodo.21679755

## Workflow

The pipeline is split into numbered stages, run in order. Every stage reads from and writes to `Data/derived/` (see [Data](#data)). Stages 03 to 06 are the revised, rule-based version of the analysis (archived on Zenodo as v2, July 2026). The scripts used for the preprint are kept in [`legacy/`](legacy/).

| Stage | File | What it does | Main tools |
|---|---|---|---|
| 00 | `00_reference_database.Rmd` | Build curated 12S and 16S reference databases from MIDORI2 (Chordata only, N-filtered) and harmonise taxonomy against the GBIF backbone; report coverage of the local species list | `rgbif`, `vsearch --makeudb_usearch` |
| 01 | `01_demultiplexing_filtering.sh` | Remove sub-primer-length reads, demultiplex the 12S and 16S Nanopore runs by sample tag (indel-tolerant primer matching, Hamming-tolerant tags, up to 2 primer errors), write a summary | `obimultiplex` (OBITools4 4.4.0) |
| 01b | `01b_filter_derep_chimera.sh` | Split reads per sample, quality filter (90 to 130 bp, maxEE 0.15), per-sample dereplication with singletons removed, pooled dereplication and UCHIME3 de novo chimera removal; writes the sample-tagged unique sequences for stage 02 | `obidistribute`, `vsearch` 2.28.1 |
| 02 | `02_clustering_and_curation.R` | Swarm clustering (d = 1, fastidious) of the dereplicated, chimera-free reads and mumu/LULU post-clustering curation (min. match 97 %, abundance ratio 3, co-occurrence 1.0); writes per-sample read statistics, the curated OTU table and representative sequences | `swarm`, `vsearch`, `mumu` |
| 03 | `03_taxonomic_assignment.R` | Rule-based classification of curated OTUs: vsearch search against the reference database, 10-category decision cascade against the Zambian checklist, NCBI-nt re-BLAST recovery, occurrence filter, domestic-species and negative-control contamination flags | `vsearch`, BLAST+ |
| 04 | `04_manual_curations.R` | The only hand-curated step: a short, versioned list of site-specific renames and exclusions (`manual_corrections.tsv`) applied to the stage-03 output | R |
| 05 | `05_tables_and_figures.R` | Figure input tables, Figures 2A to D and 3, species accumulation curves (iNEXT), supplementary inputs | R, `iNEXT`, `ggplot2` |
| 06 | `06_supplementary_material.R` | Supplementary Tables S3 to S6 (read tracking, OTU table, contamination, taxa vs camera traps) | R |

Stage 01b is the filtering half of the preprint script `legacy/01_demultiplex_filter_derep.sh`, run for both markers with the manuscript parameters; the Zenodo v2 archive did not include it as a separate file.

## How to run

1. Clone the repository and open it as the project root (an RStudio project or `here::here()` resolves paths relative to it).
2. Create the software environment and install OBITools4:
   ```bash
   conda env create -f environment.yml
   conda activate zambia_air
   # OBITools4: https://github.com/metabarcoding/obitools4 (obimultiplex must be on $PATH)
   ```
3. Place the inputs under `Data/` as described below.
4. Run the stages in order:
   ```bash
   # 01: paths are set via environment variables, see header of the script
   IN12=Data/raw/12S_reads.fastq.gz IN16=Data/raw/16S_reads.fastq.gz \
   CSV12=Data/metadata/vert12sv5_ngsfilter.csv CSV16=Data/metadata/mamm16_ngsfilter.csv \
   RUNDIR=Data/demultiplex THREADS=8 ./01_demultiplexing_filtering.sh
   # 01b: reads $RUNDIR from stage 01, writes Data/<marker>/<marker>_pooled.uniques.nochim.fa
   RUNDIR=Data/demultiplex THREADS=8 ./01b_filter_derep_chimera.sh
   ```
   ```r
   rmarkdown::render("00_reference_database.Rmd")
   source("02_clustering_and_curation.R")   # run from the project root
   source("03_taxonomic_assignment.R")
   source("04_manual_curations.R")
   source("05_tables_and_figures.R")
   source("06_supplementary_material.R")
   ```

## Data

```
Data/
├── raw/            raw Nanopore FASTQ per marker            (NCBI SRA, see below)
├── 12S/, 16S/      MIDORI2 reference FASTA files            (https://www.reference-midori.info)
├── metadata/       ngsfilter tag files for demultiplexing   (derived from primer_tags.txt)
└── derived/        inputs and intermediates of stages 00 to 06
```

`Data/` is not tracked in git. The input and intermediary files needed to run stages 03 to 06 without redoing the sequence processing (OTU tables, reference-database outputs, `domestic_species_list.tsv`, `occurrence_validated_taxa.tsv`, `manual_corrections.tsv`, the re-BLAST cache, sample metadata) are in the Zenodo archive under "Input and intermediary files.zip"; unpack it into `Data/derived/`.

Raw sequencing reads are available at NCBI under BioProject [PRJNA1435361](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1435361) (BioSamples SAMN56444883 to SAMN56444911). Reads were basecalled with Dorado v1.0.2 (model `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, minimum Q10) before stage 01.

Supporting files included here:

| File | Content |
|---|---|
| `metadata.txt` | Sample metadata: date, sampler, coordinates, orientation, sample type, site |
| `primer_tags.txt` | Sample-to-tag assignment per marker, used to build the ngsfilter files |
| `ZAMBIA_LIST.txt` | Reference list of vertebrate species expected in the study area |
| `contaminant_list.tsv` | Taxa treated as likely contaminants (human, livestock, poultry, pets) |
| `12S_OTU_seqs_curated.fa`, `16S_OTU_seqs_curated.fa` | Final curated OTU sequences per marker |

## Software

Versions used for the manuscript:

| Tool | Version | Used in |
|---|---|---|
| Dorado | 1.0.2 (`dna_r10.4.1_e8.2_400bps_sup@v4.3.0`) | basecalling, before stage 01 |
| OBITools4 | 4.4.0 | stages 01, 01b (`obimultiplex`, `obidistribute`) |
| vsearch | 2.28.1 (filtering, dereplication, chimeras), 2.30.0 (taxonomic assignment) | stages 01b, 02, 03 |
| Swarm | 3.1.0 (fastidious mode) | stage 02 |
| mumu | see Zenodo archive | stage 02 |
| BLAST+ | 2.15.0 | stage 03, re-BLAST of unassigned OTUs against NCBI nt |
| R packages | listed in `environment.yml`; exact versions in `sessionInfo()` at the end of `00_reference_database.Rmd` | stages 00, 03 to 06 |

OBITools4 is a Go program and is not on conda; install it from https://github.com/metabarcoding/obitools4. The remaining command-line tools and the R packages are in `environment.yml`.

The pipeline was run on a laptop (16 GB RAM, Intel Core i7) in the field camp; no cluster is needed.

Reference database: MIDORI2 `LONGEST_NUC_GB269` (GenBank release 269), filtered to Chordata and cleaned of sequences with more than ten or more than 5 % ambiguous bases, with taxonomy harmonised against the GBIF Backbone Taxonomy. Community analyses reported in the paper (Jaccard PCoA, PERMANOVA with vegan 2.7-1) are not part of these scripts.

## Citation

If you use this code or data, please cite the manuscript above.

## License

MIT, see `LICENSE`.

## Contact

Daniel Gygax, dgygax90@gmail.com
