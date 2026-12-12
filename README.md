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
code/               the pipeline, stages 00 to 06 (run in order)
Data/
  derived/          inputs and intermediates of stages 00 to 06, one copy of each file
  12S/, 16S/        per-marker inputs: pooled non-chimeric uniques (input of stage 02);
                    the MIDORI2 reference FASTA goes here too (not redistributed)
  supplementary/    occurrence-validation matrix (S7) and the accepted-taxa list
  metadata/         field sample metadata, primer tags, ngsfilter files for demultiplexing
results/
  12S_OTU_table.tsv, 16S_OTU_table.tsv   final OTU x sample read matrices per marker
  manuscript/       tables, figures and supplementary material as submitted (see its README)
  figures/          manuscript figures written by stage 05
  supplementary/    supplementary tables written by stages 05 and 06
  otu_disposition/  per-OTU disposition and re-BLAST verdict tables (stage 05 output, stage 06 input)
sequencing_runs/    MinKNOW run reports of the two sequencing runs (12S, 16S)
legacy/             scripts of the preprint version, superseded (see legacy/README.md)
environment.yml     conda environment (command-line tools and R packages)
```

## Pipeline

`00 reference DB → 01 demultiplex → 01b filter, dereplicate, remove chimeras → 02 cluster & curate → 03 classify → 04 manual curation → 05 tables & figures → 06 supplementary tables`

Each stage reads the previous stage's outputs. `M` stands for the marker, `12S` or `16S`. Every script has an `INPUT` / `OUTPUT` block in its header naming its files.

| Stage | File | What it does | Main tools (version used) |
|---|---|---|---|
| 00 | `00_reference_database.Rmd` | Build curated 12S and 16S reference databases from MIDORI2 (Chordata only, N-filtered), harmonise taxonomy against the GBIF backbone, report coverage of the Zambian species list | R, `rgbif`; `vsearch --makeudb_usearch` 2.30.0 |
| 01 | `01_demultiplexing_filtering.sh` | Remove sub-primer-length reads, demultiplex the 12S and 16S runs by sample tag (indel-tolerant primer matching, Hamming-tolerant tags, up to 2 primer errors) | `obimultiplex`, OBITools4 4.4.0 |
| 01b | `01b_filter_derep_chimera.sh` | Split reads per sample, quality filter (90 to 130 bp, maxEE 0.15), per-sample dereplication with singletons removed, pooled dereplication, UCHIME3 de novo chimera removal; writes the sample-tagged uniques for stage 02 and the read-tracking table for stage 06 | `obidistribute`, OBITools4 4.4.0; `vsearch` 2.28.1 |
| 02 | `02_clustering_and_curation.R` | Swarm clustering (d = 1, fastidious) and mumu/LULU post-clustering curation (min. match 97 %, abundance ratio 3, co-occurrence 1.0); writes per-sample read statistics, the curated OTU table and representative sequences | `swarm` 3.1.0; `vsearch` 2.28.1; `mumu` 1.0.1 |
| 03 | `03_taxonomic_assignment.R` | Rule-based classification of curated OTUs: vsearch search against the reference database, 10-category decision cascade against the Zambian checklist, NCBI-nt re-BLAST recovery (through the NCBI web BLAST API; the hits used for the paper are shipped in `ncbi_nt_reblast_hits.tsv`, so the step runs offline), occurrence filter, domestic-species and negative-control contamination flags | `vsearch` 2.30.0; NCBI BLAST web service (BLAST+ 2.15.0 at the time), R `httr` |
| 04 | `04_manual_curations.R` | The only hand-curated step: a short, versioned list of site-specific renames and exclusions (`manual_corrections.tsv`) applied to the stage-03 output | R |
| 05 | `05_tables_and_figures.R` | Figure input tables, Figures 2A to D and 3, species accumulation curves (iNEXT), inputs for stage 06 | R, `iNEXT`, `ggplot2` |
| 06 | `06_supplementary_material.R` | Supplementary Tables S3 to S6 (read tracking, OTU table, contamination, taxa vs camera traps) | R |

Reads were basecalled before stage 01 with Dorado 1.0.2 (super-accuracy model `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, minimum Q10). Stage 01b was not part of the Zenodo v2 archive; it is the vsearch half of the preprint script `legacy/01_demultiplex_filter_derep.sh`, run for both markers with the parameters reported in the manuscript Methods. Community analyses reported in the paper (Jaccard PCoA, PERMANOVA with vegan 2.7-1) are not part of these scripts. The pipeline was run on a laptop (16 GB RAM, Intel Core i7); no cluster is needed.

## How to run

Three entry points, depending on what you want to do. Pick one and follow its steps. Commands are typed in a terminal, or in the R console where marked `R>`, with the repository folder as the working directory.

### A. Re-run the analysis from the curated reads (most users; no downloads needed)

Everything stages 02 to 06 need is in the repository.

1. Get the repository and go into it:
   ```bash
   git clone https://github.com/dmgr90/Zambia_air.git
   cd Zambia_air
   ```
2. Install the software (needs [conda](https://docs.conda.io/en/latest/miniconda.html) or mamba):
   ```bash
   conda env create -f environment.yml
   conda activate zambia_air
   ```
3. Build the vsearch index of the two reference databases (once; under a minute):
   ```bash
   vsearch --makeudb_usearch Data/derived/refdb_12S_gbif.fa --output Data/derived/refdb_12S_gbif.udb
   vsearch --makeudb_usearch Data/derived/refdb_16S_gbif.fa --output Data/derived/refdb_16S_gbif.udb
   ```
4. Start R in the repository folder (type `R` in the terminal, or open the folder as an RStudio project) and run the stages in order:
   ```r
   R> source("code/02_clustering_and_curation.R")   # Swarm + mumu, writes Data/derived/<M>_OTU_table_curated.tsv
   R> source("code/03_taxonomic_assignment.R")      # classification, writes Data/derived/<M>_otu_classification.tsv
   R> source("code/04_manual_curations.R")          # writes Data/derived/curated_accepted_taxa.tsv
   R> source("code/05_tables_and_figures.R")        # writes results/figures/ and results/otu_disposition/
   R> source("code/06_supplementary_material.R")    # writes results/supplementary/TableS3 to S6
   ```
   Each script prints what it wrote. Stage 03 reads the shipped `Data/derived/ncbi_nt_reblast_hits.tsv`, so no NCBI connection is needed; delete that file to re-query NCBI live. Stage 02 overwrites the shipped curated OTU tables with freshly computed ones; skip it if you only want to re-run the classification and figures.

### B. Re-run from the sequencing reads deposited in SRA

The SRA deposit holds the reads already demultiplexed per sample and marker (58 runs), so stage 01 is not needed.

1. Do steps A.1 and A.2.
2. Download the 58 runs `SRR37567460` to `SRR37567517` of BioProject PRJNA1435361, for example with the SRA Toolkit (`prefetch`, then `fasterq-dump`), and gzip them.
3. Name each file `<marker>_<sample>.fastq.gz`, where marker is `12S` or `16S` and sample is the name used in `Data/metadata/primer_tags.tsv` (for example `12S_A_1_1.fastq.gz`, `16S_A_N_2.fastq.gz`), and put them all in one folder, for example `Data/raw/`.
4. Run stage 01b on that folder:
   ```bash
   PER_SAMPLE_DIR=Data/raw THREADS=8 ./code/01b_filter_derep_chimera.sh
   ```
   It writes `Data/12S/12S_pooled.uniques.nochim.fa`, `Data/16S/16S_pooled.uniques.nochim.fa` (replacing the shipped ones) and `Data/derived/cluster_reads.txt`. Only `vsearch` is needed for this; OBITools4 is not.
5. Continue with steps A.3 and A.4.

### C. Re-run everything from the original pooled Nanopore runs, including the reference databases

This is the full path the authors used. It needs the pooled basecalled reads of the two runs (not deposited; see [Data](#data)) and the MIDORI2 reference files.

1. Do steps A.1 and A.2.
2. Install OBITools4 (not on conda): follow https://github.com/metabarcoding/obitools4 and make sure `obimultiplex` and `obidistribute` are on your `PATH`.
3. Download the MIDORI2 `LONGEST_NUC_GB269` SINTAX FASTA files for 12S and 16S from https://www.reference-midori.info into `Data/12S/` and `Data/16S/`.
4. Build the reference databases:
   ```r
   R> rmarkdown::render("code/00_reference_database.Rmd")   # writes Data/derived/refdb_<M>_gbif.fa, .udb and _taxonomy.tsv
   ```
5. Put the pooled basecalled reads at `Data/raw/12S_reads.fastq.gz` and `Data/raw/16S_reads.fastq.gz` and demultiplex:
   ```bash
   IN12=Data/raw/12S_reads.fastq.gz IN16=Data/raw/16S_reads.fastq.gz \
   CSV12=Data/metadata/vert12sv5_ngsfilter.csv CSV16=Data/metadata/mamm16_ngsfilter.csv \
   RUNDIR=Data/demultiplex THREADS=8 ./code/01_demultiplexing_filtering.sh
   ```
6. Filter, dereplicate and remove chimeras:
   ```bash
   RUNDIR=Data/demultiplex THREADS=8 ./code/01b_filter_derep_chimera.sh
   ```
7. Continue with step A.4.

## Data

Sequencing reads: NCBI BioProject [PRJNA1435361](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1435361) (29 BioSamples SAMN56444883 to SAMN56444911; 58 runs SRR37567460 to SRR37567517, one per sample and marker). The deposit holds the reads demultiplexed per sample and marker, i.e. the output of stage 01. The pooled, undemultiplexed Nanopore runs (12S: flow cell FBD18134; 16S: FBD30179; both FLO-MIN114 with SQK-LSK114, run 11 to 14 September 2025) are not deposited; their MinKNOW run reports are in `sequencing_runs/`.

Reference database: MIDORI2 `LONGEST_NUC_GB269` (GenBank release 269, https://www.reference-midori.info), filtered to Chordata and cleaned of sequences with more than ten or more than 5 % ambiguous bases, taxonomy harmonised against the GBIF Backbone Taxonomy. The curated databases produced by stage 00 (`Data/derived/refdb_<M>_gbif.fa`, `refdb_<M>_taxonomy.tsv`) are included.

Occurrence records: the GBIF and eBird records used for the occurrence validation were obtained from GBIF.org as one occurrence download, https://doi.org/10.15468/dl.fwv9cu (iNaturalist research-grade records are part of GBIF). The per-taxon support derived from them (record counts for Luambe National Park and the Luangwa Valley, plus field observations, literature and the 2013 Luambe and Luangwa Valley checklists) is `Data/supplementary/S7_occurrence_validation_154.tsv`, which stage 05 reads. The step from the raw download to the per-taxon counts was done outside the scripts; the download itself is not redistributed here.

Files in `Data/metadata/`:

| File | Content |
|---|---|
| `field_sample_metadata.tsv` | Sample metadata: date, sampler, coordinates, orientation, sample type, site |
| `primer_tags.tsv` | 9 bp sample tag per sample and marker (symmetrical tags, Barcode Generator) |
| `vert12sv5_ngsfilter.csv`, `mamm16_ngsfilter.csv` | obimultiplex sample descriptions (sample, tag, primer sequences) built from `primer_tags.tsv` |

Hand-curated inputs in `Data/derived/`: `zambia_species_list.tsv` (Zambian terrestrial vertebrate checklist), `domestic_species_list.tsv` (livestock, pets, human), `occurrence_validated_taxa.tsv` (taxa with occurrence support in the study region), `manual_corrections.tsv` (stage-04 renames and exclusions), `metadata_samples.tsv` (sample table with negative-control flags), `Supplementary Data 1.xlsx` (camera-trap detections), and `Data/supplementary/S7_occurrence_validation_154.tsv` (occurrence support per taxon).

## Citation

If you use this code or data, please cite the manuscript above (`CITATION.cff` has the metadata).

## License

MIT, see `LICENSE`.

## Contact

Daniel Gygax, dgygax90@gmail.com
