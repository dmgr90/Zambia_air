# Airborne eDNA monitoring of terrestrial vertebrates, Luangwa Valley, Zambia

Code and supporting files for the airborne environmental DNA (eDNA) metabarcoding workflow used in:

> Gygax D, Ramirez S, Riffel M, Ludwigs J-D, Zulu G, Riffel T, Roger F, Urban L.
> **Monitoring terrestrial vertebrates with airborne DNA in the Luangwa Valley, Zambia.**
> *PeerJ* (accepted, 2026). Preprint: bioRxiv, https://doi.org/10.64898/2026.03.11.711018

Air was sampled for 24 h per deployment with portable air eDNA samplers (DNAir AG) in Luambe National Park, Zambia, in July 2025. DNA was extracted, amplified with two vertebrate markers (12S rRNA, 16S rRNA), multiplexed with tagged primers and sequenced on a MinION Mk1D (SQK-LSK114) in a mobile laboratory set up on site; the data were analysed on a laptop in camp. This repository takes the workflow from basecalled reads to the taxon tables, detection statistics and figures in the manuscript.

An archived copy of the pipeline, supporting data and the on-site airborne DNA protocol is on Zenodo: https://doi.org/10.5281/zenodo.21679755

## Workflow

The steps are numbered and run in order. Each step reads from and writes to `Data/`, which is not part of this repository (see [Data](#data)).

| Step | File | What it does | Main tools |
|---|---|---|---|
| 00 | `00_Prepare_RefDB.Rmd` | Build curated 12S and 16S reference databases from MIDORI2 and harmonise taxonomy against GBIF | `rgbif`, `vsearch` |
| 01 | `01_demultiplex_filter_derep.sh` | Demultiplex Nanopore reads by sample tag, length and quality filtering, dereplication, chimera removal | `obimultiplex`, `obidistribute`, `vsearch` |
| 02 | `02_Seq_Analysis.Rmd` | OTU clustering, post-clustering curation, taxonomic assignment, contaminant and non-target flagging, cleaned per-marker taxon tables | `swarm`, `mumu`, `vsearch` |
| 03 | `03_Merge_Markers.Rmd` | Merge 12S and 16S results into combined taxon tables and species lists; compare with camera-trap records | R / tidyverse |
| 04 | `04_Figures.Rmd` | Manuscript and supplementary figures, richness estimates (iNEXT), detection statistics | R / tidyverse, `iNEXT` |

Rendered HTML reports (`*.html`) are included for each R Markdown step so the results can be inspected without re-running the code. Each report ends with `sessionInfo()`, which lists the exact R and package versions used.

## How to run

1. Clone the repository and open it as the project root (an RStudio project or `here::here()` resolves paths relative to it).
2. Create the software environment:
   ```bash
   conda env create -f environment.yml
   conda activate zambia_air
   ```
3. Place the inputs under `Data/` as described below.
4. Run the steps in order:
   ```bash
   # 01: set paths via environment variables, see header of the script
   IN12=Data/raw/12S_reads.fastq.gz IN16=Data/raw/16S_reads.fastq.gz \
   TAG12=Data/metadata/vert12sv5_ngsfilter.csv TAG16=Data/metadata/mamm16_ngsfilter.csv \
   OUT_ROOT=Data/preprocess THREADS=8 ./01_demultiplex_filter_derep.sh
   ```
   ```r
   # 00, 02, 03, 04
   rmarkdown::render("00_Prepare_RefDB.Rmd")
   rmarkdown::render("02_Seq_Analysis.Rmd", params = list(marker = "12S"), output_file = "02_Seq_Analysis_12S.html")
   rmarkdown::render("02_Seq_Analysis.Rmd", params = list(marker = "16S"), output_file = "02_Seq_Analysis_16S.html")
   rmarkdown::render("03_Merge_Markers.Rmd")
   rmarkdown::render("04_Figures.Rmd")
   ```

## Data

```
Data/
├── raw/            raw Nanopore FASTQ per marker            (ENA/SRA, see below)
├── 12S/, 16S/      MIDORI2 reference FASTA files            (https://www.reference-midori.info)
├── metadata/       ngsfilter tag files for demultiplexing   (derived from primer_tags.txt)
└── derived/        everything the scripts write
```

Raw sequencing reads are available at NCBI under BioProject [PRJNA1435361](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1435361) (BioSamples SAMN56444883 to SAMN56444911). Reads were basecalled with Dorado v1.0.2 (model `dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, minimum Q10) before step 01.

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
| Dorado | 1.0.2 (`dna_r10.4.1_e8.2_400bps_sup@v4.3.0`) | basecalling, before step 01 |
| OBITools4 | see Zenodo archive | step 01, demultiplexing (`obimultiplex`, `obidistribute`) |
| vsearch | 2.28.1 (filtering, dereplication, chimeras), 2.30.0 (taxonomic assignment) | steps 01, 02 |
| Swarm | 3.1.0 (fastidious mode) | step 02 |
| mumu | see Zenodo archive | step 02 |
| BLAST+ | 2.15.0 | re-check of unassigned OTUs against NCBI nt (run outside this repository) |
| R packages | listed in `environment.yml`; exact versions in each report's `sessionInfo()` | steps 00, 02 to 04 |

OBITools4 is a Go program and is not on conda; install it from https://github.com/metabarcoding/obitools4. The remaining command-line tools and the R packages are in `environment.yml`.

Reference database: MIDORI2 `LONGEST_NUC_GB269` (GenBank release 269), filtered to Chordata and cleaned of sequences with more than ten or more than 5 % ambiguous bases, with taxonomy harmonised against the GBIF Backbone Taxonomy. Community analyses reported in the paper (Jaccard PCoA, PERMANOVA with vegan 2.7-1) were run outside this repository.

## Citation

If you use this code or data, please cite the manuscript above.

## License

MIT, see `LICENSE`.

## Contact

Daniel Gygax, dgygax90@gmail.com
