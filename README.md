# Airborne eDNA monitoring of terrestrial vertebrates, Luangwa Valley, Zambia

Code and supporting files for the airborne environmental DNA (eDNA) metabarcoding workflow used in:

> Gygax D, Ramirez S, Riffel M, Ludwigs J-D, Zulu G, Riffel T, Roger F, Urban L.
> **Monitoring terrestrial vertebrates with airborne DNA in the Luangwa Valley, Zambia.**
> *PeerJ* (accepted, 2026). Preprint: bioRxiv, https://doi.org/10.64898/2026.03.11.711018

Air was sampled with filter-based air samplers in Luambe National Park, Zambia. Two vertebrate markers (12S rRNA, 16S rRNA) were amplified, multiplexed and sequenced on Oxford Nanopore flow cells in a mobile field laboratory. This repository takes the workflow from raw reads to the taxon tables, detection statistics and figures in the manuscript.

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

Raw sequencing reads: **TODO, add ENA/SRA project accession once public.**

Supporting files included here:

| File | Content |
|---|---|
| `metadata.txt` | Sample metadata: date, sampler, coordinates, orientation, sample type, site |
| `primer_tags.txt` | Sample-to-tag assignment per marker, used to build the ngsfilter files |
| `ZAMBIA_LIST.txt` | Reference list of vertebrate species expected in the study area |
| `contaminant_list.tsv` | Taxa treated as likely contaminants (human, livestock, poultry, pets) |
| `12S_OTU_seqs_curated.fa`, `16S_OTU_seqs_curated.fa` | Final curated OTU sequences per marker |

## Software

Command-line tools and R packages are listed in `environment.yml`. The reference databases are MIDORI2 (GenBank release 269, longest-sequence SINTAX set) with taxonomy harmonised through the GBIF backbone.

## Citation

If you use this code or data, please cite the manuscript above.

## License

MIT, see `LICENSE`.

## Contact

Daniel Gygax, dgygax90@gmail.com
