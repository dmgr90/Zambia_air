# Zambia Airborne eDNA Code and Data

Code and supporting files for the airborne eDNA vertebrate workflow used in the Luangwa Valley, Zambia study.

## Workflow Overview

- `00_Prepare_RefDB.Rmd` / `00_Prepare_RefDB.html`
  Prepare curated 12S and 16S reference databases, including taxonomy harmonization.
- `01_demultiplex_filter_derep.sh` / `01_demultiplex_filter_derep.txt`
  Demultiplex ONT reads with `obiTOOLS-ngs`, then filter, dereplicate, and remove chimeras with `vsearch`.
- `02_Seq_Analysis.Rmd` / `02_Seq_Analysis.html`
  Perform sequence processing, OTU handling, taxonomic assignment, and sample-level summaries.
- `03_Merge_Markers.Rmd` / `03_Merge_Markers.html`
  Merge 12S and 16S outputs into combined taxon tables and shared downstream inputs.
- `04_Figures.Rmd` / `04_Figures.html`
  Generate manuscript figures, summary tables, and detection statistics.

## Supporting Files

- `12S_OTU_seqs_curated.fa`
- `16S_OTU_seqs_curated.fa`
- `ZAMBIA_LIST.txt`
- `Primer Tags.txt`
- `CONTAMINANTS.docx`
- `metadata.txt`

## Main Tools

- `obiTOOLS-ngs` for demultiplexing
- `vsearch` for filtering, dereplication, chimera removal, and sequence matching
- `R` / `R Markdown` for analysis, marker merging, and figure generation

## Citation

Please cite the associated manuscript:

Gygax D, Ramirez S, Riffel M, Ludwigs J-D, Zulu G, Riffel T, Roger F, Urban L.
Monitoring terrestrial vertebrates with airborne DNA in the Luangwa Valley, Zambia.

## Viewing HTML on GitHub

GitHub stores the `.html` files but does not render them as webpages in the repository view. To view them rendered, download the file and open it locally in a browser, or use GitHub Pages / a release asset / Zenodo archive for browser-based access.

## Contact

dgygax90@gmail.com
