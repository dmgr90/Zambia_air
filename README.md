# Zambia Airborne eDNA Code and Data

Code and supporting files for the airborne eDNA vertebrate workflow used in the Luangwa Valley, Zambia study.

## Workflow Overview

- `00_Prepare_RefDB.Rmd` / `00_Prepare_RefDB.html`
  Build curated 12S and 16S reference databases from MIDORI2 and harmonize taxonomy with GBIF.
- `01_demultiplex_filter_derep.sh` / `01_demultiplex_filter_derep.txt`
  Demultiplex Oxford Nanopore reads with `obiTOOLS-ngs`, then filter reads, dereplicate sequences, and remove chimeras with `vsearch`.
- `02_Seq_Analysis.Rmd` / `02_Seq_Analysis.html`
  Cluster sequences into OTUs with `swarm`, curate error-derived OTUs with `mumu`, assign taxonomy using `vsearch`, and generate cleaned marker-specific outputs.
- `03_Merge_Markers.Rmd` / `03_Merge_Markers.html`
  Merge 12S and 16S outputs into unified taxon tables, species lists, and comparison tables.
- `04_Figures.Rmd` / `04_Figures.html`
  Produce manuscript figures, summary tables, richness estimates, and detection statistics.

## Supporting Files

- `12S_OTU_seqs_curated.fa`
- `16S_OTU_seqs_curated.fa`
- `ZAMBIA_LIST.txt`
- `Primer Tags.txt`
- `CONTAMINANTS.docx`
- `metadata.txt`

## Main Tools

- `obiTOOLS-ngs` for demultiplexing and splitting reads by sample
- `vsearch` for filtering, dereplication, chimera removal, OTU table construction, and taxonomic sequence matching
- `swarm` for OTU clustering
- `mumu` for post-clustering curation of likely error-derived OTUs
- `MIDORI2` and `GBIF` for reference database construction and taxonomy harmonization
- `R` and `R Markdown` for downstream analysis, marker merging, and figure generation

## Citation

Please cite the associated manuscript:

Gygax D, Ramirez S, Riffel M, Ludwigs J-D, Zulu G, Riffel T, Roger F, Urban L.
Monitoring terrestrial vertebrates with airborne DNA in the Luangwa Valley, Zambia.

## Contact

dgygax90@gmail.com
