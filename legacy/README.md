# Legacy workflow (preprint version)

These are the scripts used for the bioRxiv preprint (March 2026), kept for reference. The revised pipeline in the repository root (stages 00 to 06, archived on Zenodo as v2) supersedes them: taxonomic assignment was rewritten as a rule-based classifier with an NCBI-nt re-BLAST step and a separate, documented manual-curation stage.

Still useful here: `01_demultiplex_filter_derep.sh` (vsearch filtering, dereplication and chimera removal settings) and the Swarm / mumu clustering code in `02_Seq_Analysis.Rmd`, which document the parameters of the clustering stage between the current stages 01 and 03.

| File | Content |
|---|---|
| `00_Prepare_RefDB.Rmd` / `.html` | Reference database preparation (earlier version of stage 00) |
| `01_demultiplex_filter_derep.sh` | obimultiplex demultiplexing plus vsearch filtering, dereplication, chimera removal |
| `02_Seq_Analysis.Rmd` / `.html` | Swarm clustering, mumu curation, first-pass taxonomic assignment |
| `03_Merge_Markers.Rmd` / `.html` | Merging 12S and 16S results, camera-trap comparison |
| `04_Figures.Rmd` / `.html` | Preprint figures |
