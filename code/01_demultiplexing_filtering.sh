#!/usr/bin/env bash
# =============================================================================
# 01 · DEMULTIPLEXING   (obimultiplex, ONT reads -> tag-demultiplexed reads)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
# WHAT IT DOES
#   Demultiplexes the raw 12S and 16S ONT runs with obimultiplex (obitools4 4.4.0)
#   using ONT-appropriate settings: indel-tolerant primer matching (--with-indels),
#   Hamming-tolerant tags (@param,matching,hamming; tag min-distance 3), and up to
#   2 primer errors (-e 2). Reads shorter than the primers (< MINLEN bp) are removed
#   first, because obimultiplex --with-indels aborts on sub-primer-length reads;
#   such reads cannot be valid amplicons, so nothing real is lost.
#
# INPUT
#   raw ONT reads : <12S>.fastq.gz, <16S>.fastq.gz   (sup-basecalled)
#   ngsfilter CSV : vert12sv5_ngsfilter.csv, mamm16_ngsfilter.csv  (sample x tag/primer)
# TOOLS   obimultiplex (obitools4 4.4.0), awk, gzip
# OUTPUT (per marker M, under $RUNDIR/$M/)
#   demuxed_<M>.fastq.gz   tag-assigned reads   |   unknown_<M>.fastq.gz  unassigned reads
#   + SUMMARY.txt, logs/, config/ (Hamming-tag CSVs)
#
# Set the paths and options below (or pass them as environment variables).
# Quality filtering, dereplication and chimera removal (which produce the pooled
# <M>_pooled.uniques.nochim.fa that stage 02 reads) are run after this step.
# =============================================================================

set -euo pipefail

# ---- configure: edit these, or pass them as environment variables -----------
RUNDIR="${RUNDIR:-./demultiplex}"                    # output directory
IN12="${IN12:-reads/12S_reads.fastq.gz}"             # raw 12S ONT reads (fastq.gz)
IN16="${IN16:-reads/16S_reads.fastq.gz}"             # raw 16S ONT reads (fastq.gz)
CSV12="${CSV12:-config/vert12sv5_ngsfilter.csv}"     # 12S ngsfilter table (sample, tags, primers)
CSV16="${CSV16:-config/mamm16_ngsfilter.csv}"        # 16S ngsfilter table
THREADS="${THREADS:-8}"                              # cpu threads
MINLEN=30                                            # drop reads shorter than this (primers are 18/21 bp)

# obitools4 must be available (activate the environment providing obimultiplex first)
VER="$(obimultiplex --version 2>&1 | head -1)"; echo "[INFO] $VER"

mkdir -p "$RUNDIR"/{12S,16S,logs,config}
for f in "$CSV12" "$CSV16" "$IN12" "$IN16"; do [[ -f "$f" ]] || { echo "[ERR] missing: $f"; exit 1; }; done

# ---- clean any partial output from a previous run ----
rm -f "$RUNDIR"/12S/*.fastq "$RUNDIR"/12S/*.fastq.gz "$RUNDIR"/16S/*.fastq "$RUNDIR"/16S/*.fastq.gz

# ---- hamming-tag CSVs (kept with results) ----
CSV12H="$RUNDIR/config/vert12sv5_hamming.csv"; CSV16H="$RUNDIR/config/mamm16_hamming.csv"
{ printf '@param,matching,hamming\n'; cat "$CSV12"; } > "$CSV12H"
{ printf '@param,matching,hamming\n'; cat "$CSV16"; } > "$CSV16H"

cnt(){ [[ -s "$1" ]] && echo $(( $(zcat -f -- "$1" 2>/dev/null | wc -l)/4 )) || echo 0; }

# ---- filter short reads -> demux -> gzip ----
demux(){
  local M="$1" IN="$2" CSV="$3" D="$RUNDIR/$1"
  local FILT="$D/input_${M}_min${MINLEN}.fastq.gz"

  echo "[INFO] $(date '+%F %T')  [$M] length-filtering reads (>= ${MINLEN} bp)"
  zcat -f -- "$IN" | awk 'NR%4==1{h=$0} NR%4==2{s=$0} NR%4==3{p=$0}
      NR%4==0{if(length(s)>='"$MINLEN"'){print h"\n"s"\n"p"\n"$0}}' | gzip > "$FILT"
  local kept in_reads; kept=$(cnt "$FILT"); in_reads=$(cnt "$IN")
  echo "[INFO] [$M] kept $kept / $in_reads reads ($(awk -v a=$kept -v b=$in_reads 'BEGIN{printf "%.2f",(b?100*a/b:0)}')%); dropped $((in_reads-kept)) short reads"

  echo "[INFO] $(date '+%F %T')  [$M] demultiplexing (--with-indels, hamming tags, ${THREADS} cpu)"
  obimultiplex "$FILT" \
      -s "$CSV" \
      -o "$D/demuxed_${M}.fastq" \
      -u "$D/unknown_${M}.fastq" \
      -e 2 --with-indels -O --max-cpu "$THREADS" \
      2> "$RUNDIR/logs/${M}_obimultiplex.log"

  echo "[INFO] $(date '+%F %T')  [$M] compressing"
  gzip -f "$D/demuxed_${M}.fastq" "$D/unknown_${M}.fastq"
  rm -f "$FILT"                                    # remove filtered temp (filter is deterministic & documented)
}

demux "12S" "$IN12" "$CSV12H"
demux "16S" "$IN16" "$CSV16H"

# ---- SUMMARY ----
SUMMARY="$RUNDIR/SUMMARY.txt"
{
  echo "==================================================================="
  echo " Demultiplex summary   $(date '+%F %T')"
  echo "==================================================================="
  echo " Tool     : $VER"
  echo " Settings : -e 2  --with-indels  +  @param,matching,hamming (tags)  --max-cpu $THREADS"
  echo " Pre-filter: reads < ${MINLEN} bp removed (shorter than primers; cannot be valid amplicons)"
  echo " Configs  : $CSV12H ; $CSV16H"
  echo
  printf " %-5s %12s %12s %12s %8s\n" "mark" "assigned" "unassigned" "total" "rate"
  for M in 12S 16S; do
    D="$RUNDIR/$M"; a=$(cnt "$D/demuxed_${M}.fastq.gz"); u=$(cnt "$D/unknown_${M}.fastq.gz"); t=$((a+u))
    printf " %-5s %12d %12d %12d %7.1f%%\n" "$M" "$a" "$u" "$t" "$(awk -v a=$a -v t=$t 'BEGIN{print (t?100*a/t:0)}')"
  done
} | tee "$SUMMARY"

echo; echo "[DONE] Everything under: $RUNDIR"
