#!/usr/bin/env bash
# =============================================================================
# 01b · QUALITY FILTERING, DEREPLICATION, CHIMERA REMOVAL   (vsearch)
# Authors: Daniel Gygax and Fabian Roger
# -----------------------------------------------------------------------------
# WHAT IT DOES  (per marker M in {12S, 16S}; taxonomy-blind, no manual steps)
#   demultiplexed reads (stage 01) --> split per sample (obidistribute)
#   --> per-sample length/quality filter (90-130 bp, maxEE 0.15)
#   --> per-sample dereplication, singletons removed (minuniquesize 2),
#       headers tagged ";sample=<S>"
#   --> pooled global dereplication --> UCHIME3 de novo chimera removal
#   --> sample-tagged, non-chimeric unique sequences  (input of stage 02)
#
# This is the filtering step of the preprint script legacy/01_demultiplex_filter_derep.sh,
# run for both markers with the parameters reported in the manuscript Methods.
#
# INPUT  one of
#   (a) from stage 01:  $RUNDIR/<M>/demuxed_<M>.fastq.gz   tag-assigned reads with OBI headers (sample=...)
#   (b) already demultiplexed per-sample reads, e.g. as deposited in NCBI SRA (BioProject PRJNA1435361):
#       set PER_SAMPLE_DIR to a directory holding <M>_<sample>.fastq.gz files (12S_A_1_1.fastq.gz, ...);
#       the obidistribute split is then skipped
# TOOLS   obidistribute (OBITools4), vsearch (2.28.1 used for the manuscript), python3
# OUTPUT
#   Data/<M>/<M>_pooled.uniques.nochim.fa  headers: <sha1>;size=<N>;sample=<M>_<S>  (read by stage 02)
#   Data/derived/cluster_reads.txt         read tracking per marker and sample (read by stage 06):
#                                          marker sample demultiplexed filtered dereplicated nonchimeric
#   Data/<M>/preprocess/                   per-sample files, pooled intermediates, logs
#
# Sample names keep the marker prefix (e.g. 12S_A_1_1), as in the curated OTU tables.
# =============================================================================
set -euo pipefail
shopt -s nullglob

log()  { printf '[%s] %s\n' "$(date +'%F %T')" "$*" >&2; }
fail() { log "ERROR: $*"; exit 1; }

# ---- configure: edit these, or pass them as environment variables -----------
RUNDIR="${RUNDIR:-Data/demultiplex}"   # output directory of stage 01
PER_SAMPLE_DIR="${PER_SAMPLE_DIR:-}"   # optional: directory of per-sample <M>_<sample>.fastq.gz (skips stage-01 input)
DATA="${DATA:-Data}"                   # project data directory (stage 02 reads Data/<M>/)
THREADS="${THREADS:-8}"
MAX_CPU_OBI="${MAX_CPU_OBI:-1}"
MINLEN="${MINLEN:-90}"                 # amplicon length window (bp)
MAXLEN="${MAXLEN:-130}"
MAXEE="${MAXEE:-0.15}"                 # max expected errors (~Q28 for 100 bp)
QMAX="${QMAX:-93}"                     # Nanopore quality scores exceed the default vsearch cap
MIN_UNIQUE_SIZE="${MIN_UNIQUE_SIZE:-2}" # drop per-sample singletons

for cmd in vsearch python3; do
  command -v "$cmd" >/dev/null 2>&1 || fail "required tool not found on PATH: $cmd"
done
[[ -n "$PER_SAMPLE_DIR" ]] || command -v obidistribute >/dev/null 2>&1 || fail "required tool not found on PATH: obidistribute"
log "vsearch: $(vsearch --version 2>&1 | head -1)"

process_marker() {
  local M="$1"
  local DEMUX="$RUNDIR/$M/demuxed_${M}.fastq.gz"
  local OUT="$DATA/$M"
  local PRE="$OUT/preprocess"
  local PER="$PRE/per_sample" PFLT="$PRE/per_sample_filtered" PUNI="$PRE/per_sample_uniques" LOGS="$PRE/logs"
  local FINAL="$OUT/${M}_pooled.uniques.nochim.fa"

  mkdir -p "$PER" "$PFLT" "$PUNI" "$LOGS"

  if [[ -s "$FINAL" ]]; then log "[$M] reusing existing $FINAL"; return; fi

  # 1. one FASTQ per sample: split the stage-01 output, or take per-sample files as given
  if [[ -n "$PER_SAMPLE_DIR" ]]; then
    log "[$M] using per-sample reads from $PER_SAMPLE_DIR"
    local n=0 f
    for f in "$PER_SAMPLE_DIR"/${M}_*.fastq.gz; do ln -sf "$(readlink -f "$f")" "$PER/$(basename "$f")"; n=$((n+1)); done
    [[ "$n" -gt 0 ]] || fail "[$M] no ${M}_*.fastq.gz files in $PER_SAMPLE_DIR"
  else
    [[ -s "$DEMUX" ]] || fail "[$M] stage-01 output not found: $DEMUX"
    log "[$M] splitting reads per sample (obidistribute)"
    obidistribute "$DEMUX" \
      --classifier sample \
      --pattern "${M}_%s.fastq.gz" \
      --directory "$PER" \
      --fastq-output --compress \
      --input-OBI-header --output-OBI-header \
      --na-value unknown \
      --max-cpu "$MAX_CPU_OBI" \
      --no-order
    rm -f "$PER/${M}_unknown.fastq.gz"   # reads without a sample assignment
  fi
  : > "$PRE/read_counts.tmp"

  # 2. per-sample filtering and dereplication
  local found=0 fq sample
  for fq in "$PER"/*.fastq.gz; do
    found=1
    sample="$(basename "$fq" .fastq.gz)"          # e.g. 12S_A_1_1
    log "[$M] $sample: fastq_filter + fastx_uniques"
    vsearch --fastq_filter "$fq" \
      --fastq_minlen "$MINLEN" --fastq_maxlen "$MAXLEN" \
      --fastq_maxee "$MAXEE" --fastq_qmax "$QMAX" \
      --fastaout "$PFLT/${sample}.filtered.fa" --threads 1 \
      2> "$LOGS/${sample}.filter.log"
    vsearch --fastx_uniques "$PFLT/${sample}.filtered.fa" \
      --relabel_sha1 --label_suffix ";sample=${sample}" \
      --minuniquesize "$MIN_UNIQUE_SIZE" --sizeout \
      --fastaout "$PUNI/${sample}.uniques.fa" --threads "$THREADS" \
      2> "$LOGS/${sample}.fastx_uniques.log"
    # read tracking: demultiplexed, filtered, retained after dereplication (sum of size= of kept uniques)
    local n_demux n_filt n_derep
    n_demux=$(( $(zcat -f -- "$fq" | wc -l) / 4 ))
    n_filt=$(grep -c '^>' "$PFLT/${sample}.filtered.fa" || true)
    n_derep=$(grep -o 'size=[0-9]*' "$PUNI/${sample}.uniques.fa" | cut -d= -f2 | awk '{s+=$1} END{print s+0}')
    printf '%s\t%s\t%s\t%s\n' "$sample" "$n_demux" "$n_filt" "$n_derep" >> "$PRE/read_counts.tmp"
  done
  [[ "$found" -eq 1 ]] || fail "[$M] no per-sample FASTQ files produced in $PER"

  # 3. pool, global dereplication, chimera removal
  log "[$M] pooling per-sample uniques"
  find "$PUNI" -maxdepth 1 -type f -name '*.uniques.fa' -print0 | xargs -0 cat -- > "$PRE/pooled.uniques.fa"
  log "[$M] global dereplication"
  vsearch --derep_fulllength "$PRE/pooled.uniques.fa" \
    --sizein --sizeout --fasta_width 0 \
    --output "$PRE/pooled.derep.fa" --threads "$THREADS" \
    2> "$LOGS/derep.log"
  log "[$M] de novo chimera removal (UCHIME3)"
  vsearch --uchime3_denovo "$PRE/pooled.derep.fa" \
    --nonchimeras "$PRE/pooled.derep.nochim.fa" --threads "$THREADS" \
    2> "$LOGS/uchime3_denovo.log"

  # 4. keep only the sample-tagged uniques whose sequence survived chimera removal
  log "[$M] filtering sample-tagged uniques by the non-chimeric sequence set"
  python3 - "$PRE/pooled.derep.nochim.fa" "$PRE/pooled.uniques.fa" "$FINAL" <<'PY'
import sys
f_nochim, f_tagged, f_out = sys.argv[1], sys.argv[2], sys.argv[3]
def fasta_iter(path):
    h, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if h is not None:
                    yield h, ''.join(seq).strip().upper()
                h, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    if h is not None:
        yield h, ''.join(seq).strip().upper()
ok = {s for _, s in fasta_iter(f_nochim)}
kept = 0
with open(f_out, 'w') as out:
    for h, s in fasta_iter(f_tagged):
        if s in ok:
            out.write(f'>{h}\n{s}\n'); kept += 1
print(f'[OK] kept non-chimeric sample-tagged uniques: {kept}')
PY
  # 5. read tracking: reads represented by the non-chimeric uniques, per sample
  log "[$M] writing read tracking to Data/derived/cluster_reads.txt"
  mkdir -p "$DATA/derived"
  grep '^>' "$FINAL" | sed 's/^>//' \
    | awk -F';' '{s="";n=0; for(i=1;i<=NF;i++){ if($i~/^sample=/) s=substr($i,8); if($i~/^size=/) n=substr($i,6)}; t[s]+=n} END{for(k in t) print k"\t"t[k]}' \
    > "$PRE/nonchim_counts.tmp"
  awk -F'\t' -v M="$M" 'NR==FNR{nc[$1]=$2; next} {s=$1; sub("^" M "_","",s); print M, s, $2, $3, $4, (($1 in nc)?nc[$1]:0)}' \
    "$PRE/nonchim_counts.tmp" "$PRE/read_counts.tmp" >> "$DATA/derived/cluster_reads.txt"
  rm -f "$PRE/read_counts.tmp" "$PRE/nonchim_counts.tmp"
  log "[$M] done: $FINAL"
}

rm -f "$DATA/derived/cluster_reads.txt"

for M in 12S 16S; do process_marker "$M"; done
log "DONE. Stage 02 reads Data/<M>/<M>_pooled.uniques.nochim.fa"
