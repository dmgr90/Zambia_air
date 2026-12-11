#!/usr/bin/env bash
#
# 01_demultiplex_filter_derep.sh
#
# Purpose:
#   End-to-end pre-processing before downstream sequence analysis:
#   1) Demultiplex ONT reads (12S, 16S) with obiTOOLS-ngs
#   2) Split demultiplexed reads per sample
#   3) vsearch filtering, dereplication, chimera removal
#   4) Produce pooled, tagged, non-chimeric unique sequences
#
# This script avoids project-specific absolute paths.
# Set variables below or pass them as environment variables.
#
# Required tools:
#   obimultiplex, obidistribute, vsearch, python3
#
# Required inputs:
#   - 12S raw FASTQ.gz file
#   - 16S raw FASTQ.gz file
#   - 12S ngsfilter CSV/TSV (with sample column)
#   - 16S ngsfilter CSV/TSV (with sample column)
#
# Example run:
#   TAG12=./metadata/vert12sv5_ngsfilter.csv \
#   TAG16=./metadata/mamm16_ngsfilter.csv \
#   IN12=./raw/12S_reads.fastq.gz \
#   IN16=./raw/16S_reads.fastq.gz \
#   OUT_ROOT=./preprocess \
#   THREADS=16 \
#   ./01_demultiplex_filter_derep.sh

set -euo pipefail
shopt -s nullglob

log() { printf '[%s] %s\n' "$(date +'%F %T')" "$*" >&2; }
fail() { log "ERROR: $*"; exit 1; }

# -------------------- CONFIG --------------------
TAG12="${TAG12:-./metadata/vert12sv5_ngsfilter.csv}"
TAG16="${TAG16:-./metadata/mamm16_ngsfilter.csv}"
IN12="${IN12:-./raw/12S_reads.fastq.gz}"
IN16="${IN16:-./raw/16S_reads.fastq.gz}"

OUT_ROOT="${OUT_ROOT:-./preprocess}"
OUT12="${OUT12:-${OUT_ROOT}/ONT_12S}"
OUT16="${OUT16:-${OUT_ROOT}/ONT_16S}"

# vsearch pre-processing input marker (choose 12S or 16S demux result)
# Default points to 12S unknown bin, matching your original workflow.
VSEARCH_INPUT_DIR="${VSEARCH_INPUT_DIR:-${OUT12}/unknown}"

THREADS="${THREADS:-8}"
MISMATCHES="${MISMATCHES:-2}"
MAX_CPU_OBI="${MAX_CPU_OBI:-1}"

# vsearch filter settings
MINLEN="${MINLEN:-90}"
MAXLEN="${MAXLEN:-130}"
MAXEE="${MAXEE:-0.15}"
QMAX="${QMAX:-93}"
MIN_UNIQUE_SIZE="${MIN_UNIQUE_SIZE:-2}"

SHARED="${OUT_ROOT}/shared_inputs"
LOGROOT="${OUT_ROOT}/logs"
PFLT="${SHARED}/per_sample_filtered"
PUNI="${SHARED}/per_sample_uniques"

# -------------------- CHECKS --------------------
for cmd in obimultiplex obidistribute vsearch python3; do
  command -v "$cmd" >/dev/null 2>&1 || fail "'$cmd' not found in PATH"
done

[[ -f "$TAG12" ]] || fail "Missing TAG12 file: $TAG12"
[[ -f "$TAG16" ]] || fail "Missing TAG16 file: $TAG16"
[[ -f "$IN12"  ]] || fail "Missing IN12 FASTQ: $IN12"
[[ -f "$IN16"  ]] || fail "Missing IN16 FASTQ: $IN16"

mkdir -p "$OUT12" "$OUT16" "$SHARED" "$LOGROOT" "$PFLT" "$PUNI"

# -------------------- STEP 1: DEMULTIPLEX --------------------
log "Demultiplexing 12S"
obimultiplex "$IN12" \
  -t "$TAG12" \
  -o "${OUT12}/demuxed_12S.fastq.gz" \
  -u "${OUT12}/unknown_12S.fastq.gz" \
  -e "$MISMATCHES" \
  --fastq-output --compress \
  --output-OBI-header \
  --max-cpu "$MAX_CPU_OBI" \
  --no-order

log "Demultiplexing 16S"
obimultiplex "$IN16" \
  -t "$TAG16" \
  -o "${OUT16}/demuxed_16S.fastq.gz" \
  -u "${OUT16}/unknown_16S.fastq.gz" \
  -e "$MISMATCHES" \
  --fastq-output --compress \
  --output-OBI-header \
  --max-cpu "$MAX_CPU_OBI" \
  --no-order

# -------------------- STEP 2: SPLIT PER SAMPLE --------------------
log "Splitting 12S demuxed reads per sample"
mkdir -p "${OUT12}/obi_demuxed_12"
obidistribute "${OUT12}/demuxed_12S.fastq.gz" \
  --classifier sample \
  --pattern '12S_%s.fastq.gz' \
  --directory "${OUT12}/obi_demuxed_12" \
  --fastq-output --compress \
  --input-OBI-header --output-OBI-header \
  --na-value unknown \
  --max-cpu "$MAX_CPU_OBI" \
  --no-order

log "Splitting 16S demuxed reads per sample"
mkdir -p "${OUT16}/obi_demuxed_16"
obidistribute "${OUT16}/demuxed_16S.fastq.gz" \
  --classifier sample \
  --pattern '16S_%s.fastq.gz' \
  --directory "${OUT16}/obi_demuxed_16" \
  --fastq-output --compress \
  --input-OBI-header --output-OBI-header \
  --na-value unknown \
  --max-cpu "$MAX_CPU_OBI" \
  --no-order

# -------------------- STEP 3: VSEARCH PRE-PROCESS --------------------
# Produces: ${SHARED}/pooled.uniques.nochim.fa
# This is the handoff file for downstream analysis.

[[ -d "$VSEARCH_INPUT_DIR" ]] || fail "VSEARCH_INPUT_DIR not found: $VSEARCH_INPUT_DIR"

if [[ ! -s "${SHARED}/pooled.uniques.nochim.fa" ]]; then
  log "Filtering and dereplicating per sample"

  found_fastq=0
  for fq in "${VSEARCH_INPUT_DIR}"/*.fastq.gz; do
    found_fastq=1
    sample="$(basename "$fq" .fastq.gz)"
    f_fa="${PFLT}/${sample}.filtered.fa"
    u_fa="${PUNI}/${sample}.uniques.fa"

    log "${sample}: fastq_filter"
    vsearch --fastq_filter "$fq" \
      --fastq_minlen "$MINLEN" \
      --fastq_maxlen "$MAXLEN" \
      --fastq_maxee "$MAXEE" \
      --fastq_qmax "$QMAX" \
      --fastaout "$f_fa" \
      --threads 1 \
      2> "${LOGROOT}/${sample}.filter.log"

    log "${sample}: fastx_uniques"
    vsearch --fastx_uniques "$f_fa" \
      --relabel_sha1 \
      --label_suffix ";sample=${sample}" \
      --minuniquesize "$MIN_UNIQUE_SIZE" \
      --sizeout \
      --fastaout "$u_fa" \
      --threads "$THREADS" \
      2> "${LOGROOT}/${sample}.fastx_uniques.log"
  done

  [[ "$found_fastq" -eq 1 ]] || fail "No *.fastq.gz files found in $VSEARCH_INPUT_DIR"

  log "Pooling per-sample uniques"
  rm -f "${SHARED}/pooled.uniques.fa"
  find "$PUNI" -maxdepth 1 -type f -name '*.uniques.fa' -print0 | xargs -0 cat -- > "${SHARED}/pooled.uniques.fa"

  log "Global dereplication"
  vsearch --derep_fulllength "${SHARED}/pooled.uniques.fa" \
    --sizein --sizeout --fasta_width 0 \
    --output "${SHARED}/pooled.derep.fa" \
    --threads "$THREADS" \
    2> "${LOGROOT}/derep.log"

  log "De novo chimera removal"
  vsearch --uchime3_denovo "${SHARED}/pooled.derep.fa" \
    --nonchimeras "${SHARED}/pooled.derep.nochim.fa" \
    --threads "$THREADS" \
    2> "${LOGROOT}/uchime3_denovo.log"

  log "Filtering tagged uniques by non-chimeric whitelist"
  python3 - "${SHARED}/pooled.derep.nochim.fa" "${SHARED}/pooled.uniques.fa" "${SHARED}/pooled.uniques.nochim.fa" <<'PY'
import sys
f_nochim, f_tagged, f_out = sys.argv[1], sys.argv[2], sys.argv[3]

def fasta_iter(path):
    h = None
    seq = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if h is not None:
                    yield h, ''.join(seq).strip().upper()
                h = line[1:].strip()
                seq = []
            else:
                seq.append(line.strip())
    if h is not None:
        yield h, ''.join(seq).strip().upper()

ok = {s for _, s in fasta_iter(f_nochim)}
kept = 0
with open(f_out, 'w') as out:
    for h, s in fasta_iter(f_tagged):
        if s in ok:
            out.write(f'>{h}\n{s}\n')
            kept += 1
print(f'[OK] kept nonchimeric tagged uniques: {kept}')
PY
else
  log "Reusing existing ${SHARED}/pooled.uniques.nochim.fa"
fi

log "DONE"
log "Demultiplexed outputs: ${OUT12}/demuxed_12S.fastq.gz and ${OUT16}/demuxed_16S.fastq.gz"
log "Per-sample outputs: ${OUT12}/obi_demuxed_12 and ${OUT16}/obi_demuxed_16"
log "Handoff file for downstream analysis: ${SHARED}/pooled.uniques.nochim.fa"
