#!/bin/bash
# Shared setup sourced by every step: config, software, folders, helpers.
set -euo pipefail

PIPELINE_DIR=${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
CONFIG=${CONFIG:-$PIPELINE_DIR/config.sh}
[ -f "$CONFIG" ] || { echo "ERROR: config not found: $CONFIG" >&2; exit 1; }
# shellcheck source=/dev/null
source "$CONFIG"

log() { echo "[$(date '+%F %T')] $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

load_module() {
    [ "${USE_MODULES:-yes}" = yes ] || return 0
    command -v module >/dev/null 2>&1 || return 0
    module load "$1" >/dev/null 2>&1 || echo "WARNING: could not 'module load $1'" >&2
}

load_software() {
    local m
    for m in $MODULES; do load_module "$m"; done
    [ -n "${PYTHON_MODULE:-}" ] && load_module "$PYTHON_MODULE"
    for t in "$@"; do
        command -v "$t" >/dev/null 2>&1 || die "'$t' not found (check MODULES in config.sh)"
    done
}

# Output layout
REF_DIR=$OUT/ref
BAM_DIR=$OUT/bam
QC_DIR=$OUT/qc
CALL_DIR=$OUT/calls
CONS_DIR=$OUT/consensus
JOINT_DIR=$OUT/joint
PB_DIR=$OUT/pseudobulk
POPGEN_DIR=$OUT/popgen
TREE_DIR=$OUT/tree
BWA_DB=$REF_DIR/reference
REF_FA=$REF_DIR/reference.fasta

POPMAP_CLEAN=$OUT/popmap.clean.tsv       # all cells in popmap
POPMAP_ALIGNED=$OUT/popmap.aligned.tsv   # cells with reads and a BAM
POPMAP_PASS=$OUT/popmap.pass.tsv         # cells passing coverage QC

mkdir -p "$OUT"

# Clean popmap: strip CR, drop blank/comment/header lines, force TAB.
clean_popmap() {
    [ -f "$POPMAP" ] || die "popmap not found: $POPMAP"
    sed 's/\r$//' "$POPMAP" |
      awk 'NF>=2 && $1 !~ /^#/ && tolower($1) != "sample" {print $1"\t"$2}' > "$POPMAP_CLEAN"
    [ -s "$POPMAP_CLEAN" ] || die "popmap has no usable lines: $POPMAP"
}

# Print "R1 R2" for a cell, or return 1 if not found.
find_pair() {
    local s=$1 r1 r2 pat
    if [ -n "${READ1_SUFFIX:-}" ]; then
        r1=$READS_DIR/${s}${READ1_SUFFIX}; r2=$READS_DIR/${s}${READ2_SUFFIX}
        [ -f "$r1" ] && [ -f "$r2" ] && { echo "$r1 $r2"; return 0; }
        return 1
    fi
    for pat in "_R1.fastq.gz _R2.fastq.gz" "_R1_001.fastq.gz _R2_001.fastq.gz" \
               "_1.fastq.gz _2.fastq.gz" ".1.fastq.gz .2.fastq.gz" \
               "_R1.fq.gz _R2.fq.gz" "_1.fq.gz _2.fq.gz" ".1.fq.gz .2.fq.gz" \
               "_R1.fastq _R2.fastq" "_1.fastq _2.fastq" ".1.fastq .2.fastq" \
               "_R1.fq _R2.fq" "_1.fq _2.fq" ".1.fq .2.fq"; do
        set -- $pat
        r1=$READS_DIR/${s}$1; r2=$READS_DIR/${s}$2
        if [ -f "$r1" ] && [ -f "$r2" ]; then echo "$r1 $r2"; return 0; fi
    done
    return 1
}

require_file() { [ -s "$1" ] || die "missing $1 (run the earlier step first)"; }

# Print a TSV as aligned columns when `column` is available.
show_table() { if command -v column >/dev/null 2>&1; then column -t -s $'\t' "$1"; else cat "$1"; fi; }
