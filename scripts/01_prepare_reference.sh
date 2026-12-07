#!/bin/bash
# Step 1: copy the reference, index it for bwa / samtools, clean the popmap.
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software bwa samtools

mkdir -p "$REF_DIR"
[ -s "$REF" ] || die "reference not found: $REF"

# Uppercase sequence, keep only the first word of each header.
awk '/^>/ {print $1; next} {print toupper($0)}' "$REF" | sed 's/\r$//' > "$REF_FA"
samtools faidx "$REF_FA"
log "Reference: $(cut -f1,2 "$REF_FA.fai" | tr '\t' ' ' | paste -sd ';')"

if [ ! -s "$BWA_DB.bwt" ] || [ "$REF_FA" -nt "$BWA_DB.bwt" ]; then
    log "Building bwa index"
    bwa index -p "$BWA_DB" "$REF_FA" 2> "$REF_DIR/bwa_index.log"
fi

clean_popmap
log "Popmap: $(wc -l < "$POPMAP_CLEAN") cells in $(cut -f2 "$POPMAP_CLEAN" | sort -u | wc -l) patients"
