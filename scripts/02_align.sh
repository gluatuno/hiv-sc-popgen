#!/bin/bash
# Step 2: align each cell's paired reads with bwa mem, sort, mark duplicates.
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software bwa samtools
require_file "$BWA_DB.bwt"
require_file "$POPMAP_CLEAN"

mkdir -p "$BAM_DIR"
: > "$POPMAP_ALIGNED"
missing=$OUT/cells_missing_reads.txt
: > "$missing"

while IFS=$'\t' read -r cell patient; do
    bam=$BAM_DIR/$cell.bam
    if ! pair=$(find_pair "$cell"); then
        echo "$cell" >> "$missing"
        echo "WARNING: no paired reads for $cell in $READS_DIR" >&2
        continue
    fi
    read -r r1 r2 <<< "$pair"

    if [ ! -s "$bam" ]; then
        log "Aligning $cell"
        tmp=$BAM_DIR/$cell.tmp.bam
        bwa mem -t "$THREADS" -R "@RG\tID:$cell\tSM:$cell\tPL:ILLUMINA" \
            "$BWA_DB" "$r1" "$r2" 2> "$BAM_DIR/$cell.bwa.log" |
          samtools fixmate -m - - |
          samtools sort -@ "$THREADS" -o "$tmp" -
        if [ "$MARK_DUPLICATES" = yes ]; then
            samtools markdup -@ "$THREADS" -s "$tmp" "$bam" 2> "$BAM_DIR/$cell.markdup.log"
            rm -f "$tmp"
        else
            mv "$tmp" "$bam"
        fi
        samtools index "$bam"
    fi
    printf "%s\t%s\n" "$cell" "$patient" >> "$POPMAP_ALIGNED"
done < "$POPMAP_CLEAN"

log "Aligned cells: $(wc -l < "$POPMAP_ALIGNED"); missing reads: $(wc -l < "$missing")"
[ -s "$POPMAP_ALIGNED" ] || die "no cells were aligned; check READS_DIR and file names"
