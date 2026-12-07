#!/bin/bash
# Step 3: per-cell alignment QC; keep cells with enough covered bases.
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software samtools
require_file "$POPMAP_ALIGNED"

mkdir -p "$QC_DIR"
qc=$QC_DIR/cell_qc.tsv
printf "cell\tpatient\ttotal_reads\tmapped_reads\tduplicates\tcovered_bases\tpct_genome_covered\tmean_depth\tstatus\n" > "$qc"
: > "$POPMAP_PASS"
genome=$(awk '{s+=$2} END {print s}' "$REF_FA.fai")

while IFS=$'\t' read -r cell patient; do
    bam=$BAM_DIR/$cell.bam
    samtools flagstat "$bam" > "$QC_DIR/$cell.flagstat.txt"
    total=$(awk 'NR==1 {print $1}' "$QC_DIR/$cell.flagstat.txt")
    mapped=$(samtools view -c -F 0x904 "$bam")
    dups=$(samtools view -c -F 0x904 -f 0x400 "$bam")
    # covered bases and mean depth, same read filters as the variant caller
    read -r cov depth < <(samtools coverage -q "$MIN_MAPQ" -Q "$MIN_BASEQ" "$bam" |
        awk -v g="$genome" 'NR>1 {c+=$5; d+=$7*($3-$2+1)} END {printf "%d %.3f\n", c, d/g}')
    pct=$(awk -v c="$cov" -v g="$genome" 'BEGIN {printf "%.2f", 100*c/g}')
    if [ "$cov" -ge "$MIN_COVERED_BASES" ]; then
        status=pass; printf "%s\t%s\n" "$cell" "$patient" >> "$POPMAP_PASS"
    else
        status=low_coverage
    fi
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$cell" "$patient" "$total" "$mapped" "$dups" "$cov" "$pct" "$depth" "$status" >> "$qc"
done < "$POPMAP_ALIGNED"

show_table "$qc"
log "Cells passing QC: $(wc -l < "$POPMAP_PASS") of $(wc -l < "$POPMAP_ALIGNED")"
[ -s "$POPMAP_PASS" ] || die "no cell has >= $MIN_COVERED_BASES covered bases"
