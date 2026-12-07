#!/bin/bash
# Step 5: joint haploid SNP calling across all passing cells -> one multi-sample VCF.
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software bcftools
require_file "$POPMAP_PASS"

mkdir -p "$JOINT_DIR"
bamlist=$JOINT_DIR/bams.txt
cut -f1 "$POPMAP_PASS" | sed "s#^#$BAM_DIR/#; s#\$#.bam#" > "$bamlist"
vcf=$JOINT_DIR/all_cells.snps.vcf.gz

log "Joint calling $(wc -l < "$bamlist") cells"
bcftools mpileup -f "$REF_FA" -b "$bamlist" -a FORMAT/AD,FORMAT/DP -q "$MIN_MAPQ" -Q "$MIN_BASEQ" \
    -d "$MAX_DEPTH" -I -Ou 2> "$JOINT_DIR/mpileup.log" |
  bcftools call -mv --ploidy 1 -Ou |
  bcftools view -v snps -Oz -o "$vcf"
bcftools index -f "$vcf"
bcftools stats "$vcf" > "$JOINT_DIR/all_cells.snps.stats.txt"
log "Joint SNPs: $(bcftools view -H "$vcf" | wc -l)  ->  $vcf"
