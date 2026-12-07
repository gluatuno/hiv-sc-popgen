#!/bin/bash
# Step 4: haploid variant calling per cell (bcftools --ploidy 1) and a
# reference-coordinate consensus sequence per cell.
#   - bases with depth < MIN_DEPTH            -> N
#   - bases where the call has < MIN_AF reads -> N (counted as "mixed")
#   - indels are skipped so every consensus stays aligned to the reference
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software bcftools
require_file "$POPMAP_PASS"

mkdir -p "$CALL_DIR" "$CONS_DIR"
stats=$CALL_DIR/cell_call_stats.tsv
printf "cell\tpatient\tcalled_bases\tsnps_vs_reference\tmixed_sites_masked\n" > "$stats"

while IFS=$'\t' read -r cell patient; do
    bam=$BAM_DIR/$cell.bam
    allsites=$CALL_DIR/$cell.allsites.vcf.gz
    log "Calling $cell"

    bcftools mpileup -f "$REF_FA" -a FORMAT/AD,FORMAT/DP -q "$MIN_MAPQ" -Q "$MIN_BASEQ" \
        -d "$MAX_DEPTH" -I -Ou "$bam" 2> "$CALL_DIR/$cell.mpileup.log" |
      bcftools call -m --ploidy 1 -Oz -o "$allsites"
    bcftools index -f "$allsites"
    bcftools view -v snps -Oz -o "$CALL_DIR/$cell.snps.vcf.gz" "$allsites"
    bcftools index -f "$CALL_DIR/$cell.snps.vcf.gz"

    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%AD]\n' "$allsites" |
      awk -v minDP="$MIN_DEPTH" -v minAF="$MIN_AF" -v name="$cell" -v pat="$patient" \
          -v fai="$REF_FA.fai" -v fa="$CONS_DIR/$cell.fasta" -v st="$stats" '
        BEGIN { FS = OFS = "\t"
                while ((getline l < fai) > 0) { split(l, a, "\t"); n++; chr[n] = a[1]; len[a[1]] = a[2] } }
        {
            if ($5 == "." || length($3) != 1) next
            m = split($6, d, ","); tot = 0
            for (i = 1; i <= m; i++) tot += d[i]
            if (tot < minDP) next
            g = $5 + 0
            if (g + 1 > m || d[g + 1] / tot < minAF) { mixed++; next }
            if (g == 0) b = $3
            else { split($4, al, ","); b = al[g]; if (length(b) != 1) next; snps++ }
            seq[$1, $2] = b; called++
        }
        END {
            printf ">%s\n", name > fa
            for (i = 1; i <= n; i++) {
                c = chr[i]; s = ""
                for (p = 1; p <= len[c]; p++) s = s (((c, p) in seq) ? seq[c, p] : "N")
                print s > fa
            }
            print name, pat, called + 0, snps + 0, mixed + 0 >> st
        }'
done < "$POPMAP_PASS"

show_table "$stats"
