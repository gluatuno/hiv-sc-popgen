#!/bin/bash
# Step 6: pool each patient's cells and report within-patient allele
# frequencies (minor variants) from summed read counts.
# A site is reported if pooled depth >= PB_MIN_DEPTH, minor-allele frequency
# >= PB_MIN_FREQ and >= PB_MIN_ALT_READS reads carry the minor allele.
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software bcftools
require_file "$POPMAP_PASS"

mkdir -p "$PB_DIR"
summary=$PB_DIR/pseudobulk_summary.tsv
printf "patient\tcells\tsites_depth_ge_%s\tvariable_sites_maf_ge_%s\tmean_minor_freq_at_variable_sites\n" \
    "$PB_MIN_DEPTH" "$PB_MIN_FREQ" > "$summary"

for patient in $(cut -f2 "$POPMAP_PASS" | sort -u); do
    bamlist=$PB_DIR/$patient.bams.txt
    awk -v p="$patient" -v d="$BAM_DIR" '$2 == p {print d "/" $1 ".bam"}' "$POPMAP_PASS" > "$bamlist"
    out=$PB_DIR/$patient.variants.tsv
    log "Pseudo-bulk $patient ($(wc -l < "$bamlist") cells)"

    bcftools mpileup -f "$REF_FA" -b "$bamlist" -a FORMAT/AD -q "$MIN_MAPQ" -Q "$MIN_BASEQ" \
        -d "$MAX_DEPTH" -I -Ou 2> "$PB_DIR/$patient.mpileup.log" |
      bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' |
      awk -v minD="$PB_MIN_DEPTH" -v minF="$PB_MIN_FREQ" -v minA="$PB_MIN_ALT_READS" -v p="$patient" -v out="$out" \
          -v cells="$(wc -l < "$bamlist")" -v sum="$summary" '
        BEGIN { FS = OFS = "\t"
                print "chrom", "pos", "ref", "depth", "cells_covered", "allele_counts", "major", "minor", "minor_reads", "minor_freq" > out }
        {
            na = split($3 "," $4, al, ",")
            delete cnt; tot = 0; cov = 0
            for (s = 5; s <= NF; s++) {
                k = split($s, d, ","); st = 0
                for (i = 1; i <= k; i++) { if (d[i] == ".") d[i] = 0; cnt[i] += d[i]; st += d[i] }
                if (st > 0) cov++
                tot += st
            }
            if (tot < minD) next
            covered++
            maj = 0; mi = 0; ac = ""
            for (i = 1; i <= na; i++) {
                if (al[i] == "<*>" || cnt[i] == 0) continue
                ac = ac (ac == "" ? "" : ",") al[i] ":" cnt[i]
                if (maj == 0 || cnt[i] > cnt[maj]) { mi = maj; maj = i }
                else if (mi == 0 || cnt[i] > cnt[mi]) mi = i
            }
            f = (mi ? cnt[mi] / tot : 0)
            if (f >= minF && cnt[mi] >= minA) {
                nv++; fs += f
                printf "%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s\t%d\t%.4f\n", $1, $2, $3, tot, cov, ac, al[maj], al[mi], cnt[mi], f > out
            }
        }
        END { printf "%s\t%d\t%d\t%d\t%s\n", p, cells, covered, nv, (nv ? sprintf("%.4f", fs / nv) : "NA") >> sum }'
done

show_table "$summary"
