#!/bin/bash
# Step 7: haploid population-genetic statistics from the per-cell consensus
# sequences (diversity within patients, divergence and Fst between patients).
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
load_software python3
require_file "$POPMAP_PASS"

mkdir -p "$POPGEN_DIR"
python3 "$PIPELINE_DIR/scripts/popgen_stats.py" \
    --popmap "$POPMAP_PASS" \
    --fasta-dir "$CONS_DIR" \
    --reference "$REF_FA" \
    --min-overlap "$MIN_OVERLAP" \
    --outdir "$POPGEN_DIR"
cat "$POPGEN_DIR/summary.txt"
