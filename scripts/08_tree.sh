#!/bin/bash
# Step 8 (optional): approximate maximum-likelihood tree of all cells with FastTree.
source "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
[ "${RUN_TREE:-yes}" = yes ] || { log "RUN_TREE=no; skipping tree"; exit 0; }
[ -n "${TREE_MODULE:-}" ] && load_module "$TREE_MODULE"

aln=$POPGEN_DIR/alignment.fasta
require_file "$aln"
ft=$(command -v FastTree || command -v fasttree || command -v FastTreeMP || true)
if [ -z "$ft" ]; then
    log "FastTree not found; skipping tree (alignment is in $aln for IQ-TREE/RAxML)"
    exit 0
fi
mkdir -p "$TREE_DIR"
"$ft" -nt -gtr -gamma "$aln" > "$TREE_DIR/cells.fasttree.nwk" 2> "$TREE_DIR/fasttree.log"
log "Tree: $TREE_DIR/cells.fasttree.nwk"
