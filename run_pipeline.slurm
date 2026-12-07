#!/bin/bash
#SBATCH --job-name=hiv_sc_popgen
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=hiv_sc_popgen_%j.out
#SBATCH --error=hiv_sc_popgen_%j.err

# Runs the whole pipeline. Submit from the repository folder:
#   sbatch run_pipeline.slurm
# Run only some steps:
#   sbatch --export=ALL,STEPS="4 5 6 7 8" run_pipeline.slurm
set -euo pipefail

export PIPELINE_DIR=${PIPELINE_DIR:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}}
export CONFIG=${CONFIG:-$PIPELINE_DIR/config.sh}
STEPS=${STEPS:-"1 2 3 4 5 6 7 8"}

[ -f "$PIPELINE_DIR/scripts/lib.sh" ] ||
    { echo "ERROR: submit this job from the hiv-sc-popgen folder" >&2; exit 1; }

declare -A SCRIPT=(
    [1]=01_prepare_reference.sh [2]=02_align.sh [3]=03_qc.sh [4]=04_call_cells.sh
    [5]=05_joint_vcf.sh [6]=06_pseudobulk.sh [7]=07_popgen.sh [8]=08_tree.sh
)

echo "Pipeline: $PIPELINE_DIR"
echo "Config:   $CONFIG"
echo "Steps:    $STEPS"
OUT_DIR=$(source "$CONFIG"; echo "$OUT")
mkdir -p "$OUT_DIR"
cp "$CONFIG" "$OUT_DIR/config.used.sh"   # record the exact settings of this run
echo "Output:   $OUT_DIR"

for s in $STEPS; do
    echo
    echo "================ Step $s: ${SCRIPT[$s]} ================"
    bash "$PIPELINE_DIR/scripts/${SCRIPT[$s]}"
done
echo
echo "Pipeline finished."
