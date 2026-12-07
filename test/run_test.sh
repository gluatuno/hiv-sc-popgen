#!/bin/bash
# End-to-end test on simulated data. Needs bwa, samtools, bcftools, python3.
# On Swan:  module load bwa samtools bcftools && bash test/run_test.sh
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(dirname "$HERE")
WORK=${1:-$HERE/test_run}
rm -rf "$WORK"; mkdir -p "$WORK"

python3 "$HERE/simulate_data.py" "$WORK/data"

cat > "$WORK/config.sh" <<CFG
source "$REPO/config.sh"
PROJECT=$WORK/data
READS_DIR=\$PROJECT/reads
REF=\$PROJECT/ref/test_ref.fasta
POPMAP=\$PROJECT/pop/popmap.txt
OUT=$WORK/results
THREADS=2
USE_MODULES=\${USE_MODULES:-no}
CFG

CONFIG=$WORK/config.sh PIPELINE_DIR=$REPO bash "$REPO/run_pipeline.slurm"

python3 "$HERE/check_results.py" "$WORK/data/truth" "$WORK/results"
