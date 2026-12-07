#!/bin/bash
# =============================================================================
# hiv-sc-popgen configuration
# Edit this file, then submit run_pipeline.slurm from the repository folder.
# =============================================================================

# ----- Input / output paths --------------------------------------------------
PROJECT=/work/glu/glu/MGH/081026
READS_DIR=$PROJECT/extracted_reads          # paired-end FASTQ files, one pair per cell
REF=$PROJECT/AF411967/AF411967.fasta        # HIV-1 reference (GenBank AF411967)
POPMAP=$PROJECT/pop/popmap.txt              # <cell_id> TAB <patient_id>
OUT=$PROJECT/hiv_popgen                     # all results go here

# Read file naming. Leave empty to auto-detect common patterns
# (_R1/_R2, _1/_2, .1/.2, _R1_001; .fastq.gz/.fq.gz/.fastq/.fq).
READ1_SUFFIX=""                             # e.g. "_R1.fastq.gz"
READ2_SUFFIX=""                             # e.g. "_R2.fastq.gz"

# ----- Compute ---------------------------------------------------------------
THREADS=${SLURM_CPUS_PER_TASK:-8}

# ----- Software (HCC Swan environment modules) ------------------------------
USE_MODULES=yes                             # "no" = tools already on PATH
MODULES="bwa samtools bcftools"
PYTHON_MODULE=""                            # e.g. "python/3.11"; empty = system python3
TREE_MODULE="fasttree"                      # used by step 8 if RUN_TREE=yes

# ----- Alignment -------------------------------------------------------------
MARK_DUPLICATES=yes                         # flag PCR duplicates (ignored by callers)

# ----- Per-cell haploid calling and consensus --------------------------------
MIN_MAPQ=10                                 # minimum read mapping quality
MIN_BASEQ=20                                # minimum base quality
MAX_DEPTH=100000                            # mpileup per-file depth cap
MIN_DEPTH=2                                 # min reads for a base to be called
MIN_AF=0.8                                  # min fraction of reads supporting the call;
                                            # lower = "mixed" site, masked as N
MIN_COVERED_BASES=50                        # cells with fewer covered bases are excluded

# ----- Population genetics ---------------------------------------------------
MIN_OVERLAP=50                              # min shared called sites to compare two cells

# ----- Pseudo-bulk (cells pooled per patient) --------------------------------
PB_MIN_DEPTH=10                             # min pooled depth to report a site
PB_MIN_FREQ=0.05                            # min minor-allele frequency to report
PB_MIN_ALT_READS=3                          # min reads carrying the minor allele

# ----- Optional phylogeny ----------------------------------------------------
RUN_TREE=yes                                # FastTree on the masked alignment, if available
