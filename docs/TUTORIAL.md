# Tutorial: single-cell HIV-1 population genetics on HCC Swan

This tutorial takes HIV-1 reads recovered from single-cell sequencing of CD4+ T cells and turns them into population-genetic results: diversity within each patient, divergence between patients, and evidence of clonal expansion. Each command is explained so you can adapt it to your own data.

**Contents**
1. [Background: why a haploid, coverage-aware approach](#1-background)
2. [Set up on Swan with Open OnDemand](#2-set-up-on-swan)
3. [Prepare the inputs](#3-prepare-the-inputs)
4. [Test the pipeline on simulated data](#4-test-on-simulated-data)
5. [Run the pipeline](#5-run-the-pipeline)
6. [What each step does](#6-what-each-step-does)
7. [Output files](#7-output-files)
8. [Interpreting the results](#8-interpreting-the-results)
9. [Choosing parameters](#9-choosing-parameters)
10. [Troubleshooting](#10-troubleshooting)
11. [Limitations](#11-limitations)

---

## 1. Background

In single-cell RNA or DNA sequencing of HIV-infected people, only a small fraction of each cell's reads come from HIV. Usually just a few hundred reads per cell map to the ~9.7 kb genome. Every cell therefore covers a **different small piece** of the genome.

RADseq tools such as Stacks are a poor fit for this data:

| Stacks assumption | Single-cell HIV reality |
|---|---|
| Diploid genotypes (homozygous or heterozygous) | One provirus per cell, so haploid |
| The same loci are sequenced in most samples | Each cell covers a different region |
| Hardy-Weinberg equilibrium, F<sub>IS</sub>, heterozygosity are meaningful | They don't apply to a haploid virus |

In practice, Stacks drops most loci because few cells share them. Between-patient F<sub>ST</sub> then comes out as `nan` for most patient pairs, and "heterozygous" calls are really mixed reads or errors.

This pipeline instead:

1. Calls each cell as **haploid** with `bcftools call --ploidy 1`.
2. Writes a **consensus sequence per cell in reference coordinates**, with `N` wherever the base could not be called confidently.
3. Calculates every statistic **only over sites called in both cells being compared**, and reports how many sites and cell pairs each estimate rests on.

## 2. Set up on Swan

### 2.1 Open a terminal
1. Go to the Swan Open OnDemand portal (<https://swan-ood.unl.edu>) and log in with your HCC account and Duo.
2. Open **Clusters → Swan Shell Access**.

All commands below are typed in that terminal. To edit files, you can also use **Files → Home Directory**, go to the file, and click **Edit**.

### 2.2 Get the pipeline
Keep the pipeline and large data in `$WORK` (`/work/<group>/<username>`), not `$HOME`:

```bash
cd $WORK
git clone https://github.com/<your-account>/hiv-sc-popgen.git
cd hiv-sc-popgen
```

### 2.3 Check the software
```bash
module load bwa samtools bcftools
bwa 2>&1 | grep Version
samtools --version | head -1
bcftools --version | head -1
python3 --version
```
If a `module load` fails, run `module avail <name>` to see the exact module name and update `MODULES` in `config.sh`. FastTree is optional (`module avail fasttree`).

## 3. Prepare the inputs

The default layout, set in `config.sh`:

```
/work/glu/glu/MGH/081026/
├── extracted_reads/          paired reads, one pair of files per cell
├── AF411967/AF411967.fasta   HIV-1 reference (GenBank AF411967)
└── pop/popmap.txt            cell <TAB> patient
```

### 3.1 Reads
Each cell needs two files whose names start with the cell ID from the popmap. These naming styles are detected automatically:

```
<cell>_R1.fastq.gz / <cell>_R2.fastq.gz      <cell>_R1_001.fastq.gz / _R2_001
<cell>_1.fastq.gz  / <cell>_2.fastq.gz       <cell>.1.fq.gz / <cell>.2.fq.gz
(also .fq.gz, and uncompressed .fastq / .fq)
```

If your files use a different pattern, set `READ1_SUFFIX` and `READ2_SUFFIX` in `config.sh`.

Check what you have:
```bash
ls /work/glu/glu/MGH/081026/extracted_reads | head
```

### 3.2 Popmap
A two-column, tab-separated file: cell ID and patient ID. One line per cell:

```
1031_CD4_3_18	1031
1031_CD4_6_89	1031
1548_CD4_2_67	1548
```

Windows line endings, blank lines and a `Sample  Population` header line are cleaned up automatically. If you keep the popmap in Excel, save it as **Text (Tab delimited)**. See `example/popmap.example.txt`.

### 3.3 Reference
Any FASTA works. The pipeline copies it, uppercases it and indexes it. If the FASTA holds more than one sequence, the per-cell consensus joins them end to end in FASTA order.

### 3.4 Edit `config.sh`
```bash
nano config.sh
```
Usually you only need to change the five paths at the top. Every run saves a copy of the settings it used as `$OUT/config.used.sh`.

## 4. Test on simulated data

Before running on real data, check that everything works on a small simulated data set: 3 patients, 16 cells, one cell with no HIV reads and one with no read files.

```bash
module load bwa samtools bcftools
bash test/run_test.sh
```

The test simulates the data, runs all 8 steps and compares every consensus base with the true sequence. It should end with:

```
Consensus accuracy: 1.00000 (0 wrong of ... called bases)
TEST PASSED
```

## 5. Run the pipeline

### 5.1 Submit the job
From the `hiv-sc-popgen` folder:
```bash
sbatch run_pipeline.slurm
```
Or use **Jobs → Job Composer** in OnDemand: choose *From Specified Path*, pick the `hiv-sc-popgen` folder, set the script to `run_pipeline.slurm`, and click **Submit**.

### 5.2 Monitor
```bash
squeue -u $USER
tail -f hiv_sc_popgen_<jobid>.out
```
The resources in the header of `run_pipeline.slurm` (8 CPUs, 16 GB, 12 h) are plenty for dozens of cells. For hundreds of cells, raise `--time`.

### 5.3 Re-run some steps
Each step reads the previous step's output, and alignment skips cells that already have a BAM. After changing calling or statistics parameters, you only need to re-run the later steps:
```bash
sbatch --export=ALL,STEPS="4 5 6 7 8" run_pipeline.slurm
```
To re-align from scratch, delete `$OUT/bam` first.

You can also run a single step interactively, for example in an OnDemand desktop or an `srun --pty bash` session:
```bash
bash scripts/07_popgen.sh
```

## 6. What each step does

### Step 1: reference and popmap
```bash
samtools faidx reference.fasta
bwa index -p reference reference.fasta
```
Also writes `popmap.clean.tsv`.

### Step 2: alignment
For each cell:
```bash
bwa mem -t 8 -R "@RG\tID:<cell>\tSM:<cell>" reference R1.fq.gz R2.fq.gz |
  samtools fixmate -m - - |
  samtools sort -o tmp.bam -
samtools markdup tmp.bam <cell>.bam
```
- **Read group:** names the sample inside the BAM, which the joint VCF needs.
- **Duplicates:** `markdup` **flags** PCR duplicates rather than deleting them. `samtools` and `bcftools` then ignore flagged reads, so one amplified molecule doesn't look like independent support for a base. Set `MARK_DUPLICATES=no` to keep them.
- **Missing reads:** cells with no read files are listed in `cells_missing_reads.txt` and skipped.

### Step 3: QC
For each cell, the step counts total and mapped reads, duplicates, covered bases and mean depth (`samtools coverage`, same quality filters as the caller). Cells with fewer than `MIN_COVERED_BASES` covered bases are excluded. The kept cells are written to `popmap.pass.tsv`.

### Step 4: haploid calling and consensus per cell
```bash
bcftools mpileup -f reference.fasta -a AD,DP -q 10 -Q 20 -I <cell>.bam |
  bcftools call -m --ploidy 1        # every covered site, not only variants
```
Each reference position becomes:
- **`N`**: fewer than `MIN_DEPTH` reads, or no call
- **`N`, counted as mixed**: the called base is supported by less than `MIN_AF` of the reads. That suggests more than one provirus in the cell, contamination or errors.
- **otherwise**: the called base (reference or SNP)

Indels are skipped (`-I`) so every consensus stays exactly as long as the reference and position *i* means the same thing in every cell.

### Step 5: joint VCF
Joint `bcftools call -mv --ploidy 1` across all passing cells. This gives one standard multi-sample VCF (`GT` = 0/1/., plus `AD` and `DP`) for downstream tools such as R/vcfR, scikit-allel or PLINK with haploid settings.

### Step 6: pseudo-bulk
For each patient, read counts are summed across that patient's cells at every position. A site is reported when:
- pooled depth is at least `PB_MIN_DEPTH`
- minor-allele frequency is at least `PB_MIN_FREQ`
- at least `PB_MIN_ALT_READS` reads carry the minor allele

This shows within-patient variant frequencies even where no two cells overlap.

### Step 7: population genetics (`scripts/popgen_stats.py`)
Using the consensus sequences:

| Statistic | Definition |
|---|---|
| p-distance (cell pair) | differences / sites called in both cells |
| π (patient) | Σ differences / Σ compared sites over all cell pairs in the patient |
| S (patient) | sites called in ≥ 2 of the patient's cells that carry ≥ 2 alleles |
| Dxy (patient pair) | Σ differences / Σ compared sites over cell pairs with one cell from each patient |
| F<sub>ST</sub> (Hudson) | 1 − mean(π<sub>A</sub>, π<sub>B</sub>) / Dxy |

A cell pair only counts if the two cells share at least `MIN_OVERLAP` called sites.

### Step 8: tree (optional)
`FastTree -nt -gtr -gamma` on `alignment.fasta`. The alignment includes the reference, which you can use to root the tree.

## 7. Output files

Everything is under `OUT` (default `/work/glu/glu/MGH/081026/hiv_popgen`):

```
hiv_popgen/
├── config.used.sh                settings of the last run
├── popmap.clean.tsv              cleaned popmap
├── popmap.aligned.tsv            cells with read files
├── popmap.pass.tsv               cells passing QC (used from step 4 on)
├── cells_missing_reads.txt       popmap cells with no read files
├── ref/                          reference copy + bwa/samtools indexes
├── bam/<cell>.bam(.bai)          sorted, duplicate-marked alignments
├── qc/cell_qc.tsv                ★ per-cell reads, duplicates, coverage, pass/fail
├── calls/
│   ├── <cell>.allsites.vcf.gz    haploid calls at every covered site
│   ├── <cell>.snps.vcf.gz        SNPs vs. the reference
│   └── cell_call_stats.tsv       called bases, SNPs, masked mixed sites per cell
├── consensus/<cell>.fasta        consensus per cell (reference coordinates, N = not called)
├── joint/all_cells.snps.vcf.gz   ★ multi-sample haploid SNP VCF
├── pseudobulk/
│   ├── pseudobulk_summary.tsv    ★ per-patient covered and variable sites
│   └── <patient>.variants.tsv    within-patient minor variants and frequencies
├── popgen/
│   ├── summary.txt               ★ readable summary of π, S, Dxy, F_ST
│   ├── patient_diversity.tsv     π, S and the data behind them, per patient
│   ├── patient_pairs.tsv         Dxy and Hudson F_ST per patient pair
│   ├── pairwise_distances.tsv    every cell pair: shared sites, differences, p-distance
│   ├── cell_coverage.tsv         called sites and differences from the reference per cell
│   ├── variable_sites.tsv        each variable position with allele counts per patient
│   └── alignment.fasta           reference + all cells, for phylogenetics
└── tree/cells.fasttree.nwk       tree (if FastTree is available)
```
★ = start here.

## 8. Interpreting the results

### 8.1 Always check how much data supports a number
Every estimate comes with `cell_pairs_compared` and `compared_sites`. A π based on one cell pair and 150 shared sites is an anecdote, not a population estimate. As a rough guide:
- Fewer than ~3 cell pairs or ~500 compared sites: describe it, don't test it.
- `NA`: no cell pairs had enough shared coverage.

### 8.2 Within-patient diversity (π, S)
- **π ≈ 0, cells identical over long overlaps:** consistent with **clonal expansion** of infected cells, i.e. one provirus in many cells.
- **Higher π:** a more diverse reservoir, for example infection before treatment was started, or ongoing replication.
- Look at `pairwise_distances.tsv` for pairs with `p_distance = 0` over many shared sites. These are candidate clones.

### 8.3 Between-patient divergence (Dxy, F<sub>ST</sub>)
Each person's infection is a separate lineage, so Dxy between patients is normally much larger than π within a patient, and F<sub>ST</sub> is close to 1. That is expected, not a discovery. These values mainly confirm the cells were assigned to the right patients and that there is no cross-contamination: a cell much closer to another patient's cells than to its own patient's should be investigated.

### 8.4 Mixed sites
`mixed_sites_masked` in `calls/cell_call_stats.tsv` counts positions where the reads in one cell disagree. A few can come from errors. Many suggest a doublet (two cells captured together), multiple proviruses in one cell, or ambient RNA contamination.

### 8.5 Pseudo-bulk
`pseudobulk/<patient>.variants.tsv` lists within-patient polymorphisms with their frequencies. `cells_covered` shows how many cells contribute reads at the site. A "variant" seen in only one cell is less reliable than one shared by several cells.

### 8.6 Tree
Open `tree/cells.fasttree.nwk` in iTOL, FigTree or R (`ape::read.tree`). Cells from one patient should form one group. Groups of identical sequences show clones. Branch lengths between cells that barely overlap are unreliable.

## 9. Choosing parameters

| Parameter | Default | Raise it when | Lower it when |
|---|---|---|---|
| `MIN_MAPQ` | 10 | Off-target reads map to HIV | A divergent reference gives low MAPQ |
| `MIN_BASEQ` | 20 | — | Libraries have low quality scores |
| `MIN_DEPTH` | 2 | You want higher-confidence calls | Coverage is extremely sparse (1 = single-read calls, more errors) |
| `MIN_AF` | 0.8 | — | Never below 0.5 for haploid calls |
| `MIN_COVERED_BASES` | 50 | You want only well-covered cells | — |
| `MIN_OVERLAP` | 50 | You want more reliable pairwise estimates | Too few pairs are being compared |
| `MARK_DUPLICATES` | yes | — | Set `no` if reads carry UMIs that were already collapsed |
| `PB_MIN_FREQ` / `PB_MIN_ALT_READS` | 0.05 / 3 | Too many low-frequency error sites | Pooled depth is very high |

**Reference choice:** reads map better to a reference that's close to your viruses. If many reads have low MAPQ or are heavily soft-clipped, try a reference of the same subtype (for example HXB2, K03455, for subtype B), or build a consensus per patient and use that as the reference.

## 10. Troubleshooting

| Symptom | Fix |
|---|---|
| `submit this job from the hiv-sc-popgen folder` | `cd` into the repository before `sbatch` |
| `'bwa' not found` | Run `module avail bwa` and fix `MODULES` in `config.sh` |
| Many cells in `cells_missing_reads.txt` | File names don't match: check `ls extracted_reads`, then set `READ1_SUFFIX`/`READ2_SUFFIX` |
| Most cells `low_coverage` | Lower `MIN_COVERED_BASES`; check `qc/<cell>.flagstat.txt` for the mapping rate |
| `patient_pairs.tsv` mostly `NA` | Too little overlap between cells: lower `MIN_OVERLAP`, or rely on pseudo-bulk |
| Many `mixed_sites_masked` | Doublets or contamination; review the cells involved |
| Job stops partway | Read `hiv_sc_popgen_<jobid>.err`, fix the problem, resubmit with `STEPS` starting at the failed step |

## 11. Limitations

- **Sparse coverage:** with only a few hundred bases called per cell, many statistics rest on very few comparisons. Report the number of cells, pairs and sites along with every estimate.
- **Indels are ignored:** only substitutions are analysed.
- **Expressed vs. integrated sequence:** from scRNA-seq you see expressed HIV RNA, which may not represent the whole reservoir, including defective or silent proviruses.
- **Hypermutation:** APOBEC3G/F-driven G→A hypermutation can inflate diversity. Consider screening consensus sequences with the LANL Hypermut tool and excluding hypermutated cells.
- **Recombination:** π, Dxy and F<sub>ST</sub> don't need a tree, but phylogenies of recombining HIV sequences should be read with care.
