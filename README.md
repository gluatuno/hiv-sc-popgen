# hiv-sc-popgen

A reproducible pipeline for **population genetics of HIV-1 reads recovered from single-cell sequencing**, built for the [HCC Swan](https://hcc.unl.edu/docs/) cluster (SLURM + environment modules).

Each cell carries one integrated HIV-1 sequence, so cells are treated as **haploid**. The pipeline aligns reads to a reference with `bwa`, calls variants with `bcftools --ploidy 1`, builds a consensus sequence per cell in reference coordinates, and then calculates statistics that account for each cell covering only a small part of the genome:

- diversity within each patient (π, segregating sites)
- divergence (Dxy) and Hudson F<sub>ST</sub> between patients
- pairwise distances between cells (to spot clonal expansions)
- allele frequencies within each patient from pooled reads ("pseudo-bulk")
- a multi-cell VCF and an alignment for building a tree

```
reads (per cell) ─ bwa mem ─ samtools sort/markdup ─ QC ─┬─ bcftools call --ploidy 1 (per cell) ─ consensus ─ popgen_stats.py ─ FastTree
                                                         ├─ bcftools call --ploidy 1 (all cells) ─ joint VCF
                                                         └─ bcftools mpileup (cells pooled per patient) ─ minor-variant frequencies
```

## Quick start on HCC Swan

```bash
cd $WORK
git clone https://github.com/<your-account>/hiv-sc-popgen.git
cd hiv-sc-popgen
nano config.sh            # set PROJECT, READS_DIR, REF, POPMAP, OUT
sbatch run_pipeline.slurm
```

Default inputs in `config.sh`:

| Input | Path |
|---|---|
| Project | `/work/glu/glu/MGH/081026` |
| Paired reads | `$PROJECT/extracted_reads/` |
| Reference | `$PROJECT/AF411967/AF411967.fasta` |
| Popmap (`cell<TAB>patient`) | `$PROJECT/pop/popmap.txt` |
| Results | `$PROJECT/hiv_popgen/` |

To test the installation on simulated data first (takes about a minute):

```bash
module load bwa samtools bcftools
bash test/run_test.sh
```

## Documentation

**[docs/TUTORIAL.md](docs/TUTORIAL.md)**: a step-by-step walkthrough. It covers Open OnDemand, setting up inputs, running and re-running steps, every output file, how to interpret the results, choosing parameters, and limitations.

## Steps

| Step | Script | What it does |
|---|---|---|
| 1 | `01_prepare_reference.sh` | Copy and index the reference; clean the popmap |
| 2 | `02_align.sh` | `bwa mem` → `samtools fixmate/sort/markdup` per cell |
| 3 | `03_qc.sh` | Reads, duplicates and genome coverage per cell; drop cells with too little coverage |
| 4 | `04_call_cells.sh` | Haploid calls per cell and a masked consensus sequence |
| 5 | `05_joint_vcf.sh` | Joint haploid SNP calls across all cells (multi-sample VCF) |
| 6 | `06_pseudobulk.sh` | Allele frequencies within each patient from pooled cells |
| 7 | `07_popgen.sh` | π, S, Dxy, F<sub>ST</sub>, pairwise distances, alignment |
| 8 | `08_tree.sh` | FastTree phylogeny (optional) |

## Requirements

- `bwa` ≥ 0.7.17, `samtools` ≥ 1.10, `bcftools` ≥ 1.10, `python3` ≥ 3.6 (standard library only)
- optional: `FastTree`
- SLURM. On a machine without SLURM, run `bash run_pipeline.slurm` directly.

## Citation

If you use this pipeline, please cite the tools it runs:

- Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv:1303.3997*
- Danecek P. *et al.* (2021) Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008
- Hudson R.R., Slatkin M., Maddison W.P. (1992) Estimation of levels of gene flow from DNA sequence data. *Genetics* 132:583–589
- Nei M., Li W.-H. (1979) Mathematical model for studying genetic variation in terms of restriction endonucleases. *PNAS* 76:5269–5273
- Price M.N., Dehal P.S., Arkin A.P. (2010) FastTree 2. *PLoS ONE* 5:e9490

## License

MIT
