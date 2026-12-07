#!/usr/bin/env python3
"""Simulate a small single-cell HIV-like dataset to test the pipeline.

Creates, under OUTDIR:
  ref/test_ref.fasta          random 9,719 bp reference
  reads/<cell>_R1.fastq.gz    paired reads (several naming styles, to test detection)
  pop/popmap.txt              cell<TAB>patient (+ one cell with no reads)
  truth/<cell>.fasta          true sequence of each cell (for checking calls)

Patients
  PA: 6 cells; 4 identical (clonal expansion) + 2 with private mutations
  PB: 5 cells; every cell has its own mutations (diverse reservoir)
  PC: 4 cells; one cell has only non-HIV reads (should fail QC)
"""
import gzip
import os
import random
import sys

rng = random.Random(42)
L = 9719
READ_LEN, INSERT_MEAN, INSERT_SD = 100, 300, 40
ERR = 0.003
B = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")


def mutate(seq, n):
    s = list(seq)
    for pos in rng.sample(range(len(s)), n):
        s[pos] = rng.choice([b for b in B if b != s[pos]])
    return "".join(s)


def add_errors(read):
    return "".join(rng.choice([b for b in B if b != c]) if rng.random() < ERR else c for c in read)


def write_pairs(seq, regions, depth, r1_path, r2_path, cell):
    n_pairs = 0
    with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
        for start, end in regions:
            for _ in range(int((end - start) * depth / (2 * READ_LEN))):
                ins = max(READ_LEN + 20, int(rng.gauss(INSERT_MEAN, INSERT_SD)))
                s = rng.randint(start, max(start, end - ins))
                frag = seq[s:s + ins]
                r1 = add_errors(frag[:READ_LEN])
                r2 = add_errors(frag[-READ_LEN:].translate(COMP)[::-1])
                q = "I" * READ_LEN
                n_pairs += 1
                f1.write(f"@{cell}_{n_pairs}/1\n{r1}\n+\n{q}\n")
                f2.write(f"@{cell}_{n_pairs}/2\n{r2}\n+\n{q}\n")


def main(out):
    for d in ("ref", "reads", "pop", "truth"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    ref = "".join(rng.choice(B) for _ in range(L))
    with open(os.path.join(out, "ref", "test_ref.fasta"), "w") as fh:
        fh.write(">TESTREF simulated reference\n")
        for i in range(0, L, 70):
            fh.write(ref[i:i + 70] + "\n")

    hotspots = [(400, 2400), (2200, 4200), (5000, 7000), (7400, 9400)]
    patients = {
        "PA": {"suffix": ("_R1.fastq.gz", "_R2.fastq.gz"), "cells": 6, "clonal": 4, "muts": 6},
        "PB": {"suffix": (".1.fq.gz", ".2.fq.gz"), "cells": 5, "clonal": 0, "muts": 15},
        "PC": {"suffix": ("_1.fastq.gz", "_2.fastq.gz"), "cells": 4, "clonal": 0, "muts": 4},
    }
    popmap = []
    for pid, cfg in patients.items():
        founder = mutate(ref, int(0.03 * L))  # each patient ~3% from the reference
        clone = mutate(founder, cfg["muts"])
        for k in range(1, cfg["cells"] + 1):
            cell = f"{pid}_cell{k}"
            popmap.append((cell, pid))
            seq = clone if k <= cfg["clonal"] else mutate(founder, cfg["muts"])
            regions = rng.sample(hotspots[:3] if pid != "PB" else hotspots, 2)
            r1 = os.path.join(out, "reads", cell + cfg["suffix"][0])
            r2 = os.path.join(out, "reads", cell + cfg["suffix"][1])
            if pid == "PC" and k == 4:  # cell with no HIV reads
                junk = "".join(rng.choice(B) for _ in range(5000))
                write_pairs(junk, [(0, 5000)], 4, r1, r2, cell)
                seq = "N" * L
            else:
                write_pairs(seq, regions, 12, r1, r2, cell)
            with open(os.path.join(out, "truth", cell + ".fasta"), "w") as fh:
                fh.write(f">{cell}\n{seq}\n")
    popmap.append(("PC_cell5_noreads", "PC"))
    with open(os.path.join(out, "pop", "popmap.txt"), "w") as fh:
        for c, p in popmap:
            fh.write(f"{c}\t{p}\r\n")  # Windows line endings on purpose
    print(f"Simulated {len(popmap)} cells in {out}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "test_data")
