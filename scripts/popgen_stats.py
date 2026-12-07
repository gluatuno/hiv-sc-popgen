#!/usr/bin/env python3
"""Haploid population-genetic statistics for single-cell HIV consensus sequences.

Every cell has one consensus sequence in reference coordinates, with N where the
base could not be called. Each statistic is computed only over sites called in
the cells being compared, so sparse, non-overlapping coverage is handled
explicitly instead of being treated as missing genotypes.

Statistics
  cell pair     p-distance = differences / sites called in both cells
  patient       pi  = sum(differences) / sum(compared sites) over cell pairs
                     within the patient (nucleotide diversity)
                S   = segregating sites (>= 2 alleles among the patient's cells)
  patient pair  Dxy = sum(differences) / sum(compared sites) over cell pairs
                     with one cell from each patient (absolute divergence)
                Fst = 1 - mean(pi_A, pi_B) / Dxy (Hudson et al. 1992)

Only the Python 3 standard library is used.
"""
import argparse
import itertools
import os
import sys
from collections import Counter, defaultdict

BASES = set("ACGT")


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    break  # first record only (consensus files have one)
                name = line[1:].split()[0]
            else:
                chunks.append(line.upper())
    return name, "".join(chunks)


def read_reference(path):
    seqs, name, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs.append("".join(chunks))
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line.upper())
    if name is not None:
        seqs.append("".join(chunks))
    return "".join(seqs)  # contigs concatenated, same as the consensus step


def compare(a, b):
    """Return (sites called in both, differences)."""
    n = d = 0
    for x, y in zip(a, b):
        if x in BASES and y in BASES:
            n += 1
            if x != y:
                d += 1
    return n, d


def fmt(x, digits=6):
    return "NA" if x is None else f"{x:.{digits}f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--popmap", required=True, help="cell<TAB>patient")
    ap.add_argument("--fasta-dir", required=True, help="folder with <cell>.fasta")
    ap.add_argument("--reference", required=True, help="reference FASTA")
    ap.add_argument("--min-overlap", type=int, default=50,
                    help="min sites called in both cells to compare a pair")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    ref = read_reference(args.reference)
    L = len(ref)

    cells, patient_of = [], {}
    with open(args.popmap) as fh:
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2 or not parts[0]:
                continue
            cells.append(parts[0])
            patient_of[parts[0]] = parts[1]

    seqs = {}
    for c in cells:
        path = os.path.join(args.fasta_dir, f"{c}.fasta")
        if not os.path.exists(path):
            print(f"WARNING: no consensus for {c}; skipped", file=sys.stderr)
            continue
        _, s = read_fasta(path)
        if len(s) != L:
            sys.exit(f"ERROR: {c} consensus length {len(s)} != reference length {L}")
        seqs[c] = s
    cells = [c for c in cells if c in seqs]
    if not cells:
        sys.exit("ERROR: no consensus sequences found")

    patients = sorted({patient_of[c] for c in cells})
    by_patient = defaultdict(list)
    for c in cells:
        by_patient[patient_of[c]].append(c)

    # --- per-cell coverage --------------------------------------------------
    called = {c: sum(1 for x in seqs[c] if x in BASES) for c in cells}
    with open(os.path.join(args.outdir, "cell_coverage.tsv"), "w") as out:
        out.write("cell\tpatient\tcalled_sites\tpct_genome_called\tdiffs_vs_reference\n")
        for c in cells:
            _, dref = compare(seqs[c], ref)
            out.write(f"{c}\t{patient_of[c]}\t{called[c]}\t{100 * called[c] / L:.2f}\t{dref}\n")

    # --- all cell pairs -----------------------------------------------------
    pair_rows = []
    within = defaultdict(lambda: [0, 0, 0])       # patient -> [pairs, sites, diffs]
    between = defaultdict(lambda: [0, 0, 0])      # (pA, pB) -> [pairs, sites, diffs]
    for a, b in itertools.combinations(cells, 2):
        n, d = compare(seqs[a], seqs[b])
        used = n >= args.min_overlap
        pair_rows.append((a, b, n, d, used))
        if not used:
            continue
        pa, pb = patient_of[a], patient_of[b]
        acc = within[pa] if pa == pb else between[tuple(sorted((pa, pb)))]
        acc[0] += 1
        acc[1] += n
        acc[2] += d

    with open(os.path.join(args.outdir, "pairwise_distances.tsv"), "w") as out:
        out.write("cell_1\tpatient_1\tcell_2\tpatient_2\tshared_sites\tdifferences\t"
                  "p_distance\tused\n")
        for a, b, n, d, used in pair_rows:
            p = d / n if n else None
            out.write(f"{a}\t{patient_of[a]}\t{b}\t{patient_of[b]}\t{n}\t{d}\t"
                      f"{fmt(p)}\t{'yes' if used else 'no'}\n")

    # --- segregating sites and per-site allele table ------------------------
    seg = Counter()
    sites_ge2 = Counter()
    site_rows = []
    for i in range(L):
        overall = Counter()
        per_pat = defaultdict(Counter)
        for c in cells:
            x = seqs[c][i]
            if x in BASES:
                overall[x] += 1
                per_pat[patient_of[c]][x] += 1
        for p, cnt in per_pat.items():
            if sum(cnt.values()) >= 2:
                sites_ge2[p] += 1
                if len(cnt) > 1:
                    seg[p] += 1
        if len(overall) > 1 or (overall and ref[i] not in overall):
            site_rows.append((i + 1, ref[i], sum(overall.values()), overall, per_pat))

    with open(os.path.join(args.outdir, "variable_sites.tsv"), "w") as out:
        out.write("pos\tref\tcells_called\tallele_counts\t" + "\t".join(patients) + "\n")
        for pos, r, n, overall, per_pat in site_rows:
            def s(cnt):
                return ",".join(f"{k}:{v}" for k, v in sorted(cnt.items())) or "."
            out.write(f"{pos}\t{r}\t{n}\t{s(overall)}\t"
                      + "\t".join(s(per_pat.get(p, Counter())) for p in patients) + "\n")

    # --- within-patient diversity -------------------------------------------
    pi = {}
    with open(os.path.join(args.outdir, "patient_diversity.tsv"), "w") as out:
        out.write("patient\tcells\tcell_pairs_compared\tcompared_sites\tdifferences\tpi\t"
                  "sites_called_in_ge2_cells\tsegregating_sites\n")
        for p in patients:
            pairs, n, d = within[p] if p in within else (0, 0, 0)
            pi[p] = d / n if n else None
            out.write(f"{p}\t{len(by_patient[p])}\t{pairs}\t{n}\t{d}\t{fmt(pi[p])}\t"
                      f"{sites_ge2[p]}\t{seg[p]}\n")

    # --- between-patient divergence and Fst ---------------------------------
    with open(os.path.join(args.outdir, "patient_pairs.tsv"), "w") as out:
        out.write("patient_1\tpatient_2\tcell_pairs_compared\tcompared_sites\tdifferences\t"
                  "dxy\tpi_1\tpi_2\thudson_fst\n")
        for pa, pb in itertools.combinations(patients, 2):
            pairs, n, d = between.get((pa, pb), (0, 0, 0))
            dxy = d / n if n else None
            fst = None
            if dxy and pi[pa] is not None and pi[pb] is not None:
                fst = 1 - ((pi[pa] + pi[pb]) / 2) / dxy
            out.write(f"{pa}\t{pb}\t{pairs}\t{n}\t{d}\t{fmt(dxy)}\t{fmt(pi[pa])}\t"
                      f"{fmt(pi[pb])}\t{fmt(fst, 4)}\n")

    # --- alignment for phylogenetics ----------------------------------------
    with open(os.path.join(args.outdir, "alignment.fasta"), "w") as out:
        out.write(f">REFERENCE\n{ref}\n")
        for c in cells:
            out.write(f">{c}\n{seqs[c]}\n")

    # --- human-readable summary ---------------------------------------------
    lines = [
        "Single-cell HIV haploid population genetics summary",
        f"Reference length: {L} bp; cells analysed: {len(cells)}; patients: {len(patients)}",
        f"Cell pairs need >= {args.min_overlap} shared called sites to be compared.",
        "",
        "Within-patient diversity",
        f"{'patient':<12}{'cells':>6}{'pairs':>7}{'sites':>9}{'pi':>11}{'S':>5}",
    ]
    for p in patients:
        pairs, n, _ = within[p] if p in within else (0, 0, 0)
        lines.append(f"{p:<12}{len(by_patient[p]):>6}{pairs:>7}{n:>9}{fmt(pi[p], 5):>11}{seg[p]:>5}")
    lines += ["", "Between-patient divergence",
              f"{'pair':<22}{'pairs':>7}{'sites':>9}{'Dxy':>11}{'Fst':>9}"]
    for pa, pb in itertools.combinations(patients, 2):
        pairs, n, d = between.get((pa, pb), (0, 0, 0))
        dxy = d / n if n else None
        fst = None
        if dxy and pi[pa] is not None and pi[pb] is not None:
            fst = 1 - ((pi[pa] + pi[pb]) / 2) / dxy
        lines.append(f"{pa + ' vs ' + pb:<22}{pairs:>7}{n:>9}{fmt(dxy, 5):>11}{fmt(fst, 3):>9}")
    lines += ["", "NA = no cell pairs with enough shared coverage.", ""]
    with open(os.path.join(args.outdir, "summary.txt"), "w") as out:
        out.write("\n".join(lines))


if __name__ == "__main__":
    main()
