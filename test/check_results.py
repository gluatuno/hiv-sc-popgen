#!/usr/bin/env python3
"""Compare pipeline consensus sequences with the simulated truth."""
import csv
import os
import sys

truth_dir, res = sys.argv[1], sys.argv[2]
cons_dir = os.path.join(res, "consensus")
ok = True
total_called = total_wrong = 0
for f in sorted(os.listdir(cons_dir)):
    cell = f[:-6]
    seq = open(os.path.join(cons_dir, f)).read().split("\n", 1)[1].replace("\n", "")
    true = open(os.path.join(truth_dir, f)).read().split("\n", 1)[1].replace("\n", "")
    called = sum(c != "N" for c in seq)
    wrong = sum(1 for a, b in zip(seq, true) if a != "N" and a != b)
    total_called += called
    total_wrong += wrong
    print(f"{cell:<20} called={called:>5} wrong={wrong}")
acc = 1 - total_wrong / total_called
print(f"Consensus accuracy: {acc:.5f} ({total_wrong} wrong of {total_called} called bases)")
if acc < 0.999:
    ok = False

qc = {r["cell"]: r["status"] for r in csv.DictReader(open(os.path.join(res, "qc", "cell_qc.tsv")), delimiter="\t")}
if qc.get("PC_cell4") != "low_coverage":
    print("FAIL: PC_cell4 (no HIV reads) should fail QC"); ok = False
if "PC_cell5_noreads" not in open(os.path.join(res, "cells_missing_reads.txt")).read():
    print("FAIL: PC_cell5_noreads should be reported as missing"); ok = False

div = {r["patient"]: r for r in csv.DictReader(open(os.path.join(res, "popgen", "patient_diversity.tsv")), delimiter="\t")}
print("Within-patient pi:", {p: r["pi"] for p, r in div.items()})
if not (float(div["PA"]["pi"]) < float(div["PB"]["pi"])):
    print("FAIL: clonal patient PA should have lower pi than diverse patient PB"); ok = False

print("TEST PASSED" if ok else "TEST FAILED")
sys.exit(0 if ok else 1)
