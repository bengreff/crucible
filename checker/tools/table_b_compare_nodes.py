#!/usr/bin/env python3
"""Gate B1 of docs/evidence/TABLE_ALL.md section 5: a widened Table B leaves the existing table's nodes unchanged.

usage: table_b_compare_nodes.py <reference node report> <widened node report>

Both are CRUCIBLE_TABLE_B_NODE_REPORT CSVs from crucible_build_manifold_table. Every reference row (keyed by
candidate, f_H, Z_N, eta and rho as printed) must appear in the widened report with every column identical as printed.
The rows are compared as text, so a stored value that moved in any printed digit fails. The widened report's other
rows (its new f_H nodes) are counted and not compared. Prints PASS or FAIL, the counts and the first ten differences.
"""
import csv
import sys

KEY = ("candidate", "f_H", "Z_N", "eta", "rho")


def read(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return rows, {tuple(r[k] for k in KEY): r for r in rows}


def main():
    ref_rows, ref = read(sys.argv[1])
    new_rows, new = read(sys.argv[2])
    missing, differing, shown = 0, 0, 0
    for key, r in ref.items():
        w = new.get(key)
        if w is None:
            missing += 1
            if shown < 10:
                print(f"  missing in the widened report: {key}")
                shown += 1
            continue
        cols = [c for c in r if c not in KEY and r[c] != w.get(c)]
        if cols:
            differing += 1
            if shown < 10:
                print(f"  differs at {key}: " + ", ".join(f"{c} {r[c]!r} -> {w.get(c)!r}" for c in cols[:4]))
                shown += 1
    extra = sum(1 for k in new if k not in ref)
    ok = missing == 0 and differing == 0 and len(ref) == len(ref_rows)
    print(f"reference rows {len(ref_rows)}, widened rows {len(new_rows)} ({extra} new); missing {missing}, differing {differing}")
    print(f"B1: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
