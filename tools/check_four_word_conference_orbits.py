"""Replay the projection obstruction for three 129-point conference patches."""

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path


RECEIPT = Path("results/conference_four_word_orbits_20261207.json")
CASES = (3452, 4076, 5276)


def projection_values(bound):
    values = {}
    for a, b, c in combinations_with_replacement(range(44), 3):
        if a + b + c != 64 or sorted((a % 3, b % 3, c % 3)) != [0, 0, 1]:
            continue
        norm = a*a + b*b + c*c - a*b - b*c - c*a
        if norm <= bound:
            values.setdefault(norm, []).append([a, b, c])
    return {str(k): values[k] for k in sorted(values)}


def check_case(order):
    q = order//2 - 8*128 - 1
    c = ((1-q)//4) % 64
    if c in {(-f) % 64 for f in range(5)} or any((c+f) % 64 in (0, 42, 62, 63) for f in range(3)):
        raise ValueError("a profile with fewer than four size-64 supports still requires analysis")
    # A nontrivial F3 shift acts in triples. Each triple contributes at most
    # two mismatches, so the combined overlap is at least 84. One singleton
    # per word at the inner origin and the other orbit lengths force residue 0 mod 3.
    overlaps = [c + 64*j for j in range(4) if c+64*j >= 84 and (c+64*j) % 3 == 0]
    report = {"order": order, "seed_field": q, "group": [3, 43], "word_sizes": [64]*4,
              "overlap_mod64": c, "inner_multiplier_subgroup_order": 3,
              "outer_nonzero_shift_overlaps": overlaps}
    if overlaps:
        if overlaps != [c+192]:
            raise ValueError("the F3 axis need not be in the subgroup of small-distance shifts")
        # Other shifts in an F3 coset have equal distances. The only nonzero
        # difference in the projected autocorrelation is at the inner origin.
        deficit = 256 - overlaps[0]
        values = projection_values(deficit)
        possible = [term for term in combinations_with_replacement(map(int, values), 4)
                    if sum(term) == deficit]
        if possible:
            raise ValueError("the projected norm obstruction failed")
        report.update(projected_norm=deficit, projected_word_norms=values)
    return {**report, "rows": "EXCLUDED", "columns": "EXCLUDED"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = [check_case(order) for order in CASES]
    if args.write:
        RECEIPT.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    elif rows != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the projection receipt differs")
    print(json.dumps({"orders": list(CASES), "rows": "EXCLUDED", "columns": "EXCLUDED"}))


if __name__ == "__main__":
    main()
