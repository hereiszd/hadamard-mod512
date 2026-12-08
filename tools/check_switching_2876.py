"""Verify a lower bound on rectangular sign switches of the 2876 control."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np


CONTROL = Path("data/sources/yum/M256_2876.packed")
RECEIPT = Path("results/rectangular_switching_2876.json")
ORDER = 2876
WIDTH = 513


def check():
    raw = CONTROL.read_bytes()
    byte_width = (ORDER+7)//8
    packed = np.frombuffer(raw, dtype=np.uint8).reshape(ORDER, byte_width)
    bits = np.unpackbits(packed, axis=1, bitorder="little")[:, :ORDER]
    report = {"order": ORDER, "source": CONTROL.as_posix(), "sha256_packed_rows": sha256(raw).hexdigest(),
              "positions_zero_based": [0, WIDTH-1], "positions_are_inclusive": True}
    for side, array in (("rows", bits), ("columns", bits.T)):
        vectors = [int.from_bytes(v, "little") for v in np.packbits(array[:WIDTH], axis=1, bitorder="little")]
        dots = Counter(ORDER-2*(a^b).bit_count() for a, b in combinations(vectors, 2))
        if any(dot % 512 == 0 for dot in dots):
            raise ValueError(f"the first {WIDTH} {side} do not form a clique of violations")
        report[side] = {"pairs_checked": sum(dots.values()),
                        "inner_products": {str(dot): count for dot, count in sorted(dots.items())},
                        "minimum_rectangular_switches": (WIDTH-1).bit_length()}
    return report


def patch_change_bound():
    raw = CONTROL.read_bytes()
    byte_width = (ORDER+7)//8
    packed = np.frombuffer(raw, dtype=np.uint8).reshape(ORDER, byte_width)
    bits = np.unpackbits(packed, axis=1, bitorder="little")[:, :ORDER]
    groups = 4
    repeated = groups * WIDTH
    outside = ORDER - repeated
    contrasts = groups * (WIDTH - 1)
    report = {"order": ORDER, "source": CONTROL.as_posix(), "sha256_packed_rows": sha256(raw).hexdigest(),
              "clone_groups": groups, "group_width": WIDTH, "patch_order": repeated,
              "external_width": outside, "contrast_dimension": contrasts, "modulus": 512}
    for side, array in (("rows", bits), ("columns", bits.T)):
        boundary = array[:repeated, repeated:].reshape(groups, WIDTH, outside)
        if np.any(boundary != boundary[:, :1]):
            raise ValueError(f"the external boundary is not constant on the {side} clone groups")
        words = [int.from_bytes(row, "little") for row in np.packbits(array[:repeated], axis=1, bitorder="little")]
        violations = 0
        for i, word in enumerate(words):
            for j in range(i):
                expected = 256 if i//WIDTH == j//WIDTH else 0
                if (ORDER-2*(word ^ words[j]).bit_count()) % 512 != expected:
                    raise ValueError(f"an input {side} Gram residue differs from the clone-group pattern")
                violations += expected != 0
        report[side] = {"checked_pairs": repeated*(repeated-1)//2, "violations_within_clone_groups": violations,
                        "outside_only_repair_possible": False, "minimum_changed_patch_lines": (contrasts-outside+1)//2,
                        "patch_line_orientation": "columns" if side == "rows" else "rows"}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--patch-change-bound", type=Path)
    args = parser.parse_args()
    if args.patch_change_bound:
        report = patch_change_bound()
        args.patch_change_bound.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
        print(json.dumps(report))
        return
    report = check()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    elif report != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the row or column receipt differs")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
