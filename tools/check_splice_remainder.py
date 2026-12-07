"""Check free-block row obstructions for one- and two-point splices."""

import argparse
import json
from math import gcd
from pathlib import Path


MODULUS = 512


def free_overlaps(residue, singles, doubles, free):
    """Scalar overlap, half the paired overlap, and free-block overlap."""
    options = []
    for small in range(-singles, singles + 1, 2):
        for paired in range(-doubles, doubles + 1):
            target = -(residue - 1) * small - (residue - 2) * paired
            first = -free + (target + free) % MODULUS
            options.extend((small, paired, overlap) for overlap in range(first, free + 1, MODULUS)
                           if (overlap - free) % 2 == 0)
    return options


def check_case(order, singles, doubles, free):
    residue = order % MODULUS
    dimension = singles + 2 * doubles
    options = free_overlaps(residue, singles, doubles, free)
    record = {"order": order, "residue": residue, "single_blocks": singles, "double_blocks": doubles,
              "free_order": free, "corner_coordinates": dimension, "overlap_options": options}
    if free <= 1:
        return {**record, "status": "UNKNOWN"}
    if not options:
        return {**record, "status": "EXCLUDED", "obstruction": "no_free_row_overlap"}
    projective_tags = 2**(dimension - 1)
    equal_tag_overlaps = [z for x, y, z in options if (x, y) == (singles, doubles)]
    if free > projective_tags and not equal_tag_overlaps:
        return {**record, "status": "EXCLUDED", "obstruction": "projective_sign_count",
                "maximum_free_rows": projective_tags}

    mark_norm = singles + doubles
    divisor = gcd(*(x + y for x, y, _ in options))
    if free > dimension and (mark_norm % divisor if divisor else mark_norm):
        return {**record, "status": "EXCLUDED", "obstruction": "weighted_mark_rank",
                "off_diagonal_divisor": divisor, "maximum_free_rows": dimension}

    if order == 2876 and mark_norm == 9:
        radius, prime = 8, 13
        near = [(x + y, z) for x, y, z in options if free - abs(z) <= 2 * radius]
        far = [(x + y, z) for x, y, z in options if free - abs(z) > 2 * radius]
        if (free > 2 * dimension and free > 4 * radius
                and all((x if z > 0 else -x) % prime == (mark_norm - 1) % prime for x, z in near)
                and all(x == 0 and free - abs(z) > 4 * radius for x, z in far)):
            return {**record, "status": "EXCLUDED", "obstruction": "clustered_mark_rank",
                    "maximum_free_rows": 2 * dimension, "near_distance": radius, "rank_prime": prime}
    if equal_tag_overlaps and max(equal_tag_overlaps) < 0:
        upper = max(equal_tag_overlaps)
        # Within one projective tag, orient rows alike on the tag. The
        # squared norm of the sum of their free portions is nonnegative.
        per_tag = 1 + free // -upper
        if free > projective_tags * per_tag:
            return {**record, "status": "EXCLUDED", "obstruction": "projective_tag_multiplicity",
                    "maximum_free_rows": projective_tags * per_tag, "maximum_rows_per_tag": per_tag,
                    "maximum_equal_tag_free_overlap": upper}
    return {**record, "status": "UNKNOWN"}


def frontier_cases():
    for order, block_counts in ((2876, (4, 9)), (3004, (2, 3, 4))):
        residue = order % MODULUS
        for count in block_counts:
            for doubles in range(count + 1):
                singles = count - doubles
                free = (order - singles * (residue - 1) - doubles * (residue - 2)) % MODULUS
                yield order, singles, doubles, free


def all_feasible_cases():
    for order in (2876, 3004):
        residue = order % MODULUS
        for count in range(1, order // (residue - 2) + 1):
            for doubles in range(count + 1):
                singles = count - doubles
                available = order - singles * (residue - 1) - doubles * (residue - 2)
                first = available % MODULUS or MODULUS
                for free in range(first, available + 1, MODULUS):
                    yield order, singles, doubles, free


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-feasible", action="store_true",
                        help="check every arithmetically possible positive free order at both targets")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    cases = all_feasible_cases() if args.all_feasible else frontier_cases()
    reports = [check_case(*case) for case in cases]
    args.output.write_text(json.dumps(reports, indent=2) + "\n", encoding="utf-8", newline="\n")
    counts = {status: sum(case["status"] == status for case in reports) for status in ("EXCLUDED", "UNKNOWN")}
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
