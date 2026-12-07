"""Verify integer moment certificates for the free rows of mixed splices."""

import argparse
import json
from math import comb, prod
from pathlib import Path

from check_splice_remainder import MODULUS, all_feasible_cases, free_overlaps


def krawtchouk(length, degree, distance):
    lower = max(0, degree - (length - distance))
    upper = min(degree, distance)
    return sum((-1)**i * comb(distance, i) * comb(length - distance, degree - i)
               for i in range(lower, upper + 1))


def verify(record, feasible):
    key = tuple(record[field] for field in ("order", "single_blocks", "double_blocks", "free_order"))
    if key not in feasible:
        raise ValueError(f"invalid splice parameters {key}")
    order, singles, doubles, free = key
    lengths = (singles, 2 * doubles, free)
    terms = [(item["degree"], item["weight"]) for item in record["multipliers"]]
    if not terms or any(len(degree) != 3 or any(not 0 <= d <= m for d, m in zip(degree, lengths))
                        or sum(degree) % 2 or type(weight) is not int or weight <= 0
                        for degree, weight in terms):
        raise ValueError(f"invalid moment multipliers for {key}")

    # Each moment is a sum of squared column-product sums. Its diagonal
    # terms have zero distance in all three groups of coordinates.
    diagonal = free * sum(weight * prod(comb(m, d) for m, d in zip(lengths, degree))
                          for degree, weight in terms)
    options = free_overlaps(order % MODULUS, singles, doubles, free)
    coefficients = []
    for x, y, z in options:
        distances = ((singles - x) // 2, doubles - y, (free - z) // 2)
        coefficients.append(2 * sum(
            weight * prod(krawtchouk(m, d, h) for m, d, h in zip(lengths, degree, distances))
            for degree, weight in terms
        ))
    cap = max(coefficients)
    pairs = comb(free, 2)
    bound = diagonal + pairs * cap
    recorded = tuple(record[key] for key in ("diagonal", "largest_pair_coefficient", "pairs", "bound"))
    if recorded != (diagonal, cap, pairs, bound) or bound >= 0:
        raise ValueError(f"invalid moment certificate for {key}")
    return {"order":order, "single_blocks":singles, "double_blocks":doubles, "free_order":free,
            "row_bound":bound, "columns_excluded_by_transposition":True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", nargs="?", type=Path,
                        default=Path("results/splice_remainder_moment_bounds.json"))
    args = parser.parse_args()
    feasible = set(all_feasible_cases())
    records = json.loads(args.certificates.read_bytes())
    reports = [verify(record, feasible) for record in records]
    print(json.dumps(reports))


if __name__ == "__main__":
    main()
