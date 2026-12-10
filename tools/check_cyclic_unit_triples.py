"""Screen three equal opposite pairs in a cyclic core when one pair is a unit."""

import argparse
from collections import Counter
from functools import cache
from math import comb, gcd
import json
from pathlib import Path

from check_near_skew_doubling_triples import check

ORDER = 3004
SIZE = ORDER - 1
HALF = SIZE // 2
EVIDENCE = Path("results/cyclic_unit_triples_3004_hour_20261210.jsonl")


def pair(x, size=SIZE):
    return min(x % size, -x % size)


@cache
def unit_inverses(size=SIZE):
    return tuple(pow(x, -1, size) if gcd(x, size) == 1 else 0 for x in range(size // 2 + 1))


@cache
def doubles(size=SIZE):
    return tuple(pair(2*x, size) for x in range(size // 2 + 1))


def canonical_triples(second, size=SIZE):
    inverses = unit_inverses(size)
    multiplier = inverses[second]
    for third in range(second + 1, size // 2 + 1):
        normalized = (second, third)
        if multiplier and tuple(sorted((pair(multiplier, size), pair(multiplier * third, size)))) < normalized:
            continue
        multiplier_third = inverses[third]
        if multiplier_third and tuple(sorted((pair(multiplier_third, size), pair(multiplier_third * second, size)))) < normalized:
            continue
        yield 1, second, third


@cache
def orbit_counts(size=SIZE):
    """Count the unit-containing and nonunit orbits by Burnside's lemma."""
    units = [a for a in range(size) if gcd(a, size) == 1]

    def fixes(a, units_only=False):
        if units_only:
            return len(units)//2 if a % size in (1, size-1) else 0
        return (gcd(a-1, size) + gcd(a+1, size) - 2) // 2

    def count(f1, f2, f3):
        return comb(f1, 3) + f1 * ((f2-f1)//2) + (f3-f1)//3

    total, nonunit_total = 0, 0
    for a in units:
        powers = (a, a*a, a*a*a)
        fixed = [fixes(power) for power in powers]
        nonunits = [f-fixes(power, True) for f, power in zip(fixed, powers, strict=True)]
        total += count(*fixed)
        nonunit_total += count(*nonunits)
    quotient, remainder = divmod(total, len(units))
    nonunit_quotient, nonunit_remainder = divmod(nonunit_total, len(units))
    if remainder or nonunit_remainder:
        raise ValueError("Burnside count is not integral")
    return quotient - nonunit_quotient, nonunit_quotient


def orbit_count():
    return orbit_counts()[0]


def screen_cases(candidates, stop):
    counts, quotients, remaining = Counter(), Counter(), []
    table = doubles()
    for positions in candidates:
        if stop():
            raise InterruptedError
        if any(table[x] != x and table[x] in positions for x in positions):
            counts["previously_excluded_doubling"] += 1
            continue
        evidence = check(ORDER, positions, stop)
        status = evidence["status"]
        if status == "CHECKPOINT":
            raise InterruptedError
        counts[status] += 1
        if status == "EXCLUDED_BY_QUOTIENT_PARITY":
            quotients[evidence["quotient"]] += 1
        if status in {"NOT_ENUMERATED", "PROVED"}:
            remaining.append(evidence)
    return {"counts": dict(counts), "quotient_counts": {str(d): count for d,count in quotients.items()},
            "remaining": remaining}


def screen(second, stop=lambda: False):
    return {"order": ORDER, "group": [SIZE], "modulus": 512, "fixed_pair": 1,
            "second_pair": second, **screen_cases(canonical_triples(second), stop)}


def replay(path):
    rows = [json.loads(line) for line in path.read_bytes().splitlines()]
    for second, row in enumerate(rows, 2):
        if row != screen(second):
            raise ValueError(f"replay differs for second pair {second}")
    total = sum(sum(row["counts"].values()) for row in rows)
    if len(rows) == HALF - 2 and total != orbit_count():
        raise ValueError("the completed orbit count differs from Burnside's count")
    return {"completed_second_pairs": len(rows), "normalised_scopes": total, "expected_orbits": orbit_count()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    print(json.dumps(replay(args.replay)))


if __name__ == "__main__":
    main()
