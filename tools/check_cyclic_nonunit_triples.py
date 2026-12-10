"""Complete the three-pair cyclic search when all exception pairs are nonunits."""

import argparse
from functools import cache
from math import gcd
import json
from pathlib import Path

from check_cyclic_unit_triples import ORDER, SIZE, orbit_counts, pair, screen_cases

EVIDENCE = Path("results/cyclic_nonunit_triples_3004_hour_20261210.jsonl")


@cache
def divisors_at_pairs(size=SIZE):
    return tuple(gcd(a, size) for a in range(size // 2 + 1))


@cache
def eligible(anchor, size=SIZE):
    gcds = divisors_at_pairs(size)
    return tuple(t for t in range(anchor + 1, size // 2 + 1) if gcds[t] >= anchor)


def scopes(size=SIZE):
    return [(a, b) for a in range(2, size // 2 + 1) if size % a == 0 for b in eligible(a, size)[:-1]]


@cache
def normalizers(anchor, x, size=SIZE):
    if divisors_at_pairs(size)[x] != anchor:
        return ()
    modulus = size // anchor
    low = pow(x // anchor, -1, modulus)
    return tuple(u for u in range(low, size, modulus) if gcd(u, size) == 1)


def canonical_triples(anchor, second, size=SIZE):
    trials = ((normalizers(anchor, anchor, size), second), (normalizers(anchor, second, size), anchor))
    for third in eligible(anchor, size):
        if third <= second:
            continue
        target = (second, third)
        if any(tuple(sorted((pair(u*x, size), pair(u*third, size)))) < target for us, x in trials for u in us):
            continue
        if any(tuple(sorted((pair(u*anchor, size), pair(u*second, size)))) < target
               for u in normalizers(anchor, third, size)):
            continue
        yield anchor, second, third


def orbit_count():
    return orbit_counts()[1]


def screen(anchor, second, stop=lambda: False):
    return {"order":ORDER, "group":[SIZE], "modulus":512, "fixed_pair":anchor, "second_pair":second,
            **screen_cases(canonical_triples(anchor, second), stop)}


def replay(path):
    rows = [json.loads(line) for line in path.read_bytes().splitlines()]
    expected = scopes()
    for (a,b), row in zip(expected[:len(rows)], rows, strict=True):
        if row != screen(a,b):
            raise ValueError(f"replay differs for {a}, {b}")
    total = sum(sum(row["counts"].values()) for row in rows)
    if len(rows) == len(expected) and total != orbit_count():
        raise ValueError("the completed orbit count differs from Burnside's count")
    return {"completed_anchors": len(rows), "normalised_scopes": total, "expected_orbits": orbit_count()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    print(json.dumps(replay(args.replay)))


if __name__ == "__main__":
    main()
