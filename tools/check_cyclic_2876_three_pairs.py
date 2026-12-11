"""Screen normalized 2876 cyclic cores with three equal opposite pairs in proper quotients."""

import argparse
from collections import Counter
import json
from pathlib import Path

import check_cyclic_nonunit_triples as nonunit
import check_cyclic_unit_triples as unit
from check_near_skew_doubling_triples import quotient_obstruction

ORDER = 2876
SIZE = ORDER - 1
EVIDENCE = Path("results/cyclic_three_pair_quotients_2876_hour_20261210.jsonl")


def anchors(order=ORDER):
    size = order - 1
    return [(1, b) for b in range(2, size // 2)] + nonunit.scopes(size)


def screen(anchor, second, stop=lambda: False, *, order=ORDER, reuse_doubling=True):
    size = order - 1
    candidates = (unit.canonical_triples(second, size) if anchor == 1
                  else nonunit.canonical_triples(anchor, second, size))
    table = unit.doubles(size)
    doubling, quotients, remaining = 0, Counter(), []
    for positions in candidates:
        if stop():
            raise InterruptedError
        if reuse_doubling and any(table[x] != x and table[x] in positions for x in positions):
            doubling += 1
            continue
        if obstruction := quotient_obstruction(size, positions):
            quotients[str(obstruction[0])] += 1
            continue
        remaining.append(positions[2])
    return {
        "order": order, "group": [size], "modulus": 512,
        "fixed_pair": anchor, "second_pair": second,
        "previously_excluded_doubling": doubling, "excluded_by_quotient": dict(quotients),
        "remaining_third_pairs": remaining,
    }


def replay(path, *, order=ORDER, reuse_doubling=True):
    completed, expected = 0, anchors(order)
    totals = Counter()
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            stored = json.loads(line)
            if completed >= len(expected) or stored != screen(
                *expected[completed], order=order, reuse_doubling=reuse_doubling
            ):
                raise ValueError(f"quotient screen differs at record {completed}")
            pending = len(stored["remaining_third_pairs"])
            excluded = sum(stored["excluded_by_quotient"].values())
            doubled = stored["previously_excluded_doubling"]
            totals.update(excluded_by_quotient=excluded, previously_excluded_doubling=doubled, unresolved=pending)
            completed += 1
    total = sum(totals.values())
    expected_orbits = sum(unit.orbit_counts(order - 1))
    if completed == len(expected) and total != expected_orbits:
        raise ValueError("the completed orbit count differs from Burnside's count")
    return {"order": order, "completed_anchors": completed, "expected_anchors": len(expected),
            "screened_orbits": total, "expected_orbits": expected_orbits, **totals}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    print(json.dumps(replay(args.replay)))


if __name__ == "__main__":
    main()
