"""Parity and Gram checks for cyclic near-skew triples containing a doubling pair."""

import argparse
from functools import lru_cache
import json
from pathlib import Path

from search_cyclic_near_skew import parity_pivots, search

ORDERS = (2876, 3004)
DIMENSION_CAP = 16


def scopes(order):
    """Normalize a nonunit doubling pair by multiplying by a unit."""
    size = order - 1
    half = size // 2
    cases = set()
    for a in range(2, half + 1):
        if size % a:
            continue
        b = min(2 * a % size, -2 * a % size)
        if b == a:
            continue
        for c in range(1, half + 1):
            if c not in (a, b):
                cases.add(tuple(sorted((a, b, c))))
    return sorted(cases)


@lru_cache(maxsize=None)
def divisors(size):
    return tuple(d for d in range(3, 144, 2) if size % d == 0)


@lru_cache(maxsize=65536)
def quotient_parity(size, exceptions):
    pivots, checked = parity_pivots(size, exceptions, lambda: False)
    return pivots is not None, checked


def quotient_exceptions(positions, size):
    projected = set()
    for a in positions:
        point = min(a % size, -a % size)
        if point:
            projected.symmetric_difference_update((point,))
    return tuple(sorted(projected))


def quotient_obstruction(size, exceptions):
    for divisor in divisors(size):
        positions = quotient_exceptions(exceptions, divisor)
        compatible, checked = quotient_parity(divisor, positions)
        if not compatible:
            return divisor, positions, checked
    return None


def check(order, exceptions, stop):
    size = order - 1
    if obstruction := quotient_obstruction(size, exceptions):
        divisor, positions, checked = obstruction
        return {
            "order": order, "group": [size], "modulus": 512, "equal_opposite_pairs": list(exceptions),
            "status": "EXCLUDED_BY_QUOTIENT_PARITY", "rows": "EXCLUDED", "columns": "EXCLUDED",
            "quotient": divisor, "quotient_equal_opposite_pairs_mod2": list(positions),
            "parity_rows_checked": checked,
        }
    return search(order, exceptions, DIMENSION_CAP, stop)


def replay(path, stop=lambda: False):
    allowed = {order: set(scopes(order)) for order in ORDERS}
    seen = set()
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if stop():
                raise InterruptedError
            stored = json.loads(line)
            order = stored["order"]
            positions = tuple(stored["equal_opposite_pairs"])
            key = order, positions
            if positions not in allowed[order] or key in seen or stored["status"] == "CHECKPOINT":
                raise ValueError(f"invalid recorded scope: {key}")
            if stored != check(order, positions, stop):
                raise ValueError(f"replay differs: {key}")
            seen.add(key)
    return len(seen)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True)
    args = parser.parse_args()
    print(replay(args.replay))


if __name__ == "__main__":
    main()
