"""Replay cyclic normalized cores close to skew symmetry or symmetry."""

import argparse
import json
from math import gcd
from pathlib import Path

from search_cyclic_asymmetry import full_check, independent_generators, orbit_masks, rotate, scan_positive_supports


def pair_representatives(size, count):
    half = size // 2
    divisors = [i for i in range(1, half + 1) if size % i == 0]
    if count == 1:
        yield from ((a,) for a in divisors)
        return
    units = [u for u in range(1, size) if gcd(u, size) == 1]
    for a in divisors:
        stabilizer = [u for u in units if u * a % size in (a, size - a)]
        seen = {a}
        for b in range(1, half + 1):
            if b in seen or gcd(size, b) < a:
                continue
            seen.update(min(u * b % size, -u * b % size) for u in stabilizer)
            if gcd(size, b) == a:
                inverse = pow(b // a, -1, size // a)
                if a * inverse < b or size - a * inverse < b:
                    continue
            yield a, b


def parity_pivots(size, positions, stop, *, near_skew=True):
    half = size // 2
    inverse_two = (size + 1) // 2
    # The support has odd weight. Outside the exceptions, each skew pair contributes one bit.
    at_zero = (1 + len(positions) + near_skew * half) % 2
    offsets = [offset for position in positions for offset in (position, -position)]
    if near_skew:
        offsets.append(0)
    pivots = {}
    for y in range(1, half + 1):
        if y % 64 == 0 and stop():
            raise InterruptedError
        vector, target = 0, int(near_skew)
        for x in (y * inverse_two % size, *((y + offset) % size for offset in offsets)):
            if x == 0:
                target ^= at_zero
            elif x <= half:
                vector ^= 1 << (x - 1)
            else:
                target ^= int((size - x in positions) != near_skew)
                vector ^= 1 << (size - x - 1)
        while vector:
            index = vector.bit_length()
            if index not in pivots:
                pivots[index] = (vector, target)
                break
            old_vector, old_target = pivots[index]
            vector ^= old_vector
            target ^= old_target
        if not vector and target:
            return None, y
    return pivots, half


def recover(pivots, support, homogeneous):
    for i, (row, target) in pivots:
        value = (row & support).bit_count() & 1
        if value ^ (0 if homogeneous else target):
            support |= 1 << (i - 1)
    return support


def symmetric_support(size, support):
    value = 0
    while support:
        bit = support & -support
        index = bit.bit_length()
        value |= (1 << index) | (1 << (size - index))
        support ^= bit
    return value


def particular_support(size, positions, pivots, *, near_skew=True):
    particular = symmetric_support(size, recover(sorted(pivots.items()), 0, False))
    particular ^= (1 + len(positions) + near_skew * (size // 2)) % 2
    for i in range(1, size // 2 + 1):
        if (i in positions) != near_skew:
            particular ^= 1 << (size - i)
    return particular


def sparse_parameters(size, positions, stop):
    pivots, _ = parity_pivots(size, positions, stop)
    if pivots is None:
        return None, (), 0
    full = (1 << size) - 1
    masks = orbit_masks(size)
    generators = []
    for mask in masks:
        generator = mask ^ (full if mask & 1 else 0)
        for a in positions:
            generator ^= rotate(mask, a, size, full) ^ rotate(mask, size - a, size, full)
        generators.append(generator)
    basis = independent_generators(generators)
    if len(basis) != size // 2 - len(pivots):
        raise ValueError("the symmetric idempotent image has incorrect dimension")
    return particular_support(size, positions, pivots), basis, len(masks)


def search(order, positions, cap, stop, *, near_skew=True):
    size = order - 1
    key = "equal_opposite_pairs" if near_skew else "unequal_opposite_pairs"
    receipt = {"order": order, "group": [size], "modulus": 512, key: list(positions)}
    pivots, checked = parity_pivots(size, positions, stop, near_skew=near_skew)
    if pivots is None:
        return {**receipt, "status": "EXCLUDED_BY_PARITY", "rows": "EXCLUDED", "columns": "EXCLUDED",
                "parity_rows_checked": checked}
    nullity = size // 2 - len(pivots)
    if nullity > cap:
        return {**receipt, "status": "NOT_ENUMERATED", "parity_dimension": nullity, "dimension_cap": cap}
    echelon = sorted(pivots.items())
    particular = particular_support(size, positions, pivots, near_skew=near_skew)
    basis = [symmetric_support(size, recover(echelon, 1 << (i - 1), True))
             for i in range(1, size // 2 + 1) if i not in pivots]
    receipt.update(scan_positive_supports(order, particular, basis, cap, stop), parity_rows_checked=checked)
    if receipt["status"] == "PROVED":
        receipt["full_matrix"] = full_check(
            size, None, int(receipt["positive_support_hex"], 16),
            skew_exceptions=positions if near_skew else None,
            unequal_pairs=None if near_skew else positions,
        )
    return receipt


def replay(path, stop):
    verified = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        stored = json.loads(line)
        if stop():
            raise InterruptedError
        near_skew = "equal_opposite_pairs" in stored
        key = "equal_opposite_pairs" if near_skew else "unequal_opposite_pairs"
        result = search(stored["order"], tuple(stored[key]), stored.get("dimension_cap", 21), stop,
                        near_skew=near_skew)
        if result != stored:
            raise ValueError(f"the recorded scope differs at order {stored['order']}")
        verified += result["status"] in {"EXCLUDED_BY_PARITY", "EXCLUDED", "PROVED"}
    return verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+")
    parser.add_argument("--count", type=int, choices=(1, 2), default=1)
    parser.add_argument("--near-symmetric", action="store_true", help="count unequal opposite pairs")
    parser.add_argument("--cap", type=int, default=21)
    parser.add_argument("--stop-file", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output", type=Path)
    group.add_argument("--replay", type=Path)
    args = parser.parse_args()
    stop = args.stop_file.exists if args.stop_file else lambda: False
    try:
        if args.replay:
            print(replay(args.replay, stop))
            return
        if not args.orders or any(n < 4 or n % 8 != 4 for n in args.orders) or args.cap < 0:
            parser.error("supply odd-quarter orders and a nonnegative dimension cap")
        with args.output.open("x", encoding="utf-8", newline="\n") as file:
            for order in args.orders:
                for positions in pair_representatives(order - 1, args.count):
                    if stop():
                        return
                    result = search(order, positions, args.cap, stop, near_skew=not args.near_symmetric)
                    print(json.dumps(result), file=file, flush=True)
                    if result["status"] == "CHECKPOINT":
                        return
    except InterruptedError:
        return


if __name__ == "__main__":
    main()
