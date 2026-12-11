"""Check the full Gram for three-pair cyclic cores that pass the quotient sieve."""

import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from check_cyclic_2876_three_pairs import EVIDENCE as QUOTIENTS, ORDER
from search_cyclic_asymmetry import full_check, independent_generators, rotate, scan_positive_supports

EVIDENCE = Path("results/cyclic_three_pair_full_2876_hour_20261210.jsonl")
DIMENSION_CAP = 16


def polynomial_divmod(value, divisor):
    quotient = 0
    while (shift := value.bit_length() - divisor.bit_length()) >= 0:
        quotient ^= 1 << shift
        value ^= divisor << shift
    return quotient, value


def polynomial_product(left, right):
    result = 0
    while left:
        bit = left & -left
        result ^= right << (bit.bit_length() - 1)
        left ^= bit
    return result


def bezout(value, modulus):
    dividend, divisor = value, modulus
    coefficient, other = 1, 0
    while dividend > 1:
        shift = dividend.bit_length() - divisor.bit_length()
        if shift < 0:
            dividend, divisor = divisor, dividend
            coefficient, other = other, coefficient
            shift = -shift
        dividend ^= divisor << shift
        coefficient ^= other << shift
    if dividend == 0:
        return divisor, other
    return dividend, coefficient


@cache
def correction_polynomials(divisor, modulus):
    complement, remainder = polynomial_divmod(modulus, divisor)
    if remainder:
        raise ValueError("the gcd does not divide the group modulus")
    square = polynomial_product(divisor, divisor)
    gcd, inverse = bezout(polynomial_divmod(complement, square)[1], square)
    if gcd != 1:
        raise ValueError("the group modulus is not square-free")
    return square, complement, inverse


def cyclic_partial_inverse(value, size):
    modulus = (1 << size) | 1
    divisor, coefficient = bezout(value, modulus)
    coefficient = polynomial_divmod(coefficient, modulus)[1]
    if divisor == 1:
        return coefficient, False
    # Make the Bézout coefficient divisible by gcd^2 before dividing by gcd.
    # The result vanishes on the gcd factors and inverts value on the others.
    square, complement, inverse = correction_polynomials(divisor, modulus)
    tail = polynomial_divmod(coefficient, square)[1]
    correction = polynomial_divmod(polynomial_product(tail, inverse), square)[1]
    quotient, remainder = polynomial_divmod(coefficient ^ polynomial_product(correction, complement), square)
    if remainder:
        raise ValueError("the corrected Bézout coefficient is not divisible by gcd squared")
    return polynomial_product(divisor, quotient), True


@cache
def doubling_cycles(size):
    seen = {0}
    cycles = []
    for start in range(1, size):
        if start in seen:
            continue
        cycle = [start]
        point = 2 * start % size
        while point != start:
            cycle.append(point)
            point = 2 * point % size
        opposite = size - start
        self_opposite = opposite in cycle
        if self_opposite:
            half = cycle.index(opposite)
            test_points = cycle[1:half + 1]
            cycle = cycle[:half]
        else:
            test_points = cycle
        seen.update(cycle)
        seen.update(size - point for point in cycle)
        test_mask = sum(1 << point for point in test_points)
        generator = sum((1 << point) | (1 << (size - point)) for point in cycle)
        cycles.append((cycle, test_mask, self_opposite, generator))
    return cycles


def multiply_near_skew(value, positions, size, full):
    result = value
    for a in positions:
        result ^= rotate(value, a, size, full) ^ rotate(value, size - a, size, full)
    return result


def inverse_support(size, positions):
    """Solve the parity conditions using the partial inverse of 1+E in F2[C_size]."""
    full = (1 << size) - 1
    multiplier = multiply_near_skew(1, positions, size, full)
    inverse, nonunit = cyclic_partial_inverse(multiplier, size)
    idempotent = multiply_near_skew(inverse, positions, size, full)
    if multiply_near_skew(idempotent, positions, size, full) != multiplier:
        raise ValueError("the partial group-ring inverse failed multiplication")

    # Write u = (1+E)w+1. The equations become w^2+w = J+inverse
    # and w+w* = J+idempotent after projection onto the invertible factors.
    rhs = full ^ inverse
    opposite_sums = full ^ idempotent
    cycles = doubling_cycles(size)
    if rhs & 1 or any(
        ((rhs & mask).bit_count() & 1) != (opposite and (opposite_sums >> cycle[0] & 1))
        for cycle, mask, opposite, _ in cycles
    ):
        return (), nonunit
    # Set the coefficient at zero so that w has even weight.
    word = (opposite_sums.bit_count() // 2) & 1
    for cycle, _, _, _ in cycles:
        bit = 0
        opposite_bit = opposite_sums >> cycle[0] & 1
        for index, point in enumerate(cycle):
            if index:
                bit ^= rhs >> point & 1
            word |= (bit << point) | ((bit ^ opposite_bit) << (size - point))
    return (word, cycles), nonunit


def fast_search(order, positions, stop):
    size = order - 1
    supports, nonunit = inverse_support(size, positions)
    if not supports:
        return {"status": "EXCLUDED_BY_PARITY"}, nonunit
    word, cycles = supports
    full = (1 << size) - 1
    particular = multiply_near_skew(word, positions, size, full) ^ 1
    basis = [multiply_near_skew(generator, positions, size, full) for _, _, _, generator in cycles]
    if nonunit:
        basis = independent_generators(basis)
    return scan_positive_supports(order, particular, basis, DIMENSION_CAP, stop), nonunit


def quotient_rows(path=QUOTIENTS):
    with path.open(encoding="utf-8") as stream:
        return [row for line in stream if (row := json.loads(line))["remaining_third_pairs"]]


def screen(row, stop=lambda: False):
    order = row["order"]
    prefix = row["fixed_pair"], row["second_pair"]
    counts = Counter()
    per_scope = []
    examined, weight_compatible, nonunits = 0, 0, 0
    for third in row["remaining_third_pairs"]:
        if stop():
            raise InterruptedError
        positions = (*prefix, third)
        receipt, nonunit = fast_search(order, positions, stop)
        if receipt["status"] == "CHECKPOINT":
            raise InterruptedError
        nonunits += nonunit
        counts[receipt["status"]] += 1
        examined += receipt.get("examined", 0)
        weight_compatible += receipt.get("weight_compatible", 0)
        if receipt["status"] in {"PROVED", "NOT_ENUMERATED"}:
            if receipt["status"] == "PROVED":
                receipt["full_matrix"] = full_check(
                    order - 1, None, int(receipt["positive_support_hex"], 16), skew_exceptions=positions
                )
            per_scope.append({"equal_opposite_pairs": list(positions), **receipt})
    return {
        "order": order, "group": [order - 1], "modulus": 512,
        "fixed_pair": prefix[0], "second_pair": prefix[1], "counts": dict(counts),
        "noninvertible_multipliers": nonunits, "parity_masks_examined": examined,
        "weight_compatible_masks": weight_compatible, "witnesses_or_undecided": per_scope,
    }


def replay(path, *, quotients=QUOTIENTS, order=ORDER):
    expected = quotient_rows(quotients)
    completed = 0
    outcomes = Counter()
    masks, weights, nonunits = 0, 0, 0
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            stored = json.loads(line)
            if completed >= len(expected) or stored != screen(expected[completed]):
                raise ValueError(f"the full three-pair screen differs at record {completed}")
            outcomes.update(stored["counts"])
            masks += stored["parity_masks_examined"]
            weights += stored["weight_compatible_masks"]
            nonunits += stored["noninvertible_multipliers"]
            completed += 1
    return {"order": order, "completed_anchors": completed, "expected_anchors": len(expected),
            "outcomes": dict(outcomes), "parity_masks_examined": masks,
            "weight_compatible_masks": weights, "noninvertible_multipliers": nonunits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    print(json.dumps(replay(args.replay)))


if __name__ == "__main__":
    main()
