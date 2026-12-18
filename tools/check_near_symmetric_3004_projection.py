"""Quotient tests for cyclic cores with at most two unequal opposite pairs."""

import argparse
import json
from math import gcd
from pathlib import Path

import numpy as np

from check_near_skew_3004_projection import binary_mask, circular_product, eliminate, solutions

ORDER = 3004
SCAN = Path("results/cyclic_near_symmetric_two_3004_20261210.jsonl")
RECEIPT = Path("results/cyclic_near_symmetric_3004_projection_20261210.json")
QUOTIENT = 33


def project(positions, signs):
    """Solve the symmetric square equation modulo 512 in the 33-point quotient."""
    divisor = QUOTIENT
    fibre = (ORDER - 1) // divisor
    bounds = np.full(divisor, fibre, dtype=np.int64)
    skew = np.zeros(divisor, dtype=np.int64)
    for position, sign in zip(positions, signs, strict=True):
        skew[position % divisor] += sign
        skew[-position % divisor] -= sign
        bounds[position % divisor] -= 1
        bounds[-position % divisor] -= 1
    target = circular_product(skew, skew) - fibre
    target[0] += ORDER
    base = bounds % 2
    remainder = target - circular_product(base, base)
    result = {"quotient": divisor, "fibre_size": fibre}
    if np.any(remainder % 4):
        return {**result, "inconsistent_modulus": 4, "bounded_roots": 0,
                "zero_fibre_compatible_roots": 0, "line_sum_compatible_roots": 0}
    rhs = remainder // 4

    def symmetric_basis():
        yield (0,)
        for i in range(1, divisor // 2 + 1):
            yield i, divisor - i

    basis = tuple(symmetric_basis())
    linear, quadratic = [], []
    for terms in basis:
        linear.append(binary_mask(sum(np.roll(base, i) for i in terms)))
        quadratic.append(linear[-1] ^ sum(1 << (2 * i % divisor) for i in terms))
    initial, lifting = eliminate(quadratic), eliminate(linear)

    def vector(mask):
        result = np.zeros(divisor, dtype=np.int64)
        for i, terms in enumerate(basis):
            if mask >> i & 1:
                result[list(terms)] = 1
        return result

    roots = [vector(mask) for mask in solutions(binary_mask(rhs), initial)]
    counts = [len(roots)]
    for level in range(1, 7):
        modulus = 1 << level
        next_roots = []
        for root in roots:
            error = rhs - circular_product(root, base) - circular_product(root, root)
            if np.any(error % modulus):
                raise ValueError("invalid partial root")
            for correction in solutions(binary_mask(error // modulus), lifting):
                next_roots.append(root + modulus * vector(correction))
        roots = next_roots
        counts.append(len(roots))

    zero_residue = bounds[0] - 2 * (len(positions) % 2)
    bounded = 0
    zero_compatible = 0
    sum_compatible = 0
    for root in roots:
        residue = base + 2 * root
        if np.any((circular_product(residue, residue) - target) % 512):
            raise ValueError("root fails the quotient square")
        # Fibre size below 128 makes the signed representative unique.
        signed = (residue + 128) % 256 - 128
        if np.any(np.abs(signed) > bounds):
            continue
        bounded += 1
        if (signed[0] - zero_residue) % 4:
            continue
        zero_compatible += 1
        if (signed.sum() + 1) % 512:
            continue
        sum_compatible += 1
    return {**result, "root_counts": counts, "bounded_roots": bounded,
            "zero_fibre_compatible_roots": zero_compatible, "line_sum_compatible_roots": sum_compatible}


def study():
    size = ORDER - 1
    metadata = {"order": ORDER, "group": [size], "modulus": 512}
    excluded = {"status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED"}
    rows = [{**metadata, **excluded, "unequal_opposite_pairs": [], "mod16_obstruction_quotient": 3,
             "reason": "no_unequal_pairs"}]
    unit_pair = project((1,), (1,))
    if unit_pair["line_sum_compatible_roots"]:
        raise ValueError("the single unit pair remains unresolved")
    rows.append({**metadata, **excluded, "unequal_opposite_pairs": [1], "quotient_tests": [unit_pair]})
    for divisor in range(2, size // 2 + 1):
        if size % divisor == 0:
            rows.append({**metadata, **excluded, "unequal_opposite_pairs": [divisor],
                         "mod16_obstruction_quotient": divisor, "reason": "pair_vanishes"})
    for line in SCAN.read_text(encoding="utf-8").splitlines():
        entry = json.loads(line)
        if entry["status"] != "NOT_ENUMERATED":
            continue
        a, b = entry["unequal_opposite_pairs"]
        if entry["order"] != ORDER or entry["group"] != [ORDER - 1]:
            raise ValueError("invalid order for the projection")
        common = gcd(a, b, size)
        divisor = max(gcd(a + b, size), gcd(a - b, size))
        # Coincident pairs give h = 0 or h = ±2 times a two-point skew word.
        # In the quotient by the all-ones word, the Gram equation requires h = 2 mod 4.
        if common > 1:
            divisor = common
            mod16_obstruction = "both_pairs_vanish"
        elif divisor > 3:
            mod16_obstruction = "pairs_coincide"
        else:
            mod16_obstruction = None
        if mod16_obstruction:
            tests = {"mod16_obstruction_quotient": divisor, "reason": mod16_obstruction}
        else:
            projections = [{"pair_sign": sign, **project((a, b), (1, sign))} for sign in (1, -1)]
            if any(test["line_sum_compatible_roots"] for test in projections):
                raise ValueError(f"an unresolved scope remains at {(a, b)}")
            tests = {"quotient_tests": projections}
        rows.append({**metadata, **excluded, "unequal_opposite_pairs": [a, b], **tests})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = study()
    if args.write:
        RECEIPT.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    elif rows != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the near-symmetric projection did not reproduce")
    print(json.dumps({"order": ORDER, "excluded_scopes": len(rows)}))


if __name__ == "__main__":
    main()
