"""Check the bounded quotient square roots for the remaining 3004 cyclic case."""

import argparse
import json
from pathlib import Path

import numpy as np


ORDER = 3004
EXCEPTIONS = (33, 99)
DIVISORS = (39, 77)
RECEIPT = Path("results/cyclic_near_skew_3004_projection_20261209.json")


def circular_product(left, right):
    size = len(left)
    result = np.convolve(left, right)
    result[:size - 1] += result[size:]
    return result[:size]


def binary_mask(coefficients):
    return int.from_bytes(np.packbits(coefficients % 2, bitorder="little"), "little")


def eliminate(columns):
    pivots = {}
    kernel = []
    for i, column in enumerate(columns):
        preimage = 1 << i
        while column:
            index = column.bit_length()
            if index not in pivots:
                pivots[index] = (column, preimage)
                break
            vector, prior = pivots[index]
            column ^= vector
            preimage ^= prior
        if not column:
            kernel.append(preimage)
    return pivots, kernel


def solutions(target, system, limit=None):
    pivots, kernel = system
    preimage = 0
    while target:
        index = target.bit_length()
        if index not in pivots:
            return []
        vector, prior = pivots[index]
        target ^= vector
        preimage ^= prior
    if limit is not None and (1 << len(kernel)) > limit:
        raise OverflowError("the binary solution space exceeds the root budget")
    roots = [preimage]
    for vector in kernel:
        roots += [root ^ vector for root in roots]
    return roots


def skew_vector(mask, divisor):
    vector = np.zeros(divisor, dtype=np.int64)
    for i in range(1, divisor // 2 + 1):
        vector[i] = mask >> (i - 1) & 1
        vector[-i] = -vector[i]
    return vector


def project(divisor, pair_sign, *, order=ORDER, exceptions=EXCEPTIONS, limit=None, stop=lambda: False):
    signed_points = [(0, -1)]
    for point, sign in zip(exceptions, (pair_sign, -pair_sign), strict=True):
        signed_points.extend(((point, sign), (-point, sign)))
    return {"first_pair_sign": pair_sign,
            **project_signed(divisor, order, signed_points, limit=limit, stop=stop)}


def project_signed(divisor, order, signed_points, *, limit=None, stop=lambda: False):
    """Lift the skew part after the symmetric exception coefficients are fixed."""
    fibre, remainder_size = divmod(order - 1, divisor)
    if divisor < 3 or remainder_size or order % 8 != 4:
        raise ValueError("the quotient must divide the odd cyclic core order")
    metadata = {"quotient_order": divisor, "fibre_size": fibre}
    h = np.zeros(divisor, dtype=np.int64)
    bounds = np.full(divisor, fibre, dtype=np.int64)
    for point, sign in signed_points:
        h[point % divisor] += sign
        bounds[point % divisor] -= 1
    target = circular_product(h, h) + fibre
    target[0] -= order

    half = divisor // 2
    g0 = np.zeros(divisor, dtype=np.int64)
    g0[1:half + 1] = bounds[1:half + 1] % 2
    g0[half + 1:] = -g0[1:half + 1][::-1]
    remainder = target - circular_product(g0, g0)
    if np.any(remainder % 4):
        return {**metadata, "inconsistent_modulus": 4, "bounded_roots": 0,
                "rows": "EXCLUDED", "columns": "EXCLUDED"}
    target_for_lifts = remainder // 4

    linear = [binary_mask(np.roll(g0, i) - np.roll(g0, -i)) for i in range(1, half + 1)]
    quadratic = [column ^ (1 << (2 * i % divisor)) ^ (1 << (-2 * i % divisor))
                 for i, column in enumerate(linear, 1)]
    initial = eliminate(quadratic)
    lifting = eliminate(linear)
    roots = [skew_vector(bits, divisor) for bits in solutions(binary_mask(target_for_lifts), initial, limit)]
    counts = [len(roots)]
    for level in range(1, 7):
        next_roots = []
        modulus = 1 << level
        for index, root in enumerate(roots):
            if index % 64 == 0 and stop():
                raise InterruptedError("the current projected model was stopped")
            error = target_for_lifts - circular_product(root, g0) - circular_product(root, root)
            if np.any(error % modulus):
                raise ValueError("the partial square root is inconsistent")
            remaining = None if limit is None else limit - len(next_roots)
            for correction in solutions(binary_mask(error // modulus), lifting, remaining):
                next_roots.append(root + modulus * skew_vector(correction, divisor))
        roots = next_roots
        counts.append(len(roots))

    failures = []
    bounded = 0
    for root in roots:
        residue = g0 + 2 * root
        if np.any((circular_product(residue, residue) - target) % 512):
            raise ValueError("a quotient root failed the integer square check")
        distance = np.abs((residue + 128) % 256 - 128)
        bad = np.flatnonzero(distance > bounds)
        if not len(bad):
            bounded += 1
            continue
        i = int(bad[0])
        failures.append({"coordinate": i, "least_absolute_residue": int(distance[i]),
                         "maximum_absolute_fibre_sum": int(bounds[i])})
    status = "EXCLUDED" if bounded == 0 else "COMPATIBLE_PROJECTION"
    return {
        **metadata,
        "counts_from_mod8_to_mod512": counts, "mod512_square_roots_checked": len(roots),
        "bounded_roots": bounded, "root_failures": failures,
        "rows": status, "columns": status,
    }


def study():
    projections = [project(d, e) for d in DIVISORS for e in (1, -1)]
    if any(result["bounded_roots"] for result in projections):
        raise ValueError("a bounded root survived in the fixed 3004 scope")
    return {"order": ORDER, "group": [ORDER - 1], "equal_opposite_pairs": list(EXCEPTIONS), "modulus": 512,
            "status": "EXCLUDED", "quotient_projections": projections}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    proof = study()
    if args.write:
        RECEIPT.write_text(json.dumps(proof, indent=2) + "\n", encoding="utf-8")
    elif proof != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the quotient projections did not reproduce")
    print(json.dumps({"order": ORDER, "quotients": len(proof["quotient_projections"]), "status": proof["status"]}))


if __name__ == "__main__":
    main()
