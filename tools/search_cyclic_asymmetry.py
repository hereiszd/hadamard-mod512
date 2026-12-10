"""Replay cyclic normalized cores with one pair of unequal opposite entries."""

import argparse
import json
from math import gcd
from pathlib import Path


def rotate(bits, shift, size, full):
    return ((bits << shift) & full) | (bits >> (size - shift))


def orbit_masks(size):
    """Give a coordinate basis of symmetric idempotents in F2[C_size]."""
    seen = set()
    masks = []
    for start in range(size):
        if start in seen:
            continue
        orbit = set()
        point = start
        while point not in orbit:
            orbit.update((point, -point % size))
            point = 2 * point % size
        seen.update(orbit)
        masks.append(sum(1 << j for j in orbit))
    return masks


def independent_generators(generators):
    echelon = {}
    basis = []
    for generator in generators:
        vector = generator
        while vector:
            leading = vector.bit_length()
            if leading not in echelon:
                echelon[leading] = vector
                basis.append(generator)
                break
            vector ^= echelon[leading]
    return basis


def asymmetry_basis(size, difference, masks):
    full = (1 << size) - 1
    generators = (rotate(mask, difference, size, full) ^ rotate(mask, size - difference, size, full)
                  for mask in masks)
    return independent_generators(generators)


def full_check(size, difference, positive, *, skew_exceptions=None, unequal_pairs=None):
    import numpy as np

    from build_controls import check_matrix

    if not 0 <= positive < 1 << size:
        raise ValueError("the support exceeds the cyclic group")
    word = np.array([1 if (positive >> i) & 1 else -1 for i in range(size)], dtype=np.int8)
    unequal = set(np.flatnonzero(word != word[-np.arange(size) % size]))
    if skew_exceptions is not None:
        expected = set(range(1, size)) - {point for a in skew_exceptions for point in (a, size - a)}
    else:
        pairs = unequal_pairs if unequal_pairs is not None else (difference,)
        expected = {point for a in pairs for point in (a, size - a)}
    if unequal != expected:
        raise ValueError("the witness has an incorrect asymmetry pair")
    matrix = np.ones((size + 1, size + 1), dtype=np.int8)
    idx = np.arange(size)
    matrix[1:, 1:] = word[(idx[None, :] - idx[:, None]) % size]
    result = check_matrix(matrix)
    if not all(result[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("a full Gram check failed")
    return result


def scan_positive_supports(order, positive, basis, cap, stop):
    size = order - 1
    full = (1 << size) - 1
    total = 1 << len(basis)
    receipt = {"parity_dimension": len(basis), "parity_candidates": total, "dimension_cap": cap}
    if len(basis) > cap:
        return {**receipt, "status": "NOT_ENUMERATED"}
    weights = 0
    target = (order // 4 - 1) % 128
    # Opposite shifts give equal autocorrelations. Test the first positive shifts first.
    for index in range(total):
        if index % 4096 == 0 and stop():
            return {**receipt, "status": "CHECKPOINT", "examined": index,
                    "weight_compatible": weights}
        if index:
            change = (index & -index).bit_length() - 1
            positive ^= basis[change]
        if (positive.bit_count() + 1 - order // 2) % 256:
            continue
        weights += 1
        if all((positive & rotate(positive, s, size, full)).bit_count() % 128 == target
               for s in range(1, size // 2 + 1)):
            return {**receipt, "status": "PROVED", "positive_support_hex": hex(positive),
                    "examined": index + 1, "weight_compatible": weights}
    return {**receipt, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
            "examined": total, "weight_compatible": weights}


def search(order, difference, masks, cap, stop):
    size = order - 1
    basis = asymmetry_basis(size, difference, masks)
    receipt = {"order": order, "group": [size], "modulus": 512, "opposite_pair": [difference, size - difference],
               "symmetric_doubling_orbits": len(masks),
               **scan_positive_supports(order, 1 << difference, basis, cap, stop)}
    if receipt["status"] == "PROVED":
        receipt["full_matrix"] = full_check(size, difference, int(receipt["positive_support_hex"], 16))
    return receipt


def replay(path, stop):
    verified = 0
    for line in path.read_text(encoding="utf-8").splitlines():
        record = json.loads(line)
        if stop():
            raise SystemExit("the project paused before the next replay")
        if record["status"] == "CHECKPOINT":
            raise ValueError("a partial run is not a completed scope")
        order = record["order"]
        replayed = search(order, record["opposite_pair"][0], orbit_masks(order - 1), record["dimension_cap"], stop)
        if replayed != record:
            raise ValueError(f"the recorded scope differs at order {order}")
        verified += record["status"] in {"EXCLUDED", "PROVED"}
    return verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+")
    parser.add_argument("--cap", type=int, default=21)
    parser.add_argument("--stop-file", type=Path)
    file = parser.add_mutually_exclusive_group(required=True)
    file.add_argument("--output", type=Path)
    file.add_argument("--replay", type=Path)
    args = parser.parse_args()
    stop = args.stop_file.exists if args.stop_file else lambda: False
    if args.replay:
        print(replay(args.replay, stop))
        return
    if not args.orders or any(order < 4 or order % 8 != 4 for order in args.orders) or args.cap < 0:
        parser.error("give odd-quarter orders and a nonnegative dimension cap")
    with args.output.open("x", encoding="utf-8", newline="\n") as file:
        for order in args.orders:
            size = order - 1
            masks = orbit_masks(size)
            for difference in range(1, size // 2 + 1):
                if gcd(difference, size) != difference:
                    continue
                if stop():
                    return
                receipt = search(order, difference, masks, args.cap, stop)
                print(json.dumps(receipt), file=file, flush=True)
                if receipt["status"] == "CHECKPOINT":
                    return


if __name__ == "__main__":
    main()
