"""Exact periodic-correlation searches for selected low-order inflation families."""

import argparse
import json
from collections import Counter
from itertools import product
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path

import numpy as np

from build_controls import (
    F2, F4, check_matrix, gos_array, inflate, paley_skew_prime,
    prescribed_corner, read_math74_matrix,
)
from correlation_pairs import match_large_rank4
from reduction import prime_power

MODULUS = 512
PUBLISHED = (510, 58, 0, 58)


def coset_labels(prime, primitive_root, index):
    if (prime - 1) % index:
        raise ValueError("the index must divide the multiplicative group order")
    powers = [pow(primitive_root, e, prime) for e in range(prime - 1)]
    if len(set(powers)) != prime - 1:
        raise ValueError("the proposed root does not generate the multiplicative group")
    labels = np.zeros(prime, dtype=np.int16)
    labels[powers] = 1 + np.arange(prime - 1) % index
    return labels


def square_f27(n):
    coefficients = [n % 3, n // 3 % 3, n // 9]
    product = [0] * 5
    for i, x in enumerate(coefficients):
        for j, y in enumerate(coefficients):
            product[i + j] += x * y
    # GF(27) uses z^3+2z+1, so z^3 = z-1.
    for i in (4, 3):
        product[i - 2] += product[i]
        product[i - 3] -= product[i]
    return sum((product[i] % 3) * 3**i for i in range(3))


def orbit_labels(p, index):
    if p == 257:
        return (257,), coset_labels(257, 3, index)
    if p == 513:
        first = coset_labels(19, 2, index)
        squares = {square_f27(i) for i in range(1, 27)}
        if len(squares) != 13 or 0 in squares:
            raise ValueError("invalid quadratic classes in GF(27)")
        second = np.array([0] + [1 if i in squares else 2 for i in range(1, 27)], dtype=np.int16)
        return (19, 3, 3, 3), (3 * first[:, None] + second[None, :]).ravel()
    if p == 769:
        return (769,), coset_labels(769, 11, index)
    if p == 1025:
        # GF(25) uses z^2=2. The integer index of x+y*z is x+5*y.
        squares = {((x*x + 2*y*y) % 5) + 5*((2*x*y) % 5)
                   for x, y in product(range(5), repeat=2) if x or y}
        if len(squares) != 12 or 0 in squares:
            raise ValueError("invalid quadratic classes in GF(25)")
        first = np.array([0] + [1 if i in squares else 2 for i in range(1, 25)], dtype=np.int16)
        second = coset_labels(41, 6, index)
        return (5, 5, 41), ((index + 1) * first[:, None] + second[None, :]).ravel()
    if p == 1281:
        first = coset_labels(3, 2, 2)
        second = coset_labels(7, 3, 2)
        third = coset_labels(61, 2, index)
        return (3, 7, 61), ((index + 1) * (3 * first[:, None, None] + second[None, :, None])
                             + third[None, None, :]).ravel()
    raise ValueError(f"unknown group order {p}")


def group_tables(moduli):
    points = np.indices(moduli, dtype=np.int16).reshape(len(moduli), -1).T
    mod = np.array(moduli, dtype=np.int16)
    plus = np.ravel_multi_index(np.moveaxis((points[:, None] + points[None, :]) % mod, -1, 0), moduli)
    inversion = np.ravel_multi_index((-points % mod).T, moduli)
    return plus, inversion


def words_for(masks, labels):
    dtype = object if np.max(labels, initial=0) >= 63 else np.int64
    bits = np.asarray(masks, dtype=dtype)[:, None] >> labels
    return (1 - 2 * (bits & 1)).astype(np.int16)


def admissible_masks(labels):
    orbit_sizes = np.bincount(labels)
    weights = np.array([0], dtype=np.int16)
    for size in orbit_sizes:
        weights = np.concatenate((weights, weights + size))
    return orbit_sizes, np.flatnonzero(weights % 128 == 0), weights


def first_impossible_shift(signatures, rank, target, representatives, target_parity=0):
    for column, shift in enumerate(representatives, 1):
        options = {(signature[0], signature[column]) for signature in signatures}
        totals = {(0, 0)}
        for _ in range(rank):
            totals = {(a ^ b, (x + y) % MODULUS) for a, x in totals for b, y in options}
        if (target_parity, target) not in totals:
            return {
                "shift_index": int(shift),
                "single_word_parity_paf_options": sorted(options),
                "required_parity": target_parity,
                ("attainable_paf_residues_with_even_parity" if target_parity == 0
                 else "attainable_paf_residues_with_odd_parity"): sorted(
                    x for parity, x in totals if parity == target_parity
                ),
            }
    return None


def complete_match(signatures, rank, target, target_parity=0):
    complement = lambda value: (value[0] ^ target_parity, *((target - x) % MODULUS for x in value[1:]))
    if rank == 2:
        for value, mask in signatures.items():
            other = complement(value)
            if other in signatures:
                return [mask, signatures[other]], {"signature_keys": len(signatures)}
        return None, {"signature_keys": len(signatures)}
    count = len(signatures)
    if count * (count + 1) // 2 > 2_000_000:
        return match_large_rank4(signatures, target, target_parity)
    pairs = {}
    entries = list(signatures.items())
    for i, ((parity1, *left), mask1) in enumerate(entries):
        for (parity2, *right), mask2 in entries[i:]:
            value = (parity1 ^ parity2, *((x + y) % MODULUS for x, y in zip(left, right)))
            pairs.setdefault(value, (mask1, mask2))
    for value, pair in pairs.items():
        other = complement(value)
        if other in pairs:
            return [*pair, *pairs[other]], {"distinct_pair_keys": len(pairs)}
    return None, {"distinct_pair_keys": len(pairs)}


def search(order, p, index, rank, widen):
    moduli, labels = orbit_labels(p, index)
    plus, inversion = group_tables(moduli)
    orbit_sizes, masks, weights = admissible_masks(labels)
    representatives = np.array([np.flatnonzero(labels == k)[0] for k in range(1, len(orbit_sizes))])
    seed_order = order - rank * (p - 1)
    target = (rank - seed_order) % MODULUS
    word_sums = p - 2 * weights[masks]
    flags = ((word_sums - 1) // 256) % 2
    flag_counts = [int(np.count_nonzero(flags == k)) for k in range(2)]
    signature_groups = ({}, {})
    for start in range(0, len(masks), 128):
        block_masks = masks[start : start + 128]
        block_flags = flags[start : start + 128]
        words = words_for(block_masks, labels)
        correlations = (words[:, None, :] * words[:, plus[representatives]]).sum(axis=2)
        for mask, flag, row in zip(block_masks, block_flags, correlations, strict=True):
            signature = (int(flag), *map(int, row % MODULUS))
            signature_groups[flag].setdefault(signature, int(mask))
    groups = [{**signature_groups[0], **signature_groups[1]}] if widen else signature_groups
    ordered_count = (
        sum(comb(rank, k) * flag_counts[0] ** (rank - k) * flag_counts[1] ** k
            for k in range(0, rank + 1, 2))
        if widen else sum(count**rank for count in flag_counts)
    )
    result = {
        "order": order, "rank": rank, "seed_order": seed_order, "group_order": p, "group_moduli": moduli,
        "index_on_prime_factor": index, "orbit_sizes": orbit_sizes.tolist(),
        "row_sum_condition": "each sum is 1 mod 256, with even many sums 257 mod 512"
        if widen else "each sum is 1 mod 256 and all sums agree mod 512",
        "masks_by_sum_mod512": {"1": flag_counts[0], "257": flag_counts[1]},
        "ordered_tuples_in_scope": ordered_count, "target_paf_mod512": target,
        "shift_representatives": representatives.tolist(), "subsearches": [],
    }
    for signatures in groups:
        obstruction = first_impossible_shift(signatures, rank, target, representatives)
        if obstruction is None:
            witness, statistics = complete_match(signatures, rank, target)
            result["subsearches"].append({
                "unique_signatures": len(signatures), **statistics, "complete": True,
            })
        else:
            witness = None
            result["subsearches"].append({
                "unique_signatures": len(signatures), "single_shift_obstruction": obstruction, "complete": True,
            })
        if witness is not None:
            words = words_for(witness, labels)
            paf = (words[:, None, :] * words[:, plus]).sum(axis=(0, 2))
            if not np.all(paf[1:] % MODULUS == target):
                raise ValueError("orbit test disagrees with the full shift check")
            result["status"] = "PAF_WITNESS"
            result["witness_masks"] = witness
            result["witness_sums"] = words.sum(axis=1).tolist()
            q = seed_order - 1
            path = Path("data/sources/math74") / f"Hadamard_{seed_order:04d}.png"
            seed = None
            if q % 4 == 3 and prime_power(q) == (q, 1):
                seed = paley_skew_prime(q)
                result["seed_source"] = f"Paley I over GF({q})"
            elif path.is_file():
                seed, _ = read_math74_matrix(path, seed_order)
                result["seed_source"] = path.as_posix()
            if seed is not None:
                exact = check_matrix(seed)
                if exact["rows"]["gcd"] or exact["columns"]["gcd"]:
                    raise ValueError("the seed did not pass exact verification")
                seed, corner = prescribed_corner(seed, F4 if rank == 4 else F2)
                patch = gos_array(words, plus[inversion], inversion)
                verified = check_matrix(inflate(seed, patch, p, rank))
                if not verified["rows"]["mod512"] or not verified["columns"]["mod512"]:
                    raise ValueError("assembled matrix failed verification")
                result["status"] = "VERIFIED_MOD512_TWO_SIDED"
                result["matrix_verification"] = verified
                result["corner"] = corner
            break
    else:
        result["status"] = "EXCLUDED"
    if (order, p, index, rank, widen) == (2876, 513, 2, 4, False):
        words = words_for(PUBLISHED, labels)
        paf = (words[:, None, :] * words[:, plus]).sum(axis=(0, 2))
        histogram = Counter(map(int, paf[1:]))
        if histogram != {968: 486, 1992: 26} or paf[0] != 4 * p:
            raise ValueError("Yum's published periodic correlations did not reproduce")
        seed, corner = prescribed_corner(paley_skew_prime(827), F4)
        patch = gos_array(words, plus[inversion], inversion)
        rebuilt = check_matrix(inflate(seed, patch, p, rank))
        if (rebuilt["rows"]["gcd"], rebuilt["columns"]["gcd"]) != (256, 256):
            raise ValueError("the reconstructed matrix disagrees with the published gcds")
        result["yum_reproduction"] = {
            "masks": PUBLISHED, "word_sums": words.sum(axis=1).tolist(),
            "nonzero_shift_paf_histogram": dict(sorted(histogram.items())),
            "seed": "Paley I over GF(827)", "corner": corner, "matrix_verification": rebuilt,
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(2876, 2956), default=2876)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output if args.output else Path(f"results/search_{args.order}.json")
    cases = [(513, 2, 4, False)] if args.order == 2876 else []
    cases.extend((513, index, rank, True) for index in (2, 3, 6) for rank in (2, 4))
    cases.extend((257, index, rank, True) for index in (2, 4, 8, 16) for rank in (2, 4))
    cases.extend((769, index, 2, True) for index in (2, 4, 8, 12, 16))
    cases.extend((1025, index, 2, True) for index in (2, 4))
    cases.append((1281, 1, 2, True))
    output.parent.mkdir(parents=True, exist_ok=True)
    results = []
    for case in cases:
        result = search(args.order, *case)
        results.append(result)
        temporary = output.with_suffix(".tmp")
        temporary.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
        temporary.replace(output)
        print(case, result["ordered_tuples_in_scope"], result["status"], flush=True)


if __name__ == "__main__":
    main()
