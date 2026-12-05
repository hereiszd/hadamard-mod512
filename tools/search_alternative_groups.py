"""Exact rank-2/4 correlation checks on alternative groups and refined fibres."""

import argparse
import json
from pathlib import Path

import numpy as np

from build_controls import F2, F4, check_matrix, gos_array, inflate, paley_skew_prime, prescribed_corner, read_math74_matrix
from reduction import prime_power
from search_2876 import (
    admissible_masks, complete_match, coset_labels, first_impossible_shift, group_tables, orbit_labels, words_for,
)

ORDER = 2876


def joined_labels(*factors):
    labels = np.array([0], dtype=np.int16)
    for factor in factors:
        labels = ((np.max(factor) + 1) * labels[:, None] + factor[None, :]).ravel()
    return labels


def prime_power_ring_labels(prime, degree, square_units):
    q = prime**degree
    units = {x for x in range(1, q) if x % prime}
    if square_units:
        units = {x*x % q for x in units}
    labels = np.full(q, -1, dtype=np.int16)
    k = 0
    for x in range(q):
        if labels[x] == -1:
            labels[sorted({x*u % q for u in units})] = k
            k += 1
    return labels


def label_reps(partition):
    return [int(np.flatnonzero(partition == i)[0]) for i in range(1, int(partition.max()) + 1)]


def cases():
    for index in (1, 2):
        x = coset_labels(19, 2, index)
        labels = joined_labels(x, prime_power_ring_labels(3, 3, True))
        for rank in (2, 4):
            yield (19, 27), rank, f"C19 x C27, outer index {index}, square units on C27", labels, label_reps(labels)
        labels = joined_labels(x, prime_power_ring_labels(3, 2, False), prime_power_ring_labels(3, 1, False))
        for rank in (2, 4):
            yield (19, 9, 3), rank, f"C19 x C9 x C3, outer index {index}, all inner units", labels, label_reps(labels)
    moduli, original = orbit_labels(513, 2)
    inner = original[:27]
    shift_partition = joined_labels(np.arange(19, dtype=np.int16), inner)
    for exceptions in ((1, 18), (1, 2, 17, 18)):
        x = coset_labels(19, 2, 2)
        for j, point in enumerate(exceptions, 3):
            x[point] = j
        labels = joined_labels(x, inner)
        yield moduli, 4, f"quadratic F27 fibres, isolated outer positions {exceptions}", labels, label_reps(shift_partition)
    labels = joined_labels(prime_power_ring_labels(5, 2, True), coset_labels(41, 6, 2))
    yield (25, 41), 2, "C25 with square units x F41 with quadratic classes", labels, label_reps(labels)


def run_case(moduli, rank, family, labels, reps):
    plus, inversion = group_tables(moduli)
    size = len(labels)
    seed_order = ORDER - rank * (size - 1)
    target = (rank - seed_order) % 512
    orbit_sizes, masks, weights = admissible_masks(labels)
    flags = (((size - 2 * weights[masks]) - 1) // 256) % 2
    signatures = {}
    for start in range(0, len(masks), 128):
        chosen = masks[start : start + 128]
        words = words_for(chosen, labels)
        corr = (words[:, None, :] * words[:, plus[reps]]).sum(axis=2)
        for m, flag, row in zip(chosen, flags[start : start + len(chosen)], corr, strict=True):
            signatures.setdefault((int(flag), *map(int, row % 512)), int(m))
    choices_by_parity = [int(np.count_nonzero(flags == i)) for i in range(2)]
    report = {
        "order": ORDER, "seed_order": seed_order, "rank": rank, "group_moduli": moduli, "family": family,
        "orbit_sizes": orbit_sizes.tolist(), "shift_representatives": reps,
        "masks_by_sum_mod512": dict(zip(("1", "257"), choices_by_parity, strict=True)),
        "distinct_signatures": len(signatures), "target_paf_mod512": target,
    }
    obstruction = first_impossible_shift(signatures, rank, target, reps)
    if obstruction is not None:
        return {**report, "status": "EXCLUDED", "single_shift_obstruction": obstruction}
    witness, statistics = complete_match(signatures, rank, target)
    report.update(statistics)
    if witness is None:
        return {**report, "status": "EXCLUDED"}
    words = words_for(witness, labels).astype(np.int8)
    autocorrelation = (words[:, None, :] * words[:, plus]).sum(axis=(0, 2))
    if np.any(autocorrelation[1:] % 512 != target):
        raise ValueError("the orbit representatives did not capture all shifts")
    report.update(status="PAF_MATCH", masks=witness, sums=words.sum(axis=1).tolist())
    q = seed_order - 1
    png = Path("data/sources/math74") / f"Hadamard_{seed_order:04d}.png"
    seed = None
    if prime_power(q) == (q, 1) and q % 4 == 3:
        seed = paley_skew_prime(q)
    elif png.exists():
        seed, _ = read_math74_matrix(png, seed_order)
    if seed is not None:
        seed_check = check_matrix(seed)
        if seed_check["rows"]["gcd"] or seed_check["columns"]["gcd"]:
            raise ValueError("the seed did not pass exact Gram verification")
        seed, corner = prescribed_corner(seed, F2 if rank == 2 else F4)
        full = check_matrix(inflate(seed, gos_array(words, plus[inversion], inversion), size, rank))
        if not full["rows"]["mod512"] or not full["columns"]["mod512"]:
            raise ValueError("the inflated Gram congruence failed")
        report.update(status="VERIFIED_MOD512_TWO_SIDED", seed_corner=corner, verification=full)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/alternative_groups_2876.json"))
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    reports = []
    for moduli, rank, family, labels, reps in cases():
        result = run_case(moduli, rank, family, labels, reps)
        reports.append(result)
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(reports, indent=2) + "\n", encoding="utf-8")
        temporary.replace(args.output)
        print(moduli, rank, family, result["distinct_signatures"], result["status"], flush=True)


if __name__ == "__main__":
    main()
