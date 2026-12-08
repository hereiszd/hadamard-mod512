"""Use the doubling constraint on abelian symmetric conference cores."""

import argparse
from itertools import product
import json
from math import prod
from pathlib import Path

import numpy as np

from search_2876 import words_for


def factorization(n):
    factors = []
    prime = 3
    while prime*prime <= n:
        exponent = 0
        while n % prime == 0:
            n //= prime
            exponent += 1
        if exponent:
            factors.append((prime, exponent))
        prime += 2
    if n > 1:
        factors.append((n, 1))
    return factors


def doubled_obstruction(q):
    if (q-1)//4 % 2 == 0:
        return None
    for prime, _ in factorization(q):
        residue = 1
        for step in range(1, prime):
            residue = 2*residue % prime
            if residue in (1, prime-1):
                if step % 2:
                    return {"element_order": prime, "odd_doubling_exponent": step,
                            "resulting_sign": 1 if residue == 1 else -1}
                break
    return None


def partitions(n, minimum=1):
    if n == 0:
        yield ()
        return
    for length in range(minimum, n+1):
        for suffix in partitions(n-length, length):
            yield (length, *suffix)


def abelian_groups(q):
    for parts in product(*[list(partitions(e)) for _, e in factorization(q)]):
        yield tuple(prime**power for (prime, _), axes in zip(factorization(q), parts, strict=True) for power in axes)


def doubling_orbits(group, alternate):
    size = prod(group)
    coords = np.indices(group, dtype=np.int64).reshape(len(group), size).T
    dimensions = np.asarray(group)
    double = np.ravel_multi_index((2*coords % dimensions).T, group)
    inverse = np.ravel_multi_index((-coords % dimensions).T, group)
    labels, signs = np.full(size, -1, dtype=np.int64), np.ones(size, dtype=np.int64)
    labels[0], signs[0] = 0, 0
    reps = [0]
    for x in range(1, size):
        if labels[x] >= 0:
            continue
        current = x
        label, sign = len(reps), 1
        while labels[current] == -1:
            opposite = inverse[current]
            labels[current] = labels[opposite] = label
            signs[current] = signs[opposite] = sign
            current = double[current]
            if alternate:
                sign = -sign
        if labels[current] != label or signs[current] != sign:
            raise ValueError("doubling alternation contradicts symmetry on this group")
        reps.append(x)
    return coords, labels, signs, np.array(reps)


def search(q, group, max_orbits, stop=None):
    report = {"core_order": q, "group": group, "modulus": 256}
    if obstruction := doubled_obstruction(q):
        return {**report, "status": "EXCLUDED_BY_DOUBLING", **obstruction}
    coords, labels, signs, reps = doubling_orbits(group, ((q-1)//4) % 2 != 0)
    width = len(reps)
    report["nonzero_orbits"] = width-1
    if width-1 > max_orbits:
        return {**report, "status": "NOT_ENUMERATED"}
    dimensions = np.asarray(group)
    by_shift = np.empty((width-1, width, width), dtype=np.int64)
    for j, x in enumerate(reps[1:]):
        shifted = np.ravel_multi_index(((coords+coords[x]) % dimensions).T, group)
        counts = np.zeros((width, width), dtype=np.int64)
        np.add.at(counts, (labels, labels[shifted]), signs*signs[shifted])
        by_shift[j] = counts
    totals = np.zeros(width, dtype=np.int64)
    np.add.at(totals, labels, signs)
    support = 1 << (width-1)
    admissible = 0
    for start in range(0, support, 256):
        if stop is not None and stop():
            return {**report, "status": "INTERRUPTED", "masks_checked": start,
                    "row_sum_compatible_masks": admissible}
        masks = np.arange(start, min(start+256, support), dtype=np.int64)
        words = np.column_stack((np.zeros(len(masks), dtype=np.int64), words_for(masks, np.arange(width-1))))
        keep = np.flatnonzero(words @ totals % 256 == 0)
        admissible += len(keep)
        if not len(keep):
            continue
        vectors = words[keep]
        corr = np.einsum("sxy,mx,my->ms", by_shift, vectors, vectors, optimize=True)
        hits = np.flatnonzero(np.all((corr+1) % 256 == 0, axis=1))
        if len(hits):
            return {**report, "status": "CORRELATION_MATCH", "mask": int(masks[keep[hits[0]]]),
                    "word": (vectors[hits[0], labels]*signs).tolist()}
    return {**report, "status": "EXCLUDED_BY_ENUMERATION", "masks_checked": support,
            "row_sum_compatible_masks": admissible}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cores", type=int, nargs="+", required=True)
    parser.add_argument("--max-orbits", type=int, default=16)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--stop-file", type=Path)
    args = parser.parse_args()
    if not 1 <= args.max_orbits <= 20 or any(q < 5 or q % 4 != 1 for q in args.cores):
        parser.error("require positive conference cores congruent to 1 modulo 4 and at most 20 variable orbits")
    rows = []
    for q in args.cores:
        for group in abelian_groups(q):
            if args.stop_file is not None and args.stop_file.exists():
                break
            report = search(q, group, args.max_orbits, args.stop_file.exists if args.stop_file else None)
            rows.append(report)
            print(json.dumps({k:v for k,v in report.items() if k != "word"}), flush=True)
    args.output.write_text(json.dumps(rows, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
