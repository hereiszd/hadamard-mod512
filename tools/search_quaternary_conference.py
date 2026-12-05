"""Search cyclic skew-Hermitian conference cores invariant under square units."""

import argparse
import json
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path

import numpy as np

from reduction import check_coupling


def classify(q, square_primes):
    units = np.array([u for u in range(1, q) if gcd(u, q) == 1 and all(
        pow(u, (p - 1) // 2, p) == 1 for p in square_primes
    )])
    classes = np.full(q, -1, dtype=np.int32)
    reps = []
    for x in range(q):
        if classes[x] < 0:
            classes[x * units % q] = len(reps)
            reps.append(x)
    return classes, reps


def search(q, classes, reps):
    radices = []
    for i, x in enumerate(reps[1:], 1):
        opposite = int(classes[-x % q])
        if i <= opposite:
            radices.append((i, opposite, 2 if i == opposite else 4))
    bits = len(reps) - 1
    cos = np.array([1, 0, -1, 0, 0], dtype=np.int32)
    sin = np.array([0, 1, 0, -1, 0], dtype=np.int32)
    weights = np.bincount(classes)
    x = np.arange(q)
    residuals = []
    for shift in sorted(reps[1:], key=lambda u: (gcd(q, u), u), reverse=True):
        keep = (x != 0) & (x != (-shift) % q)
        residuals.append((classes[x[keep]], classes[(x[keep] + shift) % q]))
    survivors = []
    for start in range(0, 2**bits, 4096):
        labels = np.arange(start, min(start + 4096, 2**bits), dtype=np.int32)
        phase = np.full((len(labels), len(reps)), 4, dtype=np.int8)
        for i, j, radix in radices:
            k = labels % radix
            labels //= radix
            if i == j:
                phase[:, i] = 1 + 2*k
            else:
                phase[:, i], phase[:, j] = k, (2-k) % 4
        phase = phase[(cos[phase] @ weights == 0) & (sin[phase] @ weights == 0)]
        for left, right in residuals:
            if len(phase) == 0:
                break
            delta = (phase[:, left] - phase[:, right]) % 4
            phase = phase[(cos[delta].sum(axis=1) == -1) & (sin[delta].sum(axis=1) == 0)]
        survivors.extend(phase.tolist())
    for phase in survivors:
        indices = np.array(phase)[classes[(x[None, :] - x[:, None]) % q]]
        real = np.zeros((q+1, q+1), dtype=np.int32)
        imag = np.zeros_like(real)
        real[0, 1:], real[1:, 0] = 1, -1
        real[1:, 1:], imag[1:, 1:] = cos[indices], sin[indices]
        blocks = np.stack((real, -imag, imag, real), axis=-1)
        matrix = blocks.reshape(q+1, q+1, 2, 2).transpose(0, 2, 1, 3).reshape(2*q+2, 2*q+2)
        check_coupling({"b": q+1, "d": 2, "P": matrix})
    return survivors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--b", type=int, nargs="+", required=True)
    parser.add_argument("--output", type=Path, default=Path("results/quaternary_conference_search.json"))
    args = parser.parse_args()
    records = []
    for b in args.b:
        q = b - 1
        if b < 6 or b % 4 != 2:
            parser.error("b must be at least 6 and congruent to 2 modulo 4")
        primes = tuple(p for p in range(3, q+1, 2) if q % p == 0 and
                       all(p % j for j in range(3, isqrt(p)+1, 2)))
        classes, reps = classify(q, primes)
        scopes = (primes,) if len(reps) <= 18 else combinations(primes, len(primes)-1)
        for scope in scopes:
            classes, reps = classify(q, scope)
            if len(reps) > 18:
                raise ValueError(f"too many orbit masks at b={b}, primes={scope}")
            survivors = search(q, classes, reps)
            record = {"b": b, "cyclic_core_size": q, "square_conditions_mod_primes": scope,
                      "orbit_representatives": reps, "phase_assignments": 2**(len(reps)-1),
                      "survivor_count": len(survivors), "example_phase_exponents": survivors[:1],
                      "status": "VERIFIED" if survivors else "EXCLUDED"}
            records.append(record)
            print(b, scope, record["phase_assignments"], len(survivors), flush=True)
    args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
