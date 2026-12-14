"""Finite C2 projections for specified width-four exact bordered arrays.

Only count possible absolute half-sums and orbit sizes. No lifting or SAT.
"""
import argparse
import json
from math import isqrt, prod
from pathlib import Path

import numpy as np

from replay_hanson_exact import orbit_count

OUTPUT = Path("results/hanson_projections_20261214.json")
# Orders of the coordinate multipliers, not subgroup indices.
PROFILES = {
    (431,): [(43,), (10,), (5,), (2,)],
    (3, 181): [(2, d) for d in (36, 30, 20, 18, 15, 12, 10)],
    (659,): [(47,), (14,), (7,), (2,)],
    (3, 13, 17): [(2, 12, 16), (2, 12, 8), (2, 6, 16), (2, 3, 8), (2, 4, 8)],
    (23, 43): [(11, 21), (11, 7), (11, 3), (2, 21), (2, 7)],
    (3, 13, 37): [(2, 12, 36), (2, 12, 18), (2, 4, 9), (2, 3, 12)],
    (3, 887): [(2, 443), (2, 2)],
}


def multiplier(p, order):
    return next(a for a in range(1, p) if pow(a, order, p) == 1
                and all(pow(a, j, p) != 1 for j in range(1, order) if order % j == 0))


def cycles(move, divisor=1):
    unseen = set(range(len(move)))
    sizes = []
    while unseen:
        i = next(iter(unseen))
        length = 0
        while i in unseen:
            unseen.remove(i)
            i = int(move[i])
            length += 1
        if length % divisor:
            raise ValueError("orbit does not split equally")
        sizes.append(length // divisor)
    return sizes


def weights(move, divisor):
    sizes = cycles(move, divisor)
    # Bit j represents a feasible minus-sign weight of j.
    bits = 1
    for size in sizes:
        bits |= bits << size
    m = sum(sizes)
    return len(sizes), {m - 2*j for j in range(m+1) if (bits >> j) & 1}


def distances(lengths, kind):
    """Map a signed sum to a bitset of possible inter-fibre distances.

    Use the common fibre sum for Y,Z,W. For X retain half the difference,
    relaxing the constraint on the average when X has no swap symmetry.
    """
    states = {0: 1}
    for h in lengths:
        if kind == "common":
            options = [(h, 0), (-h, 0)]
            if h % 2 == 0:
                options.append((0, h))
        else:
            options = [(h, h), (-h, h)]
            if kind == "linear" or h % 2 == 0:
                options.append((0, 0))
        new = {}
        for total, bits in states.items():
            for change, dist in options:
                key = total + change
                new[key] = new.get(key, 0) | (bits << dist)
        states = new
    return states


def add_sets(left, right):
    result = 0
    while right:
        bit = right & -right
        result |= left << (bit.bit_length()-1)
        right ^= bit
    return result


def screen(dims, action, label):
    m = prod(dims)
    q = 2*m + 1
    points = np.indices(dims).reshape(len(dims), -1)
    a = np.ravel_multi_index(action(*points), dims, mode="wrap")
    if len(set(a)) != m:
        raise ValueError(label)
    inverse = np.ravel_multi_index(-points, dims, mode="wrap")
    swap = np.r_[m + a, a]
    # Common linear part on all four lags, together with inversion.
    lags = 2 * orbit_count(a, inverse) - 1
    count, sums = weights(swap, 2)
    if q % 8 == 3:
        family = "X antisymmetric under swap"
        xs = [0] if 1 in sums else []
        signs = 4*count
    else:
        family = "X invariant without swap"
        linear_count, linear_sums = weights(a, 1)
        xs = [x for x in range(0, isqrt(q)+1, 2)
              if x+1 in linear_sums and x-1 in linear_sums]
        signs = 2*linear_count + 3*count
    odd = [y for y in range(1, isqrt(q)+1, 2) if y in sums]
    parents = []
    for x in xs:
        for y in odd:
            for z in odd:
                if y > z:
                    continue
                rest = q - x*x - y*y - z*z
                if rest >= z*z and isqrt(rest)**2 == rest and isqrt(rest) in sums:
                    parents.append([x, y, z, isqrt(rest)])
    viable = []
    if parents:
        lengths = cycles(a)
        common = distances(lengths, "common")
        x_dist = distances(lengths, "anti" if q % 8 == 3 else "linear").get(1, 0)
        for profile in parents:
            possible = x_dist
            for value in profile[1:]:
                possible = add_sets(possible, common[value])
            if (possible >> (2*m-1)) & 1:
                viable.append(profile)
    return dict(order=4*q, group=[2, *dims], linear_action=label, family=family,
                signs=signs, nonzero_lag_orbits=lags, absolute_profiles=len(parents),
                after_swap_bound=len(viable), first_survivor=viable[0] if viable else None)


def study():
    cases = []
    for dims, orders in PROFILES.items():
        for ds in orders:
            factors = [multiplier(p, d) for p, d in zip(dims, ds, strict=True)]
            cases.append(screen(dims, lambda *g: [x*k for x, k in zip(g, factors)],
                                dict(orders=ds, multipliers=factors)))
    for power in (1, 2, 4):
        for k in (1, 2, 4):
            matrix = np.linalg.matrix_power(np.array([[0, 1], [1, 1]]), power) % 3

            def action(r, s, c, d, e):
                return [*(matrix @ np.stack([r, s])), k*c, 3*d+2*e, 4*d+4*e]

            cases.append(screen((3, 3, 5, 5, 5), action,
                                dict(matrix3=matrix.tolist(), multiplier5=k, matrix5=[[3, 2], [4, 4]])))
    return sorted(cases, key=lambda x: (x["order"], x["signs"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = study()
    encoded = json.dumps(data, indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(encoded, encoding="utf-8", newline="\n")
    elif json.loads(encoded) != json.loads(OUTPUT.read_bytes()):
        raise ValueError("projection receipt mismatch")
    for case in data:
        print(case["order"], case["linear_action"], case["signs"], case["nonzero_lag_orbits"],
              case["absolute_profiles"], case["after_swap_bound"], case["first_survivor"])
