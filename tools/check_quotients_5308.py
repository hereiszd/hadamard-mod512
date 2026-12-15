"""Exact necessary projections for one width-four integer family at order 5308."""
import argparse
import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path

DIMS = (3, 13, 17)
A = (2, 2, 3)
M = 663
Q = 1327
OUT = Path("results/quotients_5308_20261215.json")


def cycles():
    points = set(product(*(range(p) for p in DIMS)))
    result = []
    while points:
        first = min(points)
        point = first
        orbit = []
        while point in points:
            points.remove(point)
            orbit.append(point)
            point = tuple(x*a % p for x, a, p in zip(point, A, DIMS))
        assert point == first
        result.append(orbit)
    return result


def section(orbits, axis, zero, is_x):
    """Possible layer sums at coordinate 0 or 1, with a bit for each full swap distance."""
    p = DIMS[axis]
    states = {(0, 0): 1}
    for orbit in orbits:
        if (orbit[0][axis] == 0) != zero:
            continue
        h = len(orbit)
        if zero:
            w = h
        else:
            w = h // (p-1)
            assert all(sum(b[axis] == j for b in orbit) == w for j in range(1, p))
            assert len({i % 2 for i, b in enumerate(orbit) if b[axis] == 1}) == 1
        choices = [(w, w, 0), (-w, -w, 0)]
        if not is_x and zero:
            if h % 2 == 0:
                choices.append((0, 0, h))
        else:
            assert is_x or h % 2 == 0
            choices.extend([(w, -w, h), (-w, w, h)])
        nxt = defaultdict(int)
        for (u, v), bits in states.items():
            for a, b, d in choices:
                nxt[u+a, v+b] |= bits << d
        states = nxt
    return states


def plus(bits, other):
    if bits.bit_count() > other.bit_count():
        bits, other = other, bits
    result = 0
    while bits:
        bit = bits & -bits
        result |= other << (bit.bit_length()-1)
        bits ^= bit
    return result


def options(orbits, axis, is_x):
    p = DIMS[axis]
    zero = section(orbits, axis, True, is_x)
    unit = section(orbits, axis, False, is_x)
    result = defaultdict(lambda: defaultdict(int))
    for (u, v), bits in unit.items():
        # Sum and difference of layer entries, divided by two.
        s, d = (u+v)//2, (u-v)//2
        for h in range(int(not is_x), isqrt(Q)+1, 2):
            if is_x:
                pair = (h + 1 - (p-1)*u, h - 1 - (p-1)*v)
            else:
                # Both layers average over the two alternating values.
                pair = (h - (p-1)*s,) * 2
            if pair not in zero:
                continue
            a, b = (pair[0]+pair[1])//2, (pair[0]-pair[1])//2
            es = a*a + (p-1)*s*s
            ed = b*b + (p-1)*d*d
            if es <= Q and ed <= Q - 2*(M//p):
                result[h][es, ed] |= plus(bits, zero[pair])
    return result


def study():
    orbits = cycles()
    assert len(orbits) == 20 and sum(1 + (len(o) % 2 == 0) for o in orbits) == 39
    parents = [(x, y, z, w) for x in range(0, isqrt(Q)+1, 2)
               for y, z, w in combinations_with_replacement(range(1, isqrt(Q)+1, 2), 3)
               if x*x+y*y+z*z+w*w == Q]
    # Retain exactly the C2 profiles allowed by the actual orbit sizes.
    def sums(weights):
        r = {0}
        for k in weights:
            r = {a+b for a in r for b in (k, -k)}
        return r
    xset = sums([len(o) for o in orbits])
    yset = sums([len(o)//2 for o in orbits if len(o)%2 == 0 for _ in range(2)]
                + [len(o) for o in orbits if len(o)%2])
    parents = [v for v in parents if v[0]+1 in xset and v[0]-1 in xset
               and set(v[1:]) <= yset]
    assert len(parents) == 34
    rows = []
    common = set(parents)
    for axis, p in enumerate(DIMS):
        X, Y = options(orbits, axis, True), options(orbits, axis, False)
        target = Q - 2*(M//p)

        @lru_cache(None)
        def join(first_x, h, k):
            out = defaultdict(int)
            for (i, j), l in (X if first_x else Y)[h].items():
                for (a, b), r in Y[k].items():
                    if i+a <= Q and j+b <= target:
                        out[i+a, j+b] |= plus(l, r)
            return out

        passed = []
        for profile in parents:
            x, y, z, w = profile
            other = join(False, z, w)
            for (a, b), mask in join(True, x, y).items():
                rest = other.get((Q-a, target-b), 0)
                if rest and (plus(mask, rest) >> (2*M-1)) & 1:
                    passed.append(profile)
                    break
        common.intersection_update(passed)
        rows.append(dict(quotient=2*p, fibre=M//p, energy=[Q, target],
                         passed=passed, survivors=len(passed)))
    return dict(order=5308, group=(2, *DIMS), multiplier=A, orbit_signs=157,
                scope="integer bordered array, X linear, YZW swap, separate projections",
                profiles=parents, checks=rows, intersection=sorted(common),
                row_excluded=len(parents)-len(common), column_excluded=len(parents)-len(common))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = study()
    encoded = json.dumps(data, indent=2) + "\n"
    if args.write:
        OUT.write_text(encoded, encoding="utf-8", newline="\n")
    elif json.loads(encoded) != json.loads(OUT.read_bytes()):
        raise ValueError("projection results changed")
    print([(r["quotient"], r["survivors"]) for r in data["checks"]], data["intersection"])
