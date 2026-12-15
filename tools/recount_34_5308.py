"""Independent check for the C2 x C17 obstruction in the (2,2,3) action.

Use integer tuples and grouped sign multiplicities. No bitset or import
from the first projection implementation. Run in the repository root.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import argparse


def origin(is_x):
    # A on C3 x C13 has cycles 1, 2, 12, 12, 12.
    # At layer zero a swap-invariant word alternates on each even cycle.
    choices = []
    for length in [1, 2, 12, 12, 12]:
        modes = []
        for a, b in product([-1, 1], repeat=2):
            if is_x:
                u, v = a*length, b*length
            elif length == 1 and a != b:
                continue
            else:
                u = v = (a+b)*length//2
            modes.append((u, v, length * (a != b)))
        choices.append(modes)
    return {tuple(map(sum, zip(*c))) for c in product(*choices)}


def nonzero(count, weight):
    # Count minus signs on each layer above coordinate 1.
    # k counts common negatives. Every discrepancy repeats over all 16 units.
    for i, j in product(range(count+1), repeat=2):
        for k in range(max(0, i+j-count), min(i, j)+1):
            yield ((count-2*i)*weight, (count-2*j)*weight, 16*weight*(i+j-2*k))


def table(is_x):
    # Three 16-cycles and twelve 48-cycles above nonzero coordinates.
    blocks = {(a+b, c+d, e+f) for a,c,e in nonzero(3, 1)
              for b,d,f in nonzero(12, 3)}
    out = defaultdict(set)
    for u, v, d0 in origin(is_x):
        for a, b, d1 in blocks:
            first = u + (16*a if is_x else 8*(a+b))
            second = v + (16*b if is_x else 8*(a+b))
            if first-second != 2*int(is_x):
                continue
            h = (first+second)//2
            if not 0 <= h <= 36:
                continue
            norm = u*u + v*v + 16*(a*a + b*b)
            swap = 2*u*v + 32*a*b
            if norm <= 5308-4*39:
                out[h, norm, swap].add((d0+d1) % 32)
    return out


def pairs(left, right):
    result = defaultdict(set)
    for (x, n, s), a in left.items():
        for (y, m, t), b in right.items():
            if x*x+y*y <= 1327 and n+m <= 5152:
                result[x*x+y*y, n+m, s+t].update((i+j) % 32 for i in a for j in b)
    return result


def main():
    x, y = table(True), table(False)
    xy, zw = pairs(x, y), pairs(y, y)
    compatible = []
    for (q, n, s), left in sorted(xy.items()):
        right = zw.get((1327-q, 5152-n, 156-s))
        if right:
            if any((1325-i) % 32 in right for i in left):
                raise ValueError("surviving 34-point projection")
            compatible.append(dict(xy=[q,n,s], xy_mod32=sorted(left),
                                   zw_mod32=sorted(right)))
    return dict(quotient=34, targets=[1327,5152,156,1325],
                xy_keys=len(xy), zw_keys=len(zw), before_distance=compatible,
                remaining=0)


if __name__ == "__main__":
    path = Path("results/independent_34_5308_20261215.json")
    result = main()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    if not parser.parse_args().write:
        if result != json.loads(path.read_bytes()):
            raise ValueError("replay failed")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(result["xy_keys"], result["zw_keys"], len(result["before_distance"]), result["remaining"])
