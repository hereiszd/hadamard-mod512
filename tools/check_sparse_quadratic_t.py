"""Necessary line-norm conditions for sparse changes to quadratic T-words."""

import argparse
import json
from itertools import product
from math import isqrt
from pathlib import Path

from reduction import prime_power
from search_modular_t_matrices import ALPHABET, T_MODULUS


def squared_norm(word):
    return sum(value*value for value in word)


def baseline_totals(p):
    half = (p-1)//2
    alphabet = [tuple(map(int, row)) for row in ALPHABET]
    origin = alphabet[0]
    profiles = set()
    for left, right in product(alphabet, repeat=2):
        totals = tuple(o + half*(a+b) for o,a,b in zip(origin, left, right, strict=True))
        opposite = tuple(-v for v in left) == right
        profiles.add((tuple(sorted(map(abs, totals), reverse=True)), opposite))
    return sorted(profiles)


def nearby_totals(baseline, norm, radius):
    """Enumerate the nonnegative totals within the line-sum distance bound."""
    if not 0 <= norm <= (sum(baseline) + radius)**2:
        return
    a,b,c,d = baseline
    for x in range(max(0, a-radius), min(a+radius, isqrt(norm)) + 1):
        rem = radius - abs(x-a)
        norm_x = norm - x*x
        for y in range(max(0, b-rem), min(b+rem, isqrt(norm_x)) + 1):
            rem_xy = rem - abs(y-b)
            norm_xy = norm_x - y*y
            for z in range(max(0, c-rem_xy), min(c+rem_xy, isqrt(norm_xy)) + 1):
                norm_xyz = norm_xy - z*z
                w = isqrt(norm_xyz)
                if w*w == norm_xyz and abs(w-d) <= rem_xy - abs(z-c):
                    yield (x,y,z,w)


def check(p, w, cap):
    if prime_power(p) != (p, 1) or p % 4 != 3 or not 0 <= 8*cap < T_MODULUS:
        raise ValueError("the correction bound requires a prime three modulo four and 8r < 128")
    cases = []
    for baseline, opposite in baseline_totals(p):
        autocorr, remainder = divmod(squared_norm(baseline)-p, p-1)
        if remainder:
            raise ValueError("the baseline nonzero-shift autocorrelation is not constant")
        lower, upper = max(-p, autocorr - 4*cap), min(p, autocorr + 4*cap)
        eligible = list(range(((lower+T_MODULUS-1)//T_MODULUS)*T_MODULUS, upper+1, T_MODULUS))
        if opposite and p-1 > cap*(cap+1):
            cases.append({"baseline_absolute_line_totals": baseline, "baseline_nonzero_autocorrelation": autocorr,
                          "exceptional_shift_bound":cap*(cap+1), "candidates": [],
                          "reason":"even_correction_at_a_generic_shift"})
            continue
        candidates = []
        for k in eligible:
            norm = p + (p-1)*k
            totals = list(nearby_totals(baseline, norm, 2*cap))
            candidates.append({"required_autocorrelation": k, "required_line_norm": norm,
                               "compatible_line_totals": len(totals), "sample": totals[:1]})
        cases.append({"baseline_absolute_line_totals": baseline, "baseline_nonzero_autocorrelation": autocorr,
                      "candidates": candidates})
    excluded = not any(item["compatible_line_totals"] for case in cases for item in case["candidates"])
    result = {"order":4*p*w, "t_prime":p, "williamson_order":w, "index":2, "max_changed_positions":cap,
              "modulus":512, "t_modulus":T_MODULUS, "line_sum_distance_bound":2*cap,
              "correlation_distance_bound":4*cap, "profiles":cases,
              "status":"EXCLUDED" if excluded else "UNDECIDED_BY_LINE_NORM"}
    if excluded:
        result.update(rows="EXCLUDED", columns="EXCLUDED")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    scopes = [(719,1),(751,1),(1087,1),(1319,1),(1327,1),(491,3),(1979,1),(2887,1)]
    records = [check(p, w, 15) for p,w in scopes]
    args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    print([(row["order"], row["status"]) for row in records])


if __name__ == "__main__":
    main()
