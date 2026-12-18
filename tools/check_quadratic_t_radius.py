"""Bound the number of edits to quadratic-coset T-words."""

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import product
import json
from pathlib import Path

from check_sparse_quadratic_t import squared_norm
from check_t_orbit_norm import TARGETS, T_MODULUS
from search_modular_t_matrices import ALPHABET


RECEIPT = Path("results/quadratic_t_radius_20261209.json")
NORM_STEP = 2 * T_MODULUS


def majority_bound(p):
    """Smallest minority size whose three colour classes can cover all shifts."""
    total = 0
    while True:
        size, extra = divmod(total, 3)
        squares = (3 - extra) * size * size + extra * (size + 1) * (size + 1)
        if total * total - squares >= p - 1:
            return total
        total += 1


def profiles(p):
    half = (p - 1) // 2
    letters = [tuple(map(int, row)) for row in ALPHABET]
    origin = letters[0]
    minority = majority_bound(p)
    orbit_profiles = set()
    for a, b in product(letters, repeat=2):
        sums = [e + half * (x + y) for e, x, y in zip(origin, a, b, strict=True)]
        bulk = [i for i,(x,y) in enumerate(zip(a,b,strict=True)) if x or y]
        other = [i for i in range(4) if i not in bulk]
        # Only the origin can lie outside the coordinates used on the two cosets.
        counts = sorted((abs(sums[i]) for i in bulk), reverse=True)
        tail = sorted((abs(sums[i]) for i in other), reverse=True)
        minimum = minority - sum(tail) if len(bulk) == 1 else 0
        orbit_profiles.add((tuple(counts + tail), len(bulk), minimum))
    return sorted(orbit_profiles)


def pair_options(a, b, budget):
    for x in range(max(0, a - budget), a + budget + 1):
        allowed = budget - abs(x - a)
        for y in range(max(0, b - allowed), b + allowed + 1):
            yield x*x + y*y, abs(x-a) + abs(y-b), x, y


def norm_interval(p, correlation, delta):
    lower = max(-p, correlation - delta)
    upper = min(p, correlation + delta)
    low_shift = ((lower + T_MODULUS-1) // T_MODULUS) * T_MODULUS
    high_shift = (upper // T_MODULUS) * T_MODULUS
    return max(0, p + (p-1)*low_shift), min(p*p, p + (p-1)*high_shift)


def compatible_totals(p, sums, bulk, correlation, edits):
    original_tail = sum(sums[bulk:])
    required_colours = 4 if p % 8 == 7 else 3
    new_colours = max(0, required_colours - bulk - original_tail)
    if edits < new_colours:
        return None
    low_norm, high_norm = norm_interval(p, correlation, 4*edits - 2*new_colours)
    if low_norm > high_norm:
        return None
    budget = 2 * edits
    by_modulus = defaultdict(list)
    for item in pair_options(*sums[2:], budget):
        by_modulus[item[0] % NORM_STEP].append(item)
    for group in by_modulus.values():
        group.sort()
    for norm, distance, x, y in pair_options(*sums[:2], budget):
        complement = by_modulus.get((p - norm) % NORM_STEP, ())
        first = bisect_left(complement, low_norm - norm, key=lambda item: item[0])
        last = bisect_right(complement, high_norm - norm, key=lambda item: item[0])
        for right_norm, right_distance, z, w in complement[first:last]:
            totals = [x, y, z, w]
            if distance + right_distance > budget or sum(totals) > p:
                continue
            colour_edits = max(new_colours, sum(totals[bulk:]) - original_tail)
            if colour_edits > edits:
                continue
            lower, upper = norm_interval(p, correlation, 4*edits - 2*colour_edits)
            if lower <= norm + right_norm <= upper:
                return totals
    return None


def profile_check(p, sums, bulk, min_edits, cap):
    correlation, remainder = divmod(squared_norm(sums) - p, p - 1)
    if remainder:
        raise ValueError("the quadratic reference does not have constant autocorrelation")
    first, totals = None, None
    if min_edits <= cap and compatible_totals(p, sums, bulk, correlation, cap) is not None:
        low, high = min_edits, cap
        while low < high:
            mid = (low + high) // 2
            if compatible_totals(p, sums, bulk, correlation, mid) is None:
                low = mid + 1
            else:
                high = mid
        first = low
        totals = compatible_totals(p, sums, bulk, correlation, first)
    return {"baseline_absolute_totals": list(sums), "bulk_colours": bulk, "baseline_autocorrelation": correlation,
            "minimum_from_colour_counts": min_edits, "first_permitted_edits": first, "line_norm_example": totals}


def check(p, w, cap):
    options = [profile_check(p, sums, bulk, bound, cap) for sums, bulk, bound in profiles(p)]
    first = min((row["first_permitted_edits"] for row in options
                 if row["first_permitted_edits"] is not None), default=cap+1)
    bound = first - 1
    return {"order": 4*p*w, "prime": p, "williamson_order": w, "index": 2, "max_edits_checked": cap,
            "excluded_through": bound, "status": "EXCLUDED" if bound == cap else "PARTIAL",
            "rows": {"excluded_through": bound},
            "columns": {"excluded_through": bound}, "profiles": options}


def study(cap=64, stop_file=None):
    result = []
    for p, w in TARGETS:
        if stop_file is not None and stop_file.exists():
            raise SystemExit("the project paused before the next check")
        result.append(check(p, w, cap))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--output", type=Path)
    mode.add_argument("--replay", type=Path)
    parser.add_argument("--stop-file", type=Path)
    args = parser.parse_args()
    results = study(stop_file=args.stop_file)
    if args.replay:
        if json.loads(args.replay.read_bytes()) != results:
            raise ValueError("the quadratic edit bounds do not reproduce")
    else:
        args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({r["order"]: r["excluded_through"] for r in results}))


if __name__ == "__main__":
    main()
