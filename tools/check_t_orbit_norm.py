"""Replay a line-norm obstruction for sparse changes to T-words."""

import argparse
import json
from functools import lru_cache
from math import lcm
from pathlib import Path

from reduction import prime_power


T_MODULUS = 128
RECEIPT = Path("results/t_orbit_norm_20261208.json")
TARGETS = ((719, 1), (751, 1), (1087, 1), (1319, 1), (1327, 1),
           (491, 3), (1979, 1), (2887, 1))


def line_norm_modulus(orbit_size):
    return T_MODULUS * lcm(2, orbit_size)


def residuals(index, orbit_size, cap):
    """List residual vectors up to permutation and sign, in edit-bound order."""
    for edits in range(cap + 1):
        total = 2 * edits + 1
        for a in range(total // 4 + 1):
            for b in range(a, (total - a) // 3 + 1):
                remaining = total - a - b
                for c in range(b, remaining // 2 + 1):
                    d = remaining - c
                    squared = a*a + b*b + c*c + d*d
                    offset, remainder = divmod(squared - 1, orbit_size)
                    if remainder == 0:
                        yield edits, (a, b, c, d), (index - offset)


def least_edit_bound(index, orbit_size, cap):
    modulus = line_norm_modulus(orbit_size) // orbit_size
    parity = index % 2

    @lru_cache(maxsize=None)
    def single(weight):
        result = {}
        for v in range(-index, index + 1):
            key = ((orbit_size*v*v + 2*weight*v) % modulus, abs(v) % 2)
            if key not in result or abs(v) < abs(result[key]):
                result[key] = v
        return result

    @lru_cache(maxsize=None)
    def pairs(a, b):
        result = {}
        for (x, px), v in single(a).items():
            for (y, py), w in single(b).items():
                size = abs(v) + abs(w)
                if size > index:
                    continue
                key = ((x + y) % modulus, px ^ py)
                if key not in result or size < result[key][0]:
                    result[key] = (size, v, w)
        return result

    checked = 0
    for edits, residual, target in residuals(index, orbit_size, cap):
        checked += 1
        a, b, c, d = residual
        right = pairs(c, d)
        for (value, p), (size, v, w) in pairs(a, b).items():
            match = right.get(((target - value) % modulus, p ^ parity))
            if match is not None and size + match[0] <= index:
                return edits, checked, {"residual": list(residual), "orbit_totals": [v, w, *match[1:]]}
    return None, checked, None


def check(p, w, index, cap):
    if prime_power(p) != (p, 1) or p % 2 != 1 or w not in (1, 3):
        raise ValueError("expected an odd prime and a supported Williamson order")
    if index < 1 or (p - 1) % index or not 0 <= 8*cap < T_MODULUS:
        raise ValueError("expected a divisor of p-1 and an edit bound with 8r < 128")
    size = (p - 1) // index
    allowed, checked, example = least_edit_bound(index, size, cap)
    excluded_through = cap if allowed is None else allowed - 1
    return {"order": 4*p*w, "prime": p, "williamson_order": w, "index": index,
            "orbit_size": size, "line_norm_modulus": line_norm_modulus(size),
            "max_edits_checked": cap, "residuals_checked": checked,
            "excluded_through": excluded_through, "first_permitted_edits": allowed, "line_norm_example": example,
            "status": "EXCLUDED" if allowed is None else "PARTIAL" if allowed else "UNDECIDED_BY_LINE_NORM",
            "rows": {"excluded_through": excluded_through}, "columns": {"excluded_through": excluded_through}}


def study():
    return [check(p, w, index, 15) for p, w in TARGETS
            for index in range(1, 71) if (p - 1) % index == 0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--output", type=Path)
    mode.add_argument("--replay", type=Path)
    args = parser.parse_args()
    records = study()
    if args.replay:
        if records != json.loads(args.replay.read_bytes()):
            raise ValueError("the line-norm exclusions differ from the stored results")
    else:
        args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    totals = {status: sum(row["status"] == status for row in records)
              for status in ("EXCLUDED", "PARTIAL", "UNDECIDED_BY_LINE_NORM")}
    print(json.dumps({"scopes": len(records), "statuses": totals}))


if __name__ == "__main__":
    main()
