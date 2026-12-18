"""Check whether refining the points 1 and 2 changes the T-word family."""

import argparse
import json
from collections import Counter
from functools import cache
from pathlib import Path

import numpy as np

from check_t_orbit_norm import TARGETS, least_edit_bound
from replay_conference_factors import field_labels


RECEIPT = Path("results/t_double_point_20261208.json")
OPPOSITE_RECEIPT = Path("results/t_opposite_points_20261209.json")
RANK_PRIME = 257


@cache
def orbit_data(p, index):
    group, labels = field_labels(p, index)
    if group != (p,):
        raise ValueError("the shift formulas use the additive group of a prime field")
    phases = np.minimum(labels[1:], labels[:0:-1])
    _, representatives, inverse = np.unique(phases, return_index=True, return_inverse=True)
    return labels, representatives[inverse]


def shift_differences(p, index, second=2, distinct=True):
    labels, reference = orbit_data(p, index)
    shifts = np.arange(1, p)
    rows = np.arange(p - 1)
    width = index + 1
    forms = np.zeros((p - 1, 2 * width + 1), dtype=np.int64)
    for j, point in enumerate((1, second)):
        for direction in (1, -1):
            forms[rows, j * width + labels[(point + direction * shifts) % p]] += 1
    forms[[second - 2, p - second], -1] = 1
    differences = forms - forms[reference]
    return np.unique(differences, axis=0) if distinct else differences


def rank_mod_prime(matrix, prime):
    matrix = matrix % prime
    rank = 0
    for column in range(matrix.shape[1]):
        candidates = np.flatnonzero(matrix[rank:, column])
        if not len(candidates):
            continue
        pivot = rank + candidates[0]
        matrix[[rank, pivot]] = matrix[[pivot, rank]]
        tail = matrix[rank, column:]
        tail[:] = tail * pow(int(tail[0]), -1, prime) % prime
        below = np.flatnonzero(matrix[rank+1:, column]) + rank + 1
        matrix[below, column:] = (matrix[below, column:] - matrix[below, column, None] * tail) % prime
        rank += 1
    return rank


def check(p, w, index):
    if p <= 3 or p % 4 != 3 or index < 1 or (p - 1) % index or w not in (1, 3):
        raise ValueError("incompatible prime, orbit index, or Williamson order")
    matrix = shift_differences(p, index)
    width = index + 1
    kernel = np.zeros((2 * width + 1, 3), dtype=np.int64)
    kernel[:width, 0] = 1
    kernel[width:-1, 1] = 1
    kernel[0, 2] = -1
    kernel[-1, 2] = 1
    if np.any(matrix @ kernel):
        raise ValueError("the three prescribed vectors must be in the integer kernel")
    rank = rank_mod_prime(matrix, RANK_PRIME)
    if rank == 2 * index:
        orbit = (p - 1) // index
        excluded = least_edit_bound(index, orbit, 0)[0] is None
        status = "EXCLUDED" if excluded else "EQUIVALENT_TO_UNSPLIT"
    else:
        status = "UNDECIDED_BY_RANK"
    return {"order": 4*p*w, "prime": p, "williamson_order": w, "index": index, "points": [1, 2],
            "rank_prime": RANK_PRIME, "variables": matrix.shape[1], "distinct_equations": len(matrix),
            "rank": rank, "status": status, "rows": status, "columns": status}


def study():
    return [check(p, w, index) for p, w in TARGETS for index in range(1, 71) if (p - 1) % index == 0]


def opposite_points(p, w, index):
    labels, reference = orbit_data(p, index)
    rows = np.arange(p - 1)
    shifts = rows + 1
    forms = np.zeros((p - 1, index + 2), dtype=np.int64)
    for direction in (1, -1):
        forms[rows, labels[(1 + direction * shifts) % p]] += 1
    forms[[1, p - 3], -1] = 1
    differences = np.unique(forms - forms[reference], axis=0)
    rank = rank_mod_prime(differences, RANK_PRIME)
    if rank == index + 1:
        orbit = (p - 1) // index
        excluded = least_edit_bound(index, orbit, 0)[0] is None
        status = "EXCLUDED" if excluded else "EQUIVALENT_TO_UNSPLIT"
    else:
        status = "UNDECIDED_BY_RANK"
    return {"order": 4*p*w, "prime": p, "williamson_order": w, "index": index, "points": [1, p-1],
            "rank_prime": RANK_PRIME, "variables": differences.shape[1], "distinct_equations": len(differences),
            "rank": rank, "status": status, "rows": status, "columns": status}


def opposite_study():
    return [opposite_points(p, w, index) for p, w in TARGETS
            for index in range(1, 71) if (p - 1) % index == 0]


def check_ratios(p, index, stop_file=None):
    ranks = Counter()
    undetermined = []
    for second in range(2, p - 1):
        if second > pow(second, -1, p):
            continue
        if stop_file is not None and stop_file.exists():
            raise SystemExit("the quota guard stopped the ratio check")
        matrix = shift_differences(p, index, second, distinct=False)
        expected = 2 * index + int(second != 2)
        stride = max(1, len(matrix) // (6 * matrix.shape[1]))
        rank = rank_mod_prime(matrix[::stride], RANK_PRIME)
        if rank < expected:
            rank = rank_mod_prime(matrix, RANK_PRIME)
        if rank != expected:
            undetermined.append(second)
        ranks[rank] += 1
    status = "PARTIAL" if undetermined else "EQUIVALENT_TO_UNSPLIT"
    return {"order": 4*p, "prime": p, "index": index, "rank_prime": RANK_PRIME,
            "ratio_representatives": sum(ranks.values()), "rank_counts": {str(k): v for k,v in sorted(ranks.items())},
            "undetermined_second_points": undetermined, "status": status, "rows": status, "columns": status}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--output", type=Path)
    mode.add_argument("--replay", type=Path)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument("--nonopposite-pairs", action="store_true")
    scope.add_argument("--opposite-pairs", action="store_true")
    parser.add_argument("--stop-file", type=Path)
    args = parser.parse_args()
    if args.nonopposite_pairs:
        records = [check_ratios(p, index, args.stop_file) for p,index in ((2887,26),(751,30),(751,50))]
    elif args.opposite_pairs:
        records = opposite_study()
    else:
        records = study()
    if args.replay:
        if records != json.loads(args.replay.read_bytes()):
            raise ValueError("the two-point reductions differ from the stored results")
    else:
        args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    totals = {status: sum(row["status"] == status for row in records)
              for status in sorted({row["status"] for row in records})}
    print(json.dumps({"scopes": len(records), "statuses": totals}))


if __name__ == "__main__":
    main()
