"""Exhaust rank-two sign repairs of the recorded 5308-order mod-256 seed."""

import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from build_controls import check_matrix, matrix_packed
from check_gram_lift_rank import RECEIPT as DEFECT_RECEIPT, YUM, binary_rank, defect_vectors
from research_budget import Budget, add_budget_arguments
from resume_research_queue import load, save
from search_3004 import published_matrix


ORDER = 5308
SOURCE = YUM / "dyadic_verified.json"


def column_basis(defect):
    """Keep the original columns used as a binary basis of this symmetric matrix."""
    pivots, indices, vectors = {}, [], []
    for i, original in enumerate(defect):
        vector = original
        while vector:
            pivot = vector.bit_length()
            if pivot not in pivots:
                pivots[pivot] = vector
                indices.append(i)
                vectors.append(original)
                break
            vector ^= pivots[pivot]
    types = [sum(((v >> i) & 1) << j for j, v in enumerate(vectors)) for i in range(len(defect))]
    return indices, np.asarray(types, dtype=np.uint8)


def pivot(matrix):
    nonzero = np.flatnonzero(np.any(matrix, axis=1))
    if not len(nonzero):
        return None
    i = int(nonzero[0])
    return i, int(np.flatnonzero(matrix[i])[0])


def rank_up_to_three(matrix, check):
    """Return up to three pivot positions with a nonzero integer minor."""
    first = pivot(matrix)
    if first is None:
        return [], []
    i, j = first
    a = matrix[i, j]
    remaining = a * matrix - matrix[:, j, None] * matrix[i, :]
    second = pivot(remaining)
    if second is None:
        return [i], [j]
    k, l = second
    b = remaining[k, l]
    for lo in range(0, len(matrix), 128):
        check()
        hi = lo + 128
        third = pivot(b * remaining[lo:hi] - remaining[lo:hi, l, None] * remaining[k, :])
        if third is not None:
            row, col = third
            return [i, k, lo + row], [j, l, col]
    return [i, k], [j, l]


def parity_form(left, right):
    return sum(right << (4 * i) for i in range(4) if (left >> i) & 1)


def bad_pair(signs, check):
    words = [int.from_bytes(row, "little") for row in np.packbits(signs, axis=1, bitorder="little")]
    order = len(words)
    for i, left in enumerate(words):
        if i % 64 == 0:
            check()
        for j, right in enumerate(words[:i]):
            dot = order - 2 * (left ^ right).bit_count()
            if dot % 512:
                return {"indices": [j, i], "inner_product": dot}
    return None


def experiment(budget, progress=None):
    budget.check(force=True)
    matrix, _ = published_matrix(load(SOURCE)[str(ORDER)])
    digest = sha256(matrix_packed(matrix)).hexdigest()
    expected = next(item for item in load(DEFECT_RECEIPT) if item["order"] == ORDER)
    if digest != expected["sha256_packed_rows"]:
        raise ValueError("the starting matrix digest differs")
    negatives = matrix < 0
    types, checks = [], {}
    for side, signs in (("rows", negatives), ("columns", negatives.T)):
        budget.check(force=True)
        defect, bad, divisor = defect_vectors(signs, budget.stop)
        indices, codes = column_basis(defect)
        if (len(indices), bad, divisor) != (
            expected[side]["defect_rank_mod2"], expected[side]["nonzero_defect_pairs"], 256,
        ) or len(indices) != 4:
            raise ValueError(f"the {side} Gram defect differs")
        types.append(codes)
        checks[side] = {"defect_rank": len(indices), "defect_pairs": bad, "basis_columns": indices,
                        "type_sizes": dict(sorted(Counter(map(int, codes)).items()))}
    row_types, col_types = types
    row_blocks = {u: np.flatnonzero(row_types == u) for u in sorted(set(map(int, row_types))) if u}
    col_blocks = {v: np.flatnonzero(col_types == v) for v in sorted(set(map(int, col_types))) if v}
    constraints = []
    for u, row in row_blocks.items():
        for v, col in col_blocks.items():
            budget.check()
            i, j = rank_up_to_three(matrix[np.ix_(row, col)], budget.check)
            if len(i) == 3:
                constraints.append({"row_type": u, "column_type": v, "form": parity_form(u, v),
                                    "minor_rows": row[i].tolist(), "minor_columns": col[j].tolist()})
    forms = [case["form"] for case in constraints]
    capacity = Counter()
    eligible = []
    for code in range(1, 1 << 16):
        if code % 1024 == 0:
            budget.check()
        rank = binary_rank(((code >> (4 * j)) & 15 for j in range(4)), budget.stop)
        if rank > 2:
            continue
        capacity[rank] += 1
        if not any((form & code).bit_count() & 1 for form in forms):
            eligible.append(code)
    if dict(capacity) != {1: 225, 2: 7350}:
        raise ValueError("the enumeration of binary matrices differs")
    report = {"order": ORDER, "modulus": 512, "seed": SOURCE.as_posix(), "seed_packed_sha256": digest,
              "repair_rank_over_Q": 2, "seed_defects": checks, "coefficients_by_rank": dict(capacity),
              "forbidden_flip_blocks": constraints, "constraint_rank": binary_rank(forms, budget.stop),
              "potential_masks": len(eligible), "rejected_by_block_minors": sum(capacity.values()) - len(eligible),
              "surviving_coefficients": eligible, "rank_rejections": [], "gram_rejections": [], "witnesses": []}
    for code in eligible:
        budget.check(force=True)
        lookup = np.asarray([[(parity_form(u, v) & code).bit_count() & 1 for v in range(16)]
                             for u in range(16)], dtype=np.int8)
        flipped = lookup[row_types[:, None], col_types]
        change = -matrix * flipped
        rank_rows, rank_cols = rank_up_to_three(change, budget.check)
        if len(rank_rows) != 2:
            report["rank_rejections"].append({"coefficient": code, "rows": rank_rows, "columns": rank_cols})
        else:
            signs = negatives ^ (flipped != 0)
            row = bad_pair(signs, budget.check)
            col = bad_pair(signs.T, budget.check)
            if row is not None or col is not None:
                report["gram_rejections"].append({"coefficient": code, "rows": row, "columns": col})
            else:
                report["witnesses"].append({"coefficient": code, "full_matrix": check_matrix(matrix + 2 * change)})
        if progress is not None:
            save(progress, {**report, "status": "running"})
    excluded = not report["witnesses"]
    return {**report, "status": "EXCLUDED" if excluded else "FEASIBLE",
            "rows": "EXCLUDED" if excluded else "VERIFIED", "columns": "EXCLUDED" if excluded else "VERIFIED"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    add_budget_arguments(parser)
    args = parser.parse_args()
    try:
        result = experiment(Budget(args), args.output)
    except InterruptedError as error:
        if args.output is not None:
            partial = load(args.output) if args.output.exists() else {"order": ORDER}
            save(args.output, {**partial, "status": "interrupted", "reason": str(error)})
        return
    if args.replay is not None and result != load(args.replay):
        # JSON uses string keys even for integer-indexed counts.
        if json.loads(json.dumps(result)) != load(args.replay):
            raise ValueError("the exact run did not reproduce")
    if args.output is not None:
        save(args.output, result)
    print(json.dumps({k: result[k] for k in ("order", "status", "constraint_rank", "potential_masks", "rows", "columns")}))


if __name__ == "__main__":
    main()
