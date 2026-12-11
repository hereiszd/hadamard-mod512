"""Exhaust block sign switches defined by the two binary Gram defect bases."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

import numpy as np

from build_controls import check_matrix, matrix_packed
from check_rank_two_repair import ORDER, SOURCE, bad_pair
from research_budget import Budget, add_budget_arguments
from resume_research_queue import load, save
from search_3004 import published_matrix


def words(bits):
    return [int.from_bytes(row, "little") for row in np.packbits(bits, axis=1, bitorder="little")]


def labels(bits, basis, expected):
    vectors = words(bits)
    n = len(vectors)
    types = [sum((((n - 2 * (left ^ vectors[j]).bit_count()) % 512) == 256) << k
                 for k, j in enumerate(basis)) for left in vectors]
    if dict(Counter(map(str, types))) != expected:
        raise ValueError("the recorded defect row types do not reproduce")
    return np.searchsorted(sorted(set(types)), types)


class Side:
    def __init__(self, bits, line_types, coordinate_types):
        self.vectors = words(bits)
        self.line_types = line_types
        self.positions = [np.flatnonzero(line_types == t) for t in range(int(line_types.max()) + 1)]
        self.counts = Counter(map(int, coordinate_types))
        self.selectors = words(np.equal(np.arange(len(self.counts))[:, None], coordinate_types))
        self.domains = {pair: tuple(range(0, 1 << len(self.counts), 2))
                        for pair in combinations(range(len(self.positions)), 2)}
        self.restrictions = []

    def keep(self, i, j):
        a, b = (int(self.line_types[k]) for k in (i, j))
        if a == b:
            raise ValueError("a within-type Gram defect contradicts the recorded basis")
        key = min(a, b), max(a, b)
        candidates = self.domains[key]
        if not candidates:
            return
        xor = self.vectors[i] ^ self.vectors[j]
        dots = [self.counts[k] - 2 * (xor & mask).bit_count() for k, mask in enumerate(self.selectors)]
        target = sum(dots)
        allowed = tuple(mask for mask in candidates
                        if (target - 2 * sum(d for k, d in enumerate(dots) if (mask >> k) & 1)) % 512 == 0)
        if allowed != candidates:
            self.domains[key] = allowed
            self.restrictions.append({"line_types": list(key), "indices": [int(i), int(j)], "old_dot": target,
                                      "block_dots": dots, "remaining_differences": list(allowed)})

    def sample(self, check, points):
        for a, b in self.domains:
            check()
            x, y = self.positions[a], self.positions[b]
            for i in x[np.linspace(0, len(x) - 1, min(len(x), points), dtype=int)]:
                for j in y[np.linspace(0, len(y) - 1, min(len(y), points), dtype=int)]:
                    self.keep(i, j)


def find_assignments(rows, columns, check, tally):
    height, width = len(rows.positions), len(columns.positions)
    choices = range(0, 1 << width, 2)
    col_pairs = list(columns.domains)
    prefixes = [{pair: {d & ((1 << level) - 1) for d in columns.domains[pair]} for pair in col_pairs}
                for level in range(height + 1)]

    def visit(level, chosen, col_bits):
        if tally[level] % 256 == 0:
            check()
        tally[level] += 1
        if level == height:
            yield chosen
            return
        for value in choices:
            if any((mask ^ value) not in rows.domains[i, level] for i, mask in enumerate(chosen)):
                continue
            bit_pattern = tuple(col_bits[j] | (((value >> j) & 1) << level) for j in range(width))
            if any((bit_pattern[i] ^ bit_pattern[j]) not in prefixes[level + 1][i, j] for i, j in col_pairs):
                continue
            yield from visit(level + 1, (*chosen, value), bit_pattern)

    return visit(1, (0,), (0,) * width)


def study(source, budget):
    budget.check(force=True)
    previous = load(source)
    h, _ = published_matrix(load(SOURCE)[str(ORDER)])
    digest = sha256(matrix_packed(h)).hexdigest()
    if digest != previous["seed_packed_sha256"] or previous["order"] != ORDER:
        raise ValueError("the source Gram defects refer to a different matrix")
    negative = h < 0
    ro, co = (previous["seed_defects"][side] for side in ("rows", "columns"))
    rt, ct = (labels(bits, info["basis_columns"], info["type_sizes"])
              for bits, info in ((negative, ro), (negative.T, co)))
    row_side, col_side = Side(negative, rt, ct), Side(negative.T, ct, rt)
    row_side.sample(budget.check, 12)
    col_side.sample(budget.check, 12)
    nodes = [0] * (len(row_side.positions) + 1)
    tested = []
    full = None
    while True:
        candidate = next(find_assignments(row_side, col_side, budget.check, nodes), None)
        if candidate is None:
            break
        budget.check(force=True)
        switch = (np.asarray(candidate)[:, None] >> np.arange(len(col_side.positions))) & 1
        signs = negative ^ (switch[rt[:, None], ct] != 0)
        failures = [bad_pair(bits, budget.check) for bits in (signs, signs.T)]
        tested.append({"row_masks": list(candidate), "rows": failures[0], "columns": failures[1]})
        if all(failure is None for failure in failures):
            full = check_matrix(np.where(signs, -1, 1).astype(np.int8))
            if not all(full[s]["mod512"] for s in ("rows", "columns")):
                raise ValueError("the independent full Gram checks failed")
            break
        for side, failure in zip((row_side, col_side), failures, strict=True):
            if failure is not None:
                side.keep(*failure["indices"])
    status = "EXCLUDED" if full is None else "FEASIBLE"
    return {"order": ORDER, "modulus": 512, "seed": SOURCE.as_posix(), "seed_packed_sha256": digest,
            "defect_basis_receipt": source.as_posix(), "shape": [len(row_side.positions), len(col_side.positions)],
            "normalized_boolean_variables": (len(row_side.positions) - 1) * (len(col_side.positions) - 1),
            "row_constraints": row_side.restrictions, "column_constraints": col_side.restrictions,
            "nodes_by_depth": nodes, "whole_candidates": tested, "status": status,
            "rows": "EXCLUDED" if full is None else full["rows"],
            "columns": "EXCLUDED" if full is None else full["columns"],
            "full_matrix": full}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", type=Path, default=Path("results/rank_two_repair_5308_20261211.json"))
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    add_budget_arguments(parser)
    args = parser.parse_args()
    try:
        report = study(args.basis, Budget(args))
    except InterruptedError as error:
        if args.output:
            save(args.output, {"order": ORDER, "status": "interrupted", "reason": str(error)})
        return
    if args.replay and report != load(args.replay):
        raise ValueError("the exact search did not reproduce")
    if args.output:
        save(args.output, report)
    print(json.dumps({k: report[k] for k in ("order", "shape", "status", "nodes_by_depth", "whole_candidates")}))


if __name__ == "__main__":
    main()
