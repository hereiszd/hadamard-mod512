"""Search four-word inflations with a free 27-point outer group and inner F_19."""

import argparse
import json
from math import prod
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, gos_array, inflate
from replay_direct_inflations import find_corner, seed_descriptor, seed_rows
from search_2876 import coset_labels, group_tables, words_for
from search_bordered_cosets import terms_by_shift
from search_split_fibre import watch


def labels_for(group, index):
    inner = coset_labels(19, 2, index)
    return (((index + 1)*np.arange(prod(group[:-1]))[:, None]) + inner).ravel()


def model_for(group, index, target):
    labels = labels_for(group, index)
    plus, _ = group_tables(group)
    forms = terms_by_shift(labels, plus)
    sizes = np.bincount(labels).tolist()
    pairs = sorted({(j, k) for form in forms for j, k, _ in form if j != k})
    model = cp_model.CpModel()
    words, populations, correlations = [], [], []
    for w in range(4):
        bits = [model.new_bool_var(f"negative_{w}_{j}") for j in range(len(sizes))]
        words.append(bits)
        population = model.new_int_var(0, 4, f"population_{w}")
        populations.append(population)
        model.add(cp_model.LinearExpr.weighted_sum(bits, sizes) == 128 * population)
        if w:
            model.add(populations[-2] <= population)
        width = index + 1
        digits = []
        for start in range(0, len(sizes), width):
            digit = model.new_int_var(0, (1 << width) - 1, "fibre")
            model.add(digit == sum((1 << j) * bit for j, bit in enumerate(bits[start:start + width])))
            digits.append(digit)
        model.add_min_equality(digits[0], digits)
        table = {(i, i): bit for i, bit in enumerate(bits)}
        for i, j in pairs:
            pair = model.new_bool_var(f"intersection_{w}_{i}_{j}")
            model.add_multiplication_equality(pair, [bits[i], bits[j]])
            table[i, j] = pair
        correlations.append(table)
    total = sum(populations)
    model.add(total == 2 * model.new_int_var(0, 8, "half_total_population"))
    for form, representative in forms.items():
        variables = [table[i, j] for table in correlations for i, j, _ in form]
        coefficients = [count for _, _, count in form] * 4
        count = cp_model.LinearExpr.weighted_sum(variables, coefficients)
        step = model.new_int_var(0, 16, f"overlap_step_{representative}")
        model.add(count == target + 128 * step)
        model.add(count <= 128 * total)
    return model, words, len(forms)


def verify(record):
    group, p, rank, s = record["group"], prod(record["group"]), 4, record["seed_order"]
    if group[-1] != 19 or prod(group[:-1]) != 27 or record["order"] != s + rank * (p-1):
        raise ValueError("inconsistent fibre parameters")
    labels = labels_for(group, record["inner_orbit_index"])
    words = words_for(record["masks"], labels).astype(np.int8)
    sums = words.sum(axis=1)
    if np.any(sums % 256 != 1) or np.count_nonzero(sums % 512 == 257) % 2:
        raise ValueError("the words fail the constant-vector conditions")
    plus, inverse = group_tables(group)
    for side in (plus, plus[inverse]):
        corr = np.einsum("ksx,kx->s", words[:, side[1:]], words, dtype=np.int64)
        if np.any((corr - (rank-s)) % 512):
            raise ValueError("a nonzero shift failed the Gram condition")
    seed = seed_descriptor(s)
    corner = find_corner(s, seed, rank)
    rows, columns, signs = (corner[key] for key in ("rows", "columns", "column_signs"))
    row_order = rows + sorted(set(range(s)) - set(rows))
    col_order = columns + sorted(set(range(s)) - set(columns))
    exact = seed_rows(s, seed, np.array(row_order))[:, col_order].astype(np.int8)
    exact[:, :rank] *= np.array(signs, dtype=np.int8)
    matrix = inflate(exact, gos_array(words, plus[inverse], inverse), p, rank)
    full = check_matrix(matrix)
    if full["order"] != record["order"] or not all(full[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("an assembled Gram check failed")
    return {"seed": seed, "corner": corner, "word_sums": sums.tolist(), "full_matrix": full}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int)
    parser.add_argument("--outer", type=int, nargs="+")
    parser.add_argument("--inner-index", type=int, choices=(2, 3))
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        stored = json.loads(args.replay.read_bytes())
        recovered = verify(stored)
        if any(stored[key] != value for key, value in recovered.items()):
            raise ValueError("fibre witness differs on replay")
        print(json.dumps(recovered))
        return
    if (None in (args.order, args.outer, args.inner_index, args.seconds, args.random_seed, args.stop_file, args.output)
            or prod(args.outer) != 27 or args.order < 2052 or args.order % 4 or args.seconds <= 0):
        parser.error("supply a 27-point outer group, target order, inner index, time limit and paths")
    group = [*args.outer, 19]
    target = (-args.order // 4) % 128
    model, choices, forms = model_for(group, args.inner_index, target)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    elapsed, conflicts = 0, 0
    if args.stop_file.exists():
        status = "UNKNOWN"
    else:
        finished = Event()
        Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
        try:
            outcome = solver.solve(model)
        finally:
            finished.set()
        if outcome == cp_model.MODEL_INVALID:
            raise ValueError(model.validate())
        status, elapsed, conflicts = solver.status_name(outcome), solver.wall_time, solver.num_conflicts
    report = {"order": args.order, "group": group, "modulus": 512, "rank": 4, "seed_order": args.order - 2048,
              "inner_orbit_index": args.inner_index, "nonzero_overlap_mod128": target, "shift_forms": forms,
              "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": 1, "status": status,
              "elapsed_seconds": elapsed, "conflicts": conflicts}
    if status == "INFEASIBLE":
        report["rows"] = report["columns"] = "EXCLUDED"
    if status in ("OPTIMAL", "FEASIBLE"):
        report["masks"] = [sum(solver.value(bit) << j for j, bit in enumerate(word)) for word in choices]
        args.output.with_suffix(".candidate.json").write_text(json.dumps(report) + "\n", encoding="utf-8")
        report.update(verify(report))
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
