"""Search the four-row-and-column bordered Goethals–Seidel array modulo 512."""

import argparse
import json
from math import gcd, prod
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, gos_array
from replay_conference_factors import product_labels
from search_2876 import group_tables, words_for
from search_split_fibre import watch


MODULUS = 512
SUMS = (2, 0, 0, 0)
BORDER = 2 * np.eye(4, dtype=np.int8) - np.ones((4, 4), dtype=np.int8)
E = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, -1, -1, 1], [1, 1, -1, -1]], dtype=np.int8)
F = np.array([[1, 1, 1, 1], [-1, 1, 1, -1], [-1, -1, 1, 1], [-1, 1, -1, 1]], dtype=np.int8)


def partition(cyclic, fields, indices, split, cyclic_units, binary_blocks=()):
    group, labels = product_labels(fields, indices)
    if split:
        q = fields[-1]
        if group[-1] != q or len(set(split)) != len(split) or any(not 0 < x < q for x in split):
            raise ValueError("split points must be distinct nonzero elements of the last prime field")
        part = labels.reshape(-1, q).copy()
        next_label = int(labels.max()) + 1
        for row in part:
            for x in split:
                row[x] = next_label
                next_label += 1
        labels = np.unique(part, return_inverse=True)[1].ravel()
    outer_group = (cyclic,)
    outer = np.arange(cyclic)
    if binary_blocks:
        if cyclic_units or any(b < 1 for b in binary_blocks) or cyclic != 1 << sum(binary_blocks):
            raise ValueError("binary coordinate blocks must match the outer group order")
        outer_group = (2,) * sum(binary_blocks)
        coords = np.indices(outer_group, dtype=np.int16).reshape(len(outer_group), cyclic)
        outer = np.zeros(cyclic, dtype=np.int64)
        first = 0
        for width in binary_blocks:
            outer = (width + 1) * outer + coords[first:first+width].sum(axis=0)
            first += width
    elif cyclic_units:
        outer = np.unique([cyclic // gcd(x, cyclic) for x in outer], return_inverse=True)[1]
    labels = ((int(labels.max()) + 1) * outer[:, None] + labels[None, :]).ravel()
    return (*outer_group, *group), labels


def specifications(receipt):
    info = receipt["orbits"]
    group, labels = partition(info["cyclic"], info["fields"], info["indices"], info["split"],
                              info["cyclic_units"], info.get("binary_blocks", ()))
    m = len(labels)
    if list(group) != receipt["group"] or m % 2 or receipt["order"] != 4 * (m + 1):
        raise ValueError("the group does not have the required bordered order")
    return labels


def terms_by_shift(labels, plus):
    """Return distinct integer quadratic forms for the nonzero shifts."""
    width = int(labels.max()) + 1
    forms = {}
    for s, points in enumerate(plus[1:], start=1):
        forms.setdefault(shift_quadratic(labels, points, width), s)
    return forms


def shift_quadratic(labels, points, width):
    shifted = labels[points]
    pair = np.minimum(labels, shifted) * width + np.maximum(labels, shifted)
    codes, counts = np.unique(pair, return_counts=True)
    return tuple((int(code // width), int(code % width), int(count))
                 for code, count in zip(codes, counts, strict=True))


def support_model(labels, plus):
    model = cp_model.CpModel()
    sizes = np.bincount(labels).tolist()
    m, width = len(labels), len(sizes)
    choices = [[model.new_bool_var(f"word_{w}_{j}") for j in range(width)] for w in range(4)]
    totals = []
    for i, (word, line_sum) in enumerate(zip(choices, SUMS, strict=True)):
        residue = ((m - line_sum) // 2) % (MODULUS // 2)
        total = model.new_int_var(residue, m, f"population_{i}")
        model.add(total == cp_model.LinearExpr.weighted_sum(word, sizes))
        model.add(total == residue + (MODULUS // 2) *
                  model.new_int_var(0, (m - residue) // (MODULUS // 2), f"population_step_{i}"))
        if i:
            model.add(word[int(labels[0])] == 0)
        totals.append(total)
    for first, second in zip(totals[1:], totals[2:]):
        model.add(first <= second)

    forms = terms_by_shift(labels, plus)
    pairs = sorted({(j, k) for form in forms for j, k, _ in form if j != k})
    products = []
    for i, word in enumerate(choices):
        values = {(j, j): bit for j, bit in enumerate(word)}
        for j, k in pairs:
            pair = model.new_bool_var(f"word_{i}_pair_{j}_{k}")
            model.add_multiplication_equality(pair, [word[j], word[k]])
            values[j, k] = pair
        products.append(values)

    target = (m - 2) % (MODULUS // 4)
    for form, s in forms.items():
        variables = [values[j, k] for values in products for j, k, _ in form]
        coefficients = [number for _, _, number in form] * len(products)
        step = model.new_int_var(0, (4 * m - target) // (MODULUS // 4), f"overlap_step_{s}")
        model.add(cp_model.LinearExpr.weighted_sum(variables, coefficients) == target + (MODULUS // 4) * step)
    return model, choices, len(forms), target


def verify(receipt):
    labels = specifications(receipt)
    group, masks = tuple(receipt["group"]), receipt["masks"]
    if len(masks) != 4 or any(not 0 <= mask < (1 << (int(labels.max()) + 1)) for mask in masks):
        raise ValueError("invalid bordered word masks")
    plus, inverse = group_tables(group)
    words = words_for(masks, labels).astype(np.int8)
    m = len(labels)
    totals = words.sum(axis=1)
    if tuple(totals % MODULUS) != SUMS:
        raise ValueError("the words fail the bordered line sums")
    for side in (plus, plus[inverse]):
        for start in range(1, m, 128):
            overlaps = np.einsum("ksx,kx->s", words[:, side[start:start + 128]], words, dtype=np.int64)
            if np.any((overlaps + 4) % MODULUS):
                raise ValueError("a bordered word Gram fails at a nonzero shift")
    ones = np.ones((1, m), dtype=np.int8)
    matrix = np.block([[BORDER, np.kron(E, ones)],
                       [np.kron(F, ones.T), gos_array(words, plus[inverse], inverse)]])
    full = check_matrix(matrix)
    if full["order"] != receipt["order"] or not all(full[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("the assembled bordered matrix fails a full Gram check")
    return {"word_sums": totals.tolist(), "full_matrix": full}


def search(args):
    group, labels = partition(args.cyclic, args.fields, args.indices, args.split, args.cyclic_units,
                              args.binary_outer_blocks)
    if prod(group) % 2 or args.order != 4 * (prod(group) + 1):
        raise ValueError("wrong order for the supplied group")
    plus, _ = group_tables(group)
    model, choices, forms, target = support_model(labels, plus)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    finished = Event()
    if args.stop_file.exists():
        status, elapsed, conflicts = "UNKNOWN", 0, 0
    else:
        Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
        try:
            outcome = solver.solve(model)
        finally:
            finished.set()
        if outcome == cp_model.MODEL_INVALID:
            raise ValueError(model.validate())
        status, elapsed, conflicts = solver.status_name(outcome), solver.wall_time, solver.num_conflicts
    receipt = {"order": args.order, "group": list(group), "modulus": MODULUS, "border": 4,
               "orbits": {"cyclic": args.cyclic, "fields": args.fields, "indices": args.indices,
                          "split": args.split, "cyclic_units": args.cyclic_units,
                          "binary_blocks": args.binary_outer_blocks},
               "orbit_count": int(labels.max()) + 1, "distinct_nonzero_shift_forms": forms,
               "line_sums_mod512": list(SUMS), "nonzero_overlap_mod128": target,
               "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": 1,
               "status": status, "elapsed_seconds": elapsed, "conflicts": conflicts}
    if status == "INFEASIBLE":
        receipt["rows"] = receipt["columns"] = "EXCLUDED"
    if status in ("FEASIBLE", "OPTIMAL"):
        receipt["masks"] = [sum(solver.value(bit) << j for j, bit in enumerate(word)) for word in choices]
        args.output.with_suffix(".candidate.json").write_text(json.dumps(receipt) + "\n", encoding="utf-8")
        receipt.update(verify(receipt))
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int)
    parser.add_argument("--cyclic", type=int)
    parser.add_argument("--fields", type=int, nargs="+", default=[])
    parser.add_argument("--indices", type=int, nargs="+", default=[])
    parser.add_argument("--split", type=int, nargs="+", default=[])
    parser.add_argument("--cyclic-units", action="store_true")
    parser.add_argument("--binary-outer-blocks", nargs="+", type=int, default=[])
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        receipt = json.loads(args.replay.read_bytes())
        recovered = verify(receipt)
        if any(receipt[key] != value for key, value in recovered.items()):
            raise ValueError("the stored bordered witness differs from its replay")
        print(json.dumps(recovered))
        return
    if (None in (args.order, args.cyclic, args.seconds, args.random_seed, args.stop_file, args.output)
            or args.cyclic < 2 or args.seconds <= 0 or len(args.fields) != len(args.indices)):
        parser.error("supply a group, time limit, seed and receipt paths")
    receipt = search(args)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
