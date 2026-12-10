"""Search for periodic T-matrices modulo 128 and replay their sign products."""

import argparse
import json
from itertools import permutations
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, gos_array
from check_t_orbit_norm import T_MODULUS, least_edit_bound, line_norm_modulus
from reduction import prime_power
from replay_conference_factors import class_counts, field_labels
from search_2876 import group_tables
from search_split_fibre import watch


ALPHABET = np.array([np.eye(4, dtype=np.int8)[i//2] * (1 if i % 2 == 0 else -1)
                     for i in range(8)])


def profiles(index, size):
    """Line-sum profiles after fixing the origin to positive colour zero."""
    if index % 2:
        return []
    result = []
    for first in range(-index, index+1):
        available = index - abs(first)
        for a in range(available//3 + 1):
            for b in range(a, (available-a)//2 + 1):
                lower = b + ((available-a-b-b) % 2)
                for c in range(lower, available-a-b+1, 2):
                    if (size*(first**2+a*a+b*b+c*c)+2*first-index) % (2*T_MODULUS) == 0:
                        result.append((first, a, b, c))
    return result


def split_labels(p, index, points):
    group, labels = field_labels(p, index)
    if group != (p,) or len(set(points)) != len(points) or any(not 0 < point < p for point in points):
        raise ValueError("split points must be distinct and nonzero")
    if not points:
        return labels
    labels = labels.copy()
    labels[list(points)] = np.arange(index+1, index+1+len(points))
    return np.unique(labels, return_inverse=True)[1]


def split_counts(labels):
    width = int(labels.max()) + 1
    points = np.arange(len(labels))
    fixed = width * labels.astype(np.int64)
    return np.array([np.bincount(fixed + labels[(points+shift) % len(labels)], minlength=width**2)
                     .reshape(width, width) for shift in points])


def add_line_constraints(model, entries, line_profiles, sizes, norm_modulus):
    width = len(entries) + 1
    if sizes is not None:
        p = int(sum(sizes))
        squares = []
        for colour in range(4):
            total = model.new_int_var(-p, p, f"line_sum_{colour}")
            terms = [terms[colour] for terms in entries]
            model.add(total == int(colour == 0) + cp_model.LinearExpr.weighted_sum(terms, sizes[1:]))
            square = model.new_int_var(0, p*p, f"line_square_{colour}")
            model.add_multiplication_equality(square, [total, total])
            squares.append(square)
        modulus = norm_modulus
        residue = p % modulus
        step = model.new_int_var(0, (p*p-residue)//modulus, "line_norm_step")
        model.add(sum(squares) == residue + modulus*step)
        return
    totals = [model.new_int_var(1-width, width-1, f"line_sum_{i}") for i in range(4)]
    for colour, total in enumerate(totals):
        model.add(total == sum(terms[colour] for terms in entries))
    absolute = [model.new_int_var(0, width-1, f"absolute_{i}") for i in range(1, 4)]
    for magnitude, total in zip(absolute, totals[1:], strict=True):
        model.add_abs_equality(magnitude, total)
    table = sorted({(v, *perm) for v, *profile in line_profiles for perm in permutations(profile)})
    model.add_allowed_assignments([totals[0], *absolute], table)


def build_model(counts, line_profiles, sizes=None, shift_classes=None, norm_modulus=2*T_MODULUS):
    model = cp_model.CpModel()
    width = counts.shape[1]
    symbols = [model.new_int_var(0, 7, f"symbol_{i}") for i in range(width)]
    model.add(symbols[0] == 0)
    seen = [model.new_int_var(0, 3, f"last_colour_{i}") for i in range(width)]
    model.add(seen[0] == 0)
    transitions = [(old, symbol, max(old, symbol//2)) for old in range(4) for symbol in range(8)
                   if symbol//2 <= old or symbol//2 == old+1 and symbol % 2 == 0]
    entries = []
    for i in range(1, width):
        model.add_allowed_assignments([seen[i-1], symbols[i], seen[i]], transitions)
        terms = [model.new_int_var(-1, 1, f"entry_{i}_{colour}") for colour in range(4)]
        model.add_allowed_assignments([symbols[i], *terms], [(i, *row.tolist()) for i, row in enumerate(ALPHABET)])
        entries.append(terms)
    add_line_constraints(model, entries, line_profiles, sizes, norm_modulus)

    products, steps, processed = {}, {}, set()
    pair_table = [(a, b, int(x @ y)) for a, x in enumerate(ALPHABET) for b, y in enumerate(ALPHABET)]
    for shift, matrix in enumerate(counts[1:], start=1):
        weights = np.triu(matrix + matrix.T, k=1)
        diagonal = int(np.trace(matrix))
        phase = shift if shift_classes is None else int(shift_classes[shift])
        key = (None if shift_classes is None else phase), diagonal, weights.tobytes()
        if key in processed:
            continue
        processed.add(key)
        pairs = list(zip(*np.nonzero(weights), strict=True))
        for i, j in pairs:
            if (i, j) not in products:
                value = model.new_int_var(-1, 1, f"dot_{i}_{j}")
                model.add_allowed_assignments([symbols[i], symbols[j], value], pair_table)
                products[i, j] = value
        coefficients = [int(weights[i, j]) for i, j in pairs]
        limit = sum(coefficients)
        minimum_step = (diagonal-limit+T_MODULUS-1)//T_MODULUS
        maximum_step = (diagonal+limit)//T_MODULUS
        if minimum_step > maximum_step:
            model.add_bool_or([])
            return model, symbols, len(processed)
        if phase not in steps:
            steps[phase] = model.new_int_var(minimum_step, maximum_step, f"correlation_step_{phase}")
        model.add(diagonal + cp_model.LinearExpr.weighted_sum([products[pair] for pair in pairs], coefficients)
                  == T_MODULUS * steps[phase])
    return model, symbols, len(processed)


def sign_product(words, williamson):
    if williamson == 1:
        base = np.ones((4, 1), dtype=np.int8)
    elif williamson == 3:
        base = np.array([[1, 1, 1], [1, -1, -1], [1, -1, -1], [1, -1, -1]], dtype=np.int8)
    else:
        raise ValueError("this verifier supplies Williamson words of orders one and three")
    a, b, c, d = base
    small = np.array([[a, b, c, d], [-b, a, d, -c], [-c, -d, a, b], [-d, c, -b, a]])
    return np.einsum("ik,ijh->jkh", words, small, dtype=np.int8).reshape(4, -1)


def replay(receipt):
    p, index, w = (receipt[key] for key in ("t_prime", "index", "williamson_order"))
    labels = split_labels(p, index, receipt.get("split", ()))
    if receipt["group"] != [p, w] or receipt["order"] != 4*p*w:
        raise ValueError("the T-matrix product has inconsistent dimensions")
    assignment = np.asarray(receipt["symbols"])
    if len(assignment) != int(labels.max()) + 1 or np.any((assignment < 0) | (assignment >= len(ALPHABET))):
        raise ValueError("an orbit is assigned an invalid signed colour")
    words = ALPHABET[assignment[labels]].T
    return replay_words(words, p, w)


def replay_words(words, p, w):
    if words.shape != (4, p) or not np.all(np.abs(words).sum(axis=0) == 1):
        raise ValueError("the T words must assign one signed unit vector to each point")
    t_shifts = np.arange(p)
    for sign in (1, -1):
        points = (t_shifts[None, :] + sign*t_shifts[:, None]) % p
        dots = np.einsum("ksx,kx->s", words[:, points], words, dtype=np.int64)
        if dots[0] != p or np.any(dots[1:] % T_MODULUS):
            raise ValueError("the T-matrix Gram fails one of the tested directions")

    binary = sign_product(words, w)
    plus, inverse = group_tables((p, w))
    for side, selectors in (("rows", plus), ("columns", plus[inverse])):
        for start in range(1, p*w, 128):
            dots = np.einsum("ksx,kx->s", binary[:, selectors[start:start+128]], binary, dtype=np.int64)
            if np.any(dots % 512):
                raise ValueError(f"the sign product's {side} Gram fails at a shift")
    full = check_matrix(gos_array(binary, plus[inverse], inverse))
    if full["order"] != 4*p*w or not all(full[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("the assembled sign matrix fails the full Gram check")
    return {"t_line_sums": words.sum(axis=1).tolist(), "full_matrix": full}


def search(args):
    p, index, w = args.prime, args.index, args.williamson
    if prime_power(p) != (p, 1) or (p-1) % index or args.order != 4*p*w:
        raise ValueError("inconsistent prime, index or target order")
    size = (p-1)//index
    split = getattr(args, "split", ())
    line_profiles = None if split else profiles(index, size)
    report = {"order": args.order, "group": [p, w], "modulus": 512, "t_prime": p,
              "t_modulus": T_MODULUS, "index": index, "williamson_order": w,
              "orbit_size": size,
              "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": 1}
    shift_classes = None
    norm_modulus = 2 * T_MODULUS
    if split:
        labels = split_labels(p, index, split)
        sizes = np.bincount(labels).tolist()
        report.update(split=list(split), orbit_sizes=sizes)
        if 8 * len(split) < T_MODULUS:
            # Refined correlations must be equal on each old shift orbit.
            norm_modulus = line_norm_modulus(size)
            edits, residuals, _ = least_edit_bound(index, size, len(split))
            report.update(line_norm_modulus=norm_modulus, norm_residuals_checked=residuals)
            if edits is None:
                return {**report, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
                        "reason": "refined_orbit_line_norm", "elapsed_seconds": 0}
            coarse = split_labels(p, index, ())
            shift_classes = np.minimum(coarse, coarse[-np.arange(p)])
        counts = split_counts(labels)
    else:
        sizes = None
        report["line_sum_profiles"] = len(line_profiles)
        if not line_profiles:
            return {**report, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
                    "reason": "orbit_sum_congruence", "elapsed_seconds": 0}
        counts, _, _ = class_counts(p, index)
    model, symbols, forms = build_model(counts, line_profiles, sizes, shift_classes, norm_modulus)
    report["distinct_nonzero_shift_forms"] = forms
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    if args.stop_file.exists():
        return {**report, "status": "UNKNOWN", "elapsed_seconds": 0}
    finished = Event()
    Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
    try:
        outcome = solver.solve(model)
    finally:
        finished.set()
    if outcome == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    report.update(status=solver.status_name(outcome), elapsed_seconds=solver.wall_time, conflicts=solver.num_conflicts)
    if outcome == cp_model.INFEASIBLE:
        report.update(rows="EXCLUDED", columns="EXCLUDED")
    if outcome in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        report["symbols"] = [solver.value(symbol) for symbol in symbols]
        args.output.with_suffix(".candidate.json").write_text(json.dumps(report) + "\n", encoding="utf-8")
        report.update(replay(report))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int)
    parser.add_argument("--prime", type=int)
    parser.add_argument("--index", type=int)
    parser.add_argument("--williamson", type=int, choices=(1, 3), default=1)
    parser.add_argument("--split", type=int, nargs="+", default=())
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        stored = json.loads(args.replay.read_bytes())
        recovered = replay(stored)
        if any(stored[key] != value for key, value in recovered.items()):
            raise ValueError("the T-matrix witness does not reproduce")
        print(json.dumps(recovered))
        return
    if (None in (args.order, args.prime, args.index, args.seconds, args.stop_file, args.output)
            or args.index < 1 or args.seconds <= 0):
        parser.error("supply an order, prime, index, time budget and receipt paths")
    report = search(args)
    pending = args.output.with_suffix(".tmp")
    pending.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    pending.replace(args.output)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
