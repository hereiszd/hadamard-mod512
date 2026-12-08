"""Test integer positive-semidefinite projections of rank-eight correlation vectors."""

import argparse
from fractions import Fraction
import json
from math import ceil, floor
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from search_2876 import coset_labels
from search_octonion_257 import P, profiles
from search_split_fibre import watch


def positive_definite(matrix):
    """Check signs of leading minors by fraction-free elimination."""
    a = matrix.tolist()
    previous = 1
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                entry, remainder = divmod(pivot * a[i][j] - a[i][k] * a[k][j], previous)
                if remainder:
                    raise ValueError("nonintegral Bareiss elimination entry")
                a[i][j] = entry
        previous = pivot
    return True


def overlap_interval(labels, index):
    sizes = np.bincount(labels)
    width = index + 1
    shifted = labels[(np.arange(P) + 1) % P]
    paired = np.bincount(width * labels + shifted, minlength=width**2).reshape(width, width)
    quadratic = paired + paired.T
    normalized = quadratic / np.sqrt(sizes[:, None] * sizes[None, :])
    # Round outward from numerical candidates, then certify with integer minors.
    values = np.linalg.eigvalsh(normalized)
    denominator = 256
    low = floor(denominator * values[0]) - 1
    high = ceil(denominator * values[-2]) + 1
    basis = np.vstack((-sizes[1:], np.eye(index, dtype=np.int64))).astype(object)
    centred = basis.T @ quadratic @ basis
    norm = basis.T @ np.diag(sizes) @ basis
    if (sizes[0] != 1 or not positive_definite(denominator * centred - low * norm)
            or not positive_definite(high * norm - denominator * centred)):
        raise ValueError("the overlap interval did not certify")
    mean = Fraction(128**2, P)
    variance = 128 - mean
    return (mean + low * variance / (2 * denominator),
            mean + high * variance / (2 * denominator), [low, high, denominator])


def projection(index, balanced, target, aggregate_only=False):
    labels = coset_labels(P, 3, index)
    orbit_size = (P - 1) // index
    lo, hi, rational = overlap_interval(labels, index)
    min_overlap = ceil(balanced * lo) if aggregate_only else balanced * ceil(lo)
    max_overlap = floor(balanced * hi) if aggregate_only else balanced * floor(hi)
    # If the shortest nonzero Hamming distance were below the gap of 256,
    # the minimizing shifts plus zero would form a nontrivial subgroup.
    max_overlap = min(max_overlap, balanced * 128 - 128)
    low = ceil(Fraction(min_overlap - target, 128))
    high = floor(Fraction(max_overlap - target, 128))
    data = {"word_overlap_interval": [ceil(lo), floor(hi)], "rational_eigenvalue_bounds": rational,
            "combined_overlap_interval": [target + 128 * low, target + 128 * high]}
    if aggregate_only:
        data.update(aggregate_invariance_only=True,
                    rational_average_intervals=[[f.numerator, f.denominator] for f in (lo,hi)])
    if low > high:
        return None, data
    model = cp_model.CpModel()
    steps = [model.new_int_var(low, high, f"shift_{i}") for i in range(index)]
    overlap = [target + 128 * step for step in steps]
    model.add(128 * sum(steps) + index * target == balanced * 128 * 127 // orbit_size)

    points = np.arange(P, dtype=np.int64)
    reps = [int(np.flatnonzero(labels == i)[0]) for i in range(1, index + 1)]
    plus = (points[:, None] + points[None, :]) % P
    for frequency in reps:
        z = np.zeros(P, dtype=np.int64)
        half = points[1:(P + 1) // 2]
        z[half] = np.rint(1000 * np.sin(2 * np.pi * frequency * half / P)).astype(np.int64)
        z[-half] = -z[half]
        products = z[plus] @ z
        coefficients = [int(products[labels == i].sum()) for i in range(1, index + 1)]
        model.add(sum(c * value for c, value in zip(coefficients, overlap, strict=True))
                  >= -balanced * 128 * int(z @ z))

    triangles = set()
    use_triangle = target + 128 * (2 * high - low) > balanced * 128
    use_perimeter = 3 * (target + 128 * low) < balanced * 127
    if use_triangle or use_perimeter:
        for u in reps:
            for v in points[1:]:
                w = (u + v) % P
                if w:
                    i, j = sorted((int(labels[u]) - 1, int(labels[v]) - 1))
                    k = int(labels[w]) - 1
                    triangles.add((i, j, k))
        for i, j, k in sorted(triangles):
            if use_triangle:
                model.add(overlap[i] + overlap[j] - overlap[k] <= balanced * 128)
            if use_perimeter:
                model.add(overlap[i] + overlap[j] + overlap[k] >= balanced * 127)
    data.update(integer_test_vectors=len(reps), triangle_inequalities=len(triangles) if use_triangle else 0,
                triangle_perimeter_inequalities=len(triangles) if use_perimeter else 0,
                prime_gap_upper_bound=balanced * 128 - 128)
    return model, data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--index", type=int, choices=(16, 32, 64), required=True)
    parser.add_argument("--balanced", type=int, choices=(4, 6), required=True)
    parser.add_argument("--full", type=int, required=True)
    parser.add_argument("--seconds", type=float, default=90)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--stop-file", type=Path, required=True)
    parser.add_argument("--aggregate-only", action="store_true")
    args = parser.parse_args()
    possible = {(b, f): r for b, f, r in profiles(args.order, args.index)}
    target = possible.get((args.balanced, args.full))
    if target is None:
        parser.error("select a surviving support profile")
    model, data = projection(args.index, args.balanced, target, args.aggregate_only)
    solver = cp_model.CpSolver()
    elapsed = 0
    if args.stop_file.exists():
        status = "UNKNOWN"
    elif model is None:
        status = "EXCLUDED"
    else:
        solver.parameters.max_time_in_seconds = args.seconds
        solver.parameters.num_workers = 1
        solver.parameters.random_seed = 20261208
        done = Event()
        Thread(target=watch, args=(args.stop_file, solver, done), daemon=True).start()
        try:
            outcome = solver.solve(model)
        finally:
            done.set()
        if outcome == cp_model.MODEL_INVALID:
            raise ValueError(model.validate())
        status = {cp_model.INFEASIBLE: "EXCLUDED", cp_model.OPTIMAL: "UNDECIDED_BY_PROJECTION",
                  cp_model.FEASIBLE: "UNDECIDED_BY_PROJECTION", cp_model.UNKNOWN: "UNKNOWN"}[outcome]
        elapsed = solver.wall_time
    row = {"order": args.order, "modulus": 512, "group": [P], "p": P, "index": args.index,
           "balanced": args.balanced, "full": args.full, "reduced_overlap_mod128": target,
           "seconds_limit": args.seconds, "status": status, "elapsed_seconds": elapsed, **data}
    row["rows"] = row["columns"] = "EXCLUDED" if status == "EXCLUDED" else "UNDECIDED"
    args.output.write_text(json.dumps(row, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(row))


if __name__ == "__main__":
    main()
