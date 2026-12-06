"""Solve the exact F19 x F27 correlation equations with quadratic inner fibres."""

import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

from build_controls import F2, F4, check_matrix, gos_array, inflate, paley_skew_prime, prescribed_corner, read_math74_matrix
from reduction import prime_power
from replay_small_exact import fetch
from replay_weight_three import checked_core
from search_2876 import group_tables, square_f27

OUTER = 19
INNER = 27
MODULUS = 512

# a,b,c refer respectively to zero, nonzero squares, and nonsquares.
SIGNS = list(product((1, -1), repeat=3))
TYPES = [((b + c) // 2, (b - c) // 2, a - (b + c) // 2) for a, b, c in SIGNS]


def correlation_terms(left, right):
    u, v, d = TYPES[left]
    s, w, e = TYPES[right]
    return INNER * u * s + u * e + d * s - v * w, d * e + INNER * v * w, d * w - v * e


def congruence(model, expr, residue, bound, name, modulus=MODULUS):
    residue %= modulus
    lo = (-bound - residue + modulus - 1) // modulus
    hi = (bound - residue) // modulus
    quotient = model.new_int_var(lo, hi, name)
    model.add(expr == residue + modulus * quotient)
    return quotient


def model_for(order, symmetry, uniform_word, sector=None):
    model = cp_model.CpModel()
    positions = [min(x, OUTER - x) if symmetry == "reflection" else x for x in range(OUTER)]
    parts = max(positions) + 1
    ranks = 4
    seed_order = order - ranks * (OUTER * INNER - 1)
    target = ranks - seed_order
    multiplicities = Counter(positions)
    words = []
    sums = []
    squared_row_sums = []
    diagonal_terms = []
    norm_sums = []
    pair_tables = []
    for word in range(ranks):
        types = [model.new_int_var(0, 7, f"fibre_{word}_{i}") for i in range(parts)]
        words.append(types)
        xs, ds, vs, row_sums = [], [], [], []
        for i, t in enumerate(types):
            x = model.new_int_var(-1, INNER, f"inner_{word}_{i}")
            d = model.new_int_var(-2, 2, f"d_{word}_{i}")
            v = model.new_int_var(-1, 1, f"v_{word}_{i}")
            r = model.new_int_var(-INNER, INNER, f"sum_{word}_{i}")
            table = [(j, correlation_terms(j, j)[0], dj, vj, INNER * uj + dj)
                     for j, (uj, vj, dj) in enumerate(TYPES)]
            model.add_allowed_assignments([t, x, d, v, r], table)
            many = multiplicities[i]
            xs.append(x * many)
            ds.append(d * many)
            vs.append(v * many)
            row_sums.append(r * many)
        quotient = model.new_int_var(-2, 2, f"row_sum_quotient_{word}")
        model.add(sum(row_sums) == 1 + 256 * quotient)
        sums.append(quotient)
        row_square = model.new_int_var(1, (OUTER * INNER) ** 2, f"row_square_{word}")
        model.add_allowed_assignments([quotient, row_square], [(k, (1 + 256*k)**2) for k in range(-2, 3)])
        squared_row_sums.append(row_square)
        diagonal_terms += xs
        d = model.new_int_var(-2 * OUTER, 2 * OUTER, f"d_total_{word}")
        v = model.new_int_var(-OUTER, OUTER, f"v_total_{word}")
        dd = model.new_int_var(0, (2 * OUTER) ** 2, f"d_square_{word}")
        vv = model.new_int_var(0, OUTER**2, f"v_square_{word}")
        model.add(d == sum(ds))
        model.add(v == sum(vs))
        model.add_multiplication_equality(dd, [d, d])
        model.add_multiplication_equality(vv, [v, v])
        norm_sums.append(dd + INNER * vv)
        correlations = {}
        table = [(i, j, *correlation_terms(i, j)) for i in range(8) for j in range(8)]
        same_table = [(i, *correlation_terms(i, i)) for i in range(8)]
        for i in range(parts):
            for j in range(i, parts):
                name = f"{word}_{i}_{j}"
                x = model.new_int_var(-INNER, INNER, f"x_{name}")
                y = model.new_int_var(-2, 2, f"y_{name}")
                k = model.new_int_var(-(INNER + 1), INNER + 1, f"k_{name}")
                if i == j:
                    model.add_allowed_assignments([types[i], x, k, y], same_table)
                else:
                    model.add_allowed_assignments([types[i], types[j], x, k, y], table)
                correlations[i, j] = (x, k, y)
        pair_tables.append(correlations)
    if uniform_word:
        for variable in words[0]:
            model.add(variable == 0)
    for a, b in zip(words, words[1:]):
        model.add(a[0] <= b[0])
    model.add(sum(sums) == 2 * model.new_int_var(-ranks, ranks, "sum_parity"))
    inner_zero = sum(diagonal_terms)
    delta_zero = ranks * OUTER * INNER - inner_zero
    congruence(model, inner_zero, target, ranks * OUTER * INNER, "inner_diagonal")
    congruence(model, sum(norm_sums), seed_order, ranks * (4 + INNER) * OUTER**2, "outer_norm")
    if sector is not None:
        model.add(delta_zero == seed_order % MODULUS + MODULUS * sector)
    sum_x, sum_k = [inner_zero], [delta_zero]
    for shift in range(1, (OUTER + 1) // 2):
        transitions = Counter((positions[x], positions[(x + shift) % OUTER]) for x in range(OUTER))
        x_terms, k_terms, y_terms = [], [], []
        for pairs in pair_tables:
            for (i, j), many in transitions.items():
                x, k, y = pairs[min(i, j), max(i, j)]
                x_terms.append(many * x)
                k_terms.append(many * k)
                if symmetry == "free" and i != j:
                    y_terms.append((many if i < j else -many) * y)
        x, k = sum(x_terms), sum(k_terms)
        congruence(model, x, target, ranks * OUTER * INNER, f"inner_{shift}")
        congruence(model, k, 0, ranks * OUTER * (INNER + 1), f"outer_{shift}")
        model.add(k <= delta_zero)
        model.add(-k <= delta_zero)
        sum_x.append(2 * x)
        sum_k.append(2 * k)
        if y_terms:
            model.add(sum(y_terms) == 0)
    model.add(sum(norm_sums) == sum(sum_k))
    model.add(sum(squared_row_sums) == INNER * sum(sum_x) + sum(sum_k))
    return model, words, positions, seed_order


def expand(types):
    squares = {square_f27(y) for y in range(1, INNER)}
    class_of = np.array([0] + [1 if y in squares else 2 for y in range(1, INNER)])
    return np.array(SIGNS, dtype=np.int8)[types][:, :, class_of].reshape(len(types), OUTER * INNER)


def verify_solution(types, order, s):
    return verify_words(expand(types), order, s)


def verify_words(words, order, s):
    p = OUTER * INNER
    rank = len(words)
    if rank not in (2,4) or order != s+rank*(p-1):
        raise ValueError("unexpected inflation dimensions")
    plus, inversion = group_tables((OUTER, 3, 3, 3))
    correlations = (words[:, None, :] * words[:, plus]).sum(axis=(0, 2))
    sums = words.sum(axis=1)
    if (correlations[0] != rank*p or np.any((correlations[1:] - (rank-s)) % MODULUS)
            or np.any(sums % 256 != 1) or int(np.count_nonzero(sums % 512 == 257)) % 2):
        raise ValueError("original sign-array verification failed")
    if prime_power(s-1)==(s-1,1):
        seed = paley_skew_prime(s-1)
        source = f"Paley I over GF({s-1})"
    elif s==28:
        core,_ = checked_core(27)
        seed = np.ones((s,s),dtype=np.int8)
        seed[1:,0] = -1
        seed[1:,1:] = core + np.eye(s-1,dtype=np.int8)
        source = "Paley I over GF(27)"
    else:
        directory = Path("data/sources/math74")
        directory.mkdir(parents=True,exist_ok=True)
        image,source = fetch(s,directory)
        seed,_ = read_math74_matrix(image,s)
    gram = check_matrix(seed)
    if any(gram[k]["gcd"] for k in ("rows","columns")):
        raise ValueError("the input seed failed its exact Gram check")
    seed, corner = prescribed_corner(seed,F2 if rank==2 else F4)
    patch = gos_array(words, plus[inversion], inversion)
    report = check_matrix(inflate(seed, patch, p, rank))
    if report["order"] != order or not report["rows"]["mod512"] or not report["columns"]["mod512"]:
        raise ValueError("full two-sided matrix verification failed")
    return {"row_sums":sums.tolist(),"seed_corner":corner,"seed_source":source,"full_matrix":report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(2876, 2956), default=2876)
    parser.add_argument("--symmetry", choices=("reflection", "free"), default="reflection")
    parser.add_argument("--uniform-word", action="store_true")
    parser.add_argument("--sector", type=int, choices=range(4), help="Fix the size of the zero-shift outer norm")
    parser.add_argument("--seconds", type=float, required=True)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.seconds <= 0 or args.workers <= 0:
        parser.error("seconds and workers must be positive")
    model, words, positions, seed = model_for(args.order, args.symmetry, args.uniform_word, args.sector)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.num_search_workers = args.workers
    solver.parameters.random_seed = 2876
    status = solver.solve(model)
    result = {
        "order": args.order, "seed_order": seed, "group": [19, 3, 3, 3],
        "rank": 4, "inner_fibres": "zero, quadratic residues, quadratic nonresidues",
        "outer_symmetry": args.symmetry, "one_uniform_word": args.uniform_word,
        "outer_norm_sector": args.sector,
        "status": solver.status_name(status), "elapsed_seconds": solver.wall_time,
        "branches": solver.num_branches, "conflicts": solver.num_conflicts,
        "seconds_limit": args.seconds, "workers": args.workers,
    }
    if status in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        types = np.array([[solver.value(word[i]) for i in positions] for word in words])
        result["fibre_types"] = types.tolist()
        result.update(verify_solution(types, args.order, seed))
    elif status == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({k: v for k, v in result.items() if k not in ("fibre_types", "full_matrix")}))


if __name__ == "__main__":
    main()
