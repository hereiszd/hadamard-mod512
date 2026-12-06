"""Search low-rank patches with one distinguished point per inner fibre."""

import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from fibre_correlations import SIGNS_SPLIT, TYPES, UNSPLIT, terms as fibre_terms
from search_2876 import group_tables, square_f27
from search_fibre_2876 import INNER, MODULUS, OUTER, SIGNS, congruence, verify_words


POINT = 1
RANK = 4


def terms(left, right, inner=INNER):
    return fibre_terms(left,right,inner)


def inner_data():
    plus, inverse = group_tables((3, 3, 3))
    squares = {square_f27(y) for y in range(1, INNER)}
    chi = np.array([0] + [1 if y in squares else -1 for y in range(1, INNER)])
    if chi[POINT] != 1:
        raise ValueError("the distinguished point must be a square")
    negative = int(inverse[POINT])
    v = np.arange(INNER)
    characters = np.column_stack((chi, chi[plus[v, POINT]], chi[plus[v, negative]]))
    generic = [i for i in range(INNER) if i not in (0, POINT, negative)]
    if set(map(tuple, characters[generic])) != set(product((1, -1), repeat=3)):
        raise ValueError("the three characters do not realize all eight sign patterns")
    classes = np.array([0] + [1 if y in squares else 2 for y in range(1, INNER)])
    classes[POINT] = 3
    fibres = np.array(SIGNS_SPLIT, dtype=np.int8)[:, classes]
    features = np.column_stack((
        np.ones(INNER), v == 0, characters, v == POINT, v == negative,
    )).astype(np.int16)
    for i, j in product(range(16), repeat=2):
        explicit = (fibres[i] * fibres[j, plus]).sum(axis=1)
        if not np.array_equal(explicit, features @ terms(i, j)):
            raise ValueError("the correlation decomposition failed")
    return fibres


def add_square(model, terms, bound, name):
    total = model.new_int_var(-bound, bound, f"{name}_total")
    square = model.new_int_var(0, bound**2, f"{name}_square")
    model.add(total == sum(terms))
    model.add_multiplication_equality(square, [total, total])
    return square


def build_model(order, symmetry, split_words, sector, rank=RANK):
    model = cp_model.CpModel()
    positions = [min(x, OUTER - x) if symmetry == "reflection" else x for x in range(OUTER)]
    multiplicities = Counter(positions)
    parts = len(multiplicities)
    seed = order - rank*(OUTER*INNER - 1)
    target = rank - seed
    words, tables, sums, row_squares, norm_sums = [], [], [], [], []
    profiles = [
        (i, INNER*u+d+e, u, v, d, e) for i, (u, v, d, e) in enumerate(TYPES)
    ]
    bounds = [INNER, INNER+5, 2, 2, 2, 4, 4]
    for w in range(rank):
        domain = list(range(16)) if w < split_words else UNSPLIT
        t = [model.new_int_var_from_domain(cp_model.Domain.from_values(domain), f"f_{w}_{i}")
             for i in range(parts)]
        if symmetry == "free":
            model.add_min_equality(t[0], t)
        words.append(t)
        s_terms, vs, ds, es = [], [], [], []
        for i, var in enumerate(t):
            r = model.new_int_var(-INNER, INNER, f"fibre_sum_{w}_{i}")
            u = model.new_int_var(-1, 1, f"u_{w}_{i}")
            v = model.new_int_var(-1, 1, f"v_{w}_{i}")
            d = model.new_int_var(-2, 2, f"d_{w}_{i}")
            e = model.new_int_var(-2, 2, f"e_{w}_{i}")
            model.add_allowed_assignments([var, r, u, v, d, e], [profiles[j] for j in domain])
            a = multiplicities[i]
            s_terms.append(a*r)
            vs.append(a*v)
            ds.append(a*d)
            es.append(a*e)
        quotient = model.new_int_var(-2, 2, f"q_{w}")
        square = model.new_int_var(1, (OUTER*INNER)**2, f"sum_square_{w}")
        model.add(sum(s_terms) == 1 + 256*quotient)
        model.add_allowed_assignments([quotient, square], [(j, (1+256*j)**2) for j in range(-2, 3)])
        sums.append(quotient)
        row_squares.append(square)
        norm_sums.append(
            INNER*add_square(model, vs, OUTER, f"v_{w}") +
            add_square(model, ds, 2*OUTER, f"d_{w}") +
            add_square(model, es, 2*OUTER, f"e_{w}")
        )
        all_pairs = [(i, j, *terms(i, j)) for i, j in product(domain, repeat=2)]
        self_pairs = [(i, *terms(i, i)) for i in domain]
        pairs = {}
        for i in range(parts):
            for j in range(i, parts):
                variables = [model.new_int_var(-bound, bound, f"c_{w}_{i}_{j}_{k}")
                             for k, bound in enumerate(bounds)]
                if i == j:
                    model.add_allowed_assignments([t[i], *variables], self_pairs)
                else:
                    model.add_allowed_assignments([t[i], t[j], *variables], all_pairs)
                pairs[i, j] = variables
        tables.append(pairs)
    for i in range(rank-1):
        if i+1 != split_words:
            model.add(words[i][0] <= words[i+1][0])
    model.add(sum(sums) == 2*model.new_int_var(-rank, rank, "odd_quotients"))
    norm, x_total, k_total = None, [], []
    for shift in range((OUTER+1)//2):
        transitions = Counter((positions[x], positions[(x+shift) % OUTER]) for x in range(OUTER))
        coefficients = [[] for _ in bounds]
        for pairs in tables:
            for (i, j), count in transitions.items():
                x, k, y, zp, zm, dp, dm = pairs[min(i,j), max(i,j)]
                vector = (x, k, y, zp, zm, dp, dm) if i<=j else (x, k, -y, -zm, -zp, dm, dp)
                for bucket, term in zip(coefficients, vector, strict=True):
                    bucket.append(count*term)
        x, k, y, zp, zm, dp, dm = map(sum, coefficients)
        congruence(model, x, target, rank*OUTER*INNER, f"off_inner_{shift}")
        for expr in (y, zp, zm, dp, dm):
            model.add(expr == 0)
        if shift == 0:
            norm = k
            model.add(x + k == rank*OUTER*INNER)
            if sector is not None:
                model.add(k == seed % MODULUS + MODULUS*sector)
        else:
            congruence(model, k, 0, rank*OUTER*(INNER+5), f"off_outer_{shift}")
            model.add(k <= norm)
            model.add(-k <= norm)
        weight = 1 if shift == 0 else 2
        x_total.append(weight*x)
        k_total.append(weight*k)
    model.add(sum(k_total) == sum(norm_sums))
    model.add(sum(row_squares) == INNER*sum(x_total) + sum(k_total))
    return model, words, positions, seed


def watch(stop_file, solver, finished):
    while not finished.wait(1):
        if stop_file.exists():
            solver.stop_search()
            return


def control(fibres,rank):
    if rank==2:
        order = 1052
        squares = {x*x%OUTER for x in range(1,OUTER)}
        types = [[0]*OUTER,[SIGNS_SPLIT.index((1,1,-1,1))]+
                 [0 if x in squares else 15 for x in range(1,OUTER)]]
    else:
        order = 2620
        ref = json.loads(Path("results/fibre_2620_positive_control.json").read_text(encoding="utf-8"))
        old = ref["fibre_types"]
        types = [[SIGNS_SPLIT.index((*SIGNS[t], SIGNS[t][1])) for t in row] for row in old]
        assert SIGNS[old[-1][0]] == (1, -1, -1)
        types[-1][0] = SIGNS_SPLIT.index((-1, -1, -1, 1))
    for i, line in enumerate(types):
        first = line.index(min(line))
        types[i] = line[first:]+line[:first]
    types.sort(key=lambda line: line[0])
    model, words, positions, seed = build_model(order,"free",rank,0,rank)
    for word, row in zip(words, types, strict=True):
        for p, t in zip(positions, row, strict=True):
            model.add(word[p] == t)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 40
    status = solver.solve(model)
    if status != cp_model.OPTIMAL:
        raise ValueError(f"the displaced-point control failed: {solver.status_name(status)}")
    full = verify_words(fibres[types].reshape(rank,-1),order,seed)
    return {"order":order,"seed_order":seed,"rank":rank,"types":types,"status":"OPTIMAL",**full}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(2876, 2956), default=2876)
    parser.add_argument("--rank",type=int,choices=(2,4),default=RANK)
    parser.add_argument("--symmetry", choices=("free", "reflection"), default="free")
    parser.add_argument("--split-words", choices=(2,4), type=int)
    parser.add_argument("--sector", choices=range(5), type=int)
    parser.add_argument("--seconds", type=float, default=900)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--random-seed", type=int, default=2876)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay",type=Path)
    args = parser.parse_args()
    fibres = inner_data()
    if args.replay:
        saved = json.loads(args.replay.read_bytes())
        rank = len(saved["types"])
        result = verify_words(fibres[saved["types"]].reshape(rank,-1),saved["order"],saved["seed_order"])
        if result["full_matrix"] != saved["full_matrix"]:
            raise ValueError("the replayed matrix differs from the recorded certificate")
        print(json.dumps(result))
        return
    if args.output is None:
        parser.error("--output is required for a search")
    rank = args.rank
    split_words = args.split_words or rank
    if split_words>rank:
        parser.error("--split-words cannot exceed --rank")
    if args.control:
        result = control(fibres,rank)
    else:
        model, words, positions, seed = build_model(args.order,args.symmetry,split_words,args.sector,rank)
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = args.seconds
        solver.parameters.num_search_workers = args.workers
        solver.parameters.random_seed = args.random_seed
        finished = Event()
        if args.stop_file is not None:
            Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
        try:
            status = solver.solve(model)
        finally:
            finished.set()
        if status == cp_model.MODEL_INVALID:
            raise ValueError(model.validate())
        result = {"order": args.order, "seed_order": seed, "rank": rank, "group": [19, 3, 3, 3],
                  "point": POINT, "split_words": split_words, "outer_symmetry": args.symmetry,
                  "outer_norm_sector": args.sector, "seconds_limit": args.seconds,
                  "random_seed": args.random_seed, "workers": args.workers,
                  "status": solver.status_name(status), "elapsed_seconds": solver.wall_time,
                  "branches": solver.num_branches, "conflicts": solver.num_conflicts}
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            types = [[solver.value(row[p]) for p in positions] for row in words]
            result["types"] = types
            result.update(verify_words(fibres[types].reshape(rank,-1),args.order,seed))
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ("types", "full_matrix")}), flush=True)


if __name__ == "__main__":
    main()
