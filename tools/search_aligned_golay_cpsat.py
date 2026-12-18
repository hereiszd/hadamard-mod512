"""Solve aligned Golay base constraints with orbit-constant ternary words."""

import argparse
import json
from math import prod
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from check_aligned_golay_bases import partition, verify_base
from reduction import prime_power
from replay_conference_factors import field_labels
from search_2876 import group_tables
from search_split_fibre import watch


def cyclic_labels(q, index):
    prime, _ = prime_power(q)
    _, residue_classes = field_labels(prime, index)
    labels = np.zeros(q, dtype=int)
    for x in range(1, q):
        unit, valuation = x, 0
        while unit % prime == 0:
            unit //= prime
            valuation += 1
        labels[x] = index * valuation + residue_classes[unit % prime]
    return (q,), labels


def cells(fields, indices, cyclic, anchors):
    if not anchors and not cyclic:
        return partition(fields, indices, (), ())
    dims, labels = (), np.zeros(1, dtype=int)
    for i, (q,index) in enumerate(zip(fields, indices, strict=True)):
        group, inner = cyclic_labels(q, index) if q in cyclic else field_labels(q, index)
        if anchors and i == len(fields)-1:
            if anchors[0] != 0 or len(set(anchors)) != len(anchors) or any(not 0 <= a < q for a in anchors):
                raise ValueError("the distinct anchors must start with zero")
            plus, inverse = group_tables(group)
            anchor_values = inner[plus[inverse[list(anchors)]]].T
            _, inner = np.unique(anchor_values, axis=0, return_inverse=True)
            inner = inner.ravel()
        dims += group
        labels = ((int(inner.max())+1)*labels[:, None] + inner[None, :]).ravel()
    sizes = np.bincount(labels)
    width = len(sizes)
    if labels[0] != 0 or sizes[0] != 1:
        raise ValueError("the group identity must have its own class")
    plus, inverse = group_tables(dims)
    representatives = np.unique(labels, return_index=True)[1]
    negative = labels[inverse[representatives]]
    if not np.array_equal(negative[labels], labels[inverse]):
        raise ValueError("the partition is not preserved by inversion")
    forms = np.array([np.bincount(width*labels + labels[shift], minlength=width**2).reshape(width,width)
                      for shift in plus[1:]])
    return dims, labels, forms, negative, sizes


def search_model(forms, negative, sizes):
    model = cp_model.CpModel()
    width, size = len(sizes), int(sum(sizes))
    u = [[model.new_int_var(-1, 1, f"u{i}_{j}") for j in range(width)] for i in range(4)]
    v = [[model.new_int_var(-1, 1, f"v{i}_{j}") for j in range(width)] for i in range(4)]
    support = [[model.new_bool_var(f"s{i}_{j}") for j in range(width)] for i in range(4)]
    comp = [[model.new_bool_var(f"t{i}_{j}") for j in range(width)] for i in range(4)]
    for i in range(4):
        for j in range(width):
            model.add_abs_equality(support[i][j], u[i][j])
            model.add_abs_equality(comp[i][j], v[i][j])
            model.add(support[i][j] + comp[i][j] == 1)
        model.add(cp_model.LinearExpr.weighted_sum(u[i], sizes) == (i == 2))
    for j, reverse in enumerate(negative):
        model.add(support[0][j] + support[1][j] == (j != 0))
        model.add(support[3][j] == comp[2][reverse])
        if j < reverse:
            model.add(support[0][j] == support[0][reverse])

    squares = []
    for i in range(4):
        line = model.new_int_var(-size, size, f"vsum{i}")
        model.add(line == cp_model.LinearExpr.weighted_sum(v[i], sizes))
        square = model.new_int_var(0, size**2, f"vsquare{i}")
        model.add_multiplication_equality(square, [line, line])
        squares.append(square)
    norm = (2*size+1) % 256
    model.add(sum(squares) == norm + 256*model.new_int_var(0, (4*size**2-norm)//256, "vnorm_multiple"))

    diagonal = np.arange(width)
    forms = forms + forms.transpose(0,2,1)
    forms[:, diagonal, diagonal] //= 2
    left, right = np.triu_indices(width)
    equations = np.unique(forms[:,left,right], axis=0)
    sums_u, sums_v = [], []
    for a,b in zip(left,right,strict=True):
        if a == b:
            sums_u.append(sum(support[i][a] for i in range(4)))
            sums_v.append(sum(comp[i][a] for i in range(4)))
            continue
        terms_u, terms_v = [], []
        for i in range(4):
            x = model.new_int_var(-1, 1, f"uu_{i}_{a}_{b}")
            y = model.new_int_var(-1, 1, f"vv_{i}_{a}_{b}")
            model.add_multiplication_equality(x, [u[i][a],u[i][b]])
            model.add_multiplication_equality(y, [v[i][a],v[i][b]])
            terms_u.append(x)
            terms_v.append(y)
        sums_u.append(sum(terms_u))
        sums_v.append(sum(terms_v))
    for i,row in enumerate(equations):
        a = cp_model.LinearExpr.weighted_sum(sums_u,row)
        b = cp_model.LinearExpr.weighted_sum(sums_v,row)
        a_step = model.new_int_var(-(2*size-3)//128, (2*size+1)//128, f"a_{i}")
        both_step = model.new_int_var(-(4*size-2)//256, (4*size+2)//256, f"ab_{i}")
        model.add(a+2 == 128*a_step)
        model.add(a+b+2 == 256*both_step)
    return model,u,v,len(equations)


def replay(record):
    dims,labels,_,_,sizes = cells(record["fields"],record["indices"],record["cyclic_factors"],record["anchors"])
    if list(dims) != record["group"] or sizes.tolist() != record["orbit_sizes"]:
        raise ValueError("the search partition differs")
    verified = verify_base(record["order"],record["lift_width"],dims,labels,
                           np.asarray(record["u_orbit_words"]),np.asarray(record["v_orbit_words"]))
    if not all(verified["full_matrix"][side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("a reconstructed Gram failed")
    return verified


def run(args):
    dims,labels,forms,negative,sizes = cells(args.fields,args.indices,args.cyclic_factors,args.anchors)
    if args.order != 4*args.lift_width*(2*prod(dims)+1):
        raise ValueError("the group and lift width differ from the target order")
    model,u,v,equations = search_model(forms,negative,sizes)
    record = {"order":args.order,"group":list(dims),"modulus":512,"lift_width":args.lift_width,
              "fields":args.fields,"indices":args.indices,"cyclic_factors":args.cyclic_factors,
              "anchors":args.anchors,"orbit_sizes":sizes.tolist(),"nonzero_shift_forms":equations,
              "seconds_limit":args.seconds,"random_seed":args.random_seed,"workers":1}
    if args.stop_file.exists():
        return {**record,"status":"UNKNOWN","elapsed_seconds":0}
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    finished = Event()
    Thread(target=watch,args=(args.stop_file,solver,finished),daemon=True).start()
    try:
        result = solver.solve(model)
    finally:
        finished.set()
    if result == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    record.update(status=solver.status_name(result),elapsed_seconds=solver.wall_time,conflicts=solver.num_conflicts)
    if result == cp_model.INFEASIBLE:
        record.update(rows="EXCLUDED",columns="EXCLUDED")
    if result in (cp_model.FEASIBLE,cp_model.OPTIMAL):
        record["u_orbit_words"] = [[solver.value(x) for x in row] for row in u]
        record["v_orbit_words"] = [[solver.value(x) for x in row] for row in v]
        candidate = args.output.with_suffix(".candidate.json")
        candidate.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        record.update(replay(record))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay",type=Path)
    parser.add_argument("--order",type=int)
    parser.add_argument("--lift-width",choices=(1,3),type=int,default=1)
    parser.add_argument("--fields",type=int,nargs="+")
    parser.add_argument("--indices",type=int,nargs="+")
    parser.add_argument("--cyclic-factors",type=int,nargs="+",default=[])
    parser.add_argument("--anchors",type=int,nargs="+",default=[])
    parser.add_argument("--seconds",type=float)
    parser.add_argument("--random-seed",type=int,default=0)
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    if args.replay:
        stored = json.loads(args.replay.read_bytes())
        report = replay(stored)
        if any(key in stored and stored[key] != value for key, value in report.items()):
            raise ValueError("the saved witness does not reproduce")
        if args.output:
            args.output.write_text(json.dumps({**stored, **report}, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(report))
        return
    if None in (args.order,args.fields,args.indices,args.seconds,args.stop_file,args.output) or args.seconds <= 0:
        parser.error("supply all search parameters, a positive budget, and checkpoint paths")
    result = run(args)
    temp = args.output.with_suffix(".tmp")
    temp.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temp.replace(args.output)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
