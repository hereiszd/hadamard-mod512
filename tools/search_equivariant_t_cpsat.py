"""Search T words on multiplicative orbits with an orthogonal signed permutation."""

import argparse
from collections import Counter
import json
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from reduction import prime_power
from replay_conference_factors import field_labels
from search_modular_t_matrices import ALPHABET, T_MODULUS, replay_words
from search_paley_two_rank4 import primitive_root
from search_split_fibre import watch

TWISTS = {
    "cycle": (1, 3, 4, 2),
    "swap": (1, 2, 4, 3),
    "swap_neg": (1, -2, 4, 3),
    "neg_one": (1, -2, 3, 4),
    "neg_three": (1, -2, -3, -4),
}


def alphabet_index(signed_coordinate):
    return 2 * (abs(signed_coordinate)-1) + (signed_coordinate < 0)


def powers(name):
    image = TWISTS[name]
    first = np.array([alphabet_index(i * sign) for i in image for sign in (1, -1)])
    identity = np.arange(len(ALPHABET))
    forms = [identity]
    while not np.array_equal(first[forms[-1]], identity):
        forms.append(first[forms[-1]])
    return np.array(forms)


def orbits(prime, index, generator, twist_order):
    if prime_power(prime) != (prime, 1) or index < 1 or (prime-1) % index:
        raise ValueError("wrong field or orbit index")
    size = (prime-1) // index
    subgroup = [pow(generator, i, prime) for i in range(size)]
    if len(set(subgroup)) != size or pow(generator, size, prime) != 1 or size % twist_order:
        raise ValueError("the generator and permutation orders disagree")
    labels = np.full(prime, -1, dtype=int)
    phases = np.zeros(prime, dtype=int)
    labels[0] = 0
    representatives = [0]
    for r in range(1, prime):
        if labels[r] >= 0:
            continue
        members = [r * u % prime for u in subgroup]
        labels[members] = len(representatives)
        phases[members] = np.arange(size) % twist_order
        representatives.append(r)
    shifts = [r for r in representatives[1:] if r <= representatives[labels[-r]]]
    return labels, phases, representatives, shifts, size


def anchored_pairs(prime, index, generator, twist_order, anchors):
    if (prime % 4 != 3 or 2*index != prime-1 or generator != prime-1 or twist_order != 2
            or not anchors or len(set(anchors)) != len(anchors) or any(not 0 < a < prime for a in anchors)):
        raise ValueError("anchored pairs need distinct nonzero anchors and the order-two subgroup")
    _, characters = field_labels(prime, 2)
    positive = np.flatnonzero(characters == 1)
    if np.any(characters[-positive] != 2):
        raise ValueError("the quadratic class does not select one entry per opposite pair")
    signatures = characters[(positive[:, None] - np.array(anchors)) % prime]
    _, first, classes = np.unique(signatures, axis=0, return_index=True, return_inverse=True)
    labels = np.zeros(prime, dtype=int)
    labels[positive] = labels[-positive] = classes.ravel() + 1
    phases = np.zeros(prime, dtype=int)
    phases[-positive] = 1
    return labels, phases, [0, *positive[first].tolist()], list(range(1, (prime+1)//2)), 2


def partition(prime, index, generator, twist_order, anchors):
    if anchors:
        return anchored_pairs(prime, index, generator, twist_order, anchors)
    return orbits(prime, index, generator, twist_order)


def build_model(prime, labels, phases, shifts, size, images):
    model = cp_model.CpModel()
    twist_order = len(images)
    symbols = [model.new_int_var(0, 7, f"symbol_{i}") for i in range(int(labels.max())+1)]
    model.add(symbols[0] == 0)

    # A nonzero correlation is a multiple of 128 and is constant on each
    # orbit of the shift under multiplication by the generator and by -1.
    orbit_size = size * (1 + (size % 2))
    norm_modulus = T_MODULUS * orbit_size
    contributions = ALPHABET[images].sum(axis=0)
    if len(symbols) > 1:
        coordinates = []
        sizes = np.bincount(labels)
        for i, symbol in enumerate(symbols[1:], 1):
            cell_size = int(sizes[i])
            table = [(s, *row.tolist()) for s, row in enumerate(contributions * (cell_size//twist_order))]
            four = [model.new_int_var(-cell_size, cell_size, f"line_{i}_{j}") for j in range(4)]
            model.add_allowed_assignments([symbol, *four], table)
            coordinates.append(four)
        squares = []
        for j in range(4):
            total = model.new_int_var(-prime, prime, f"total_{j}")
            model.add(total == (j == 0) + sum(row[j] for row in coordinates))
            square = model.new_int_var(0, prime**2, f"square_{j}")
            model.add_multiplication_equality(square, [total, total])
            squares.append(square)
        residue = prime % norm_modulus
        multiple = model.new_int_var(0, (prime**2-residue)//norm_modulus, "norm_multiple")
        model.add(sum(squares) == residue + norm_modulus * multiple)

    dots = np.array([ALPHABET @ ALPHABET[image].T for image in images])
    points = np.arange(prime)
    products = {}
    for shift in shifts:
        shifted = (points + shift) % prime
        weights = Counter()
        for i, j, a, b in zip(labels, labels[shifted], phases, phases[shifted], strict=True):
            if i > j:
                i, j, a, b = j, i, b, a
            rotation = int(b-a) % twist_order
            if i == j:
                rotation = min(rotation, -rotation % twist_order)
            weights[int(i), int(j), rotation] += 1
        terms, coefficients = [], []
        for key, count in weights.items():
            if key not in products:
                i, j, rotation = key
                value = model.new_int_var(-1, 1, f"dot_{i}_{j}_{rotation}")
                dot = dots[rotation]
                if i == j:
                    model.add_allowed_assignments([symbols[i], value], [(a, int(dot[a,a])) for a in range(8)])
                else:
                    table = [(a, b, int(dot[a,b])) for a in range(8) for b in range(8)]
                    model.add_allowed_assignments([symbols[i], symbols[j], value], table)
                products[key] = value
            terms.append(products[key])
            coefficients.append(count)
        bound = prime // T_MODULUS
        step = model.new_int_var(-bound, bound, f"shift_{shift}_multiple")
        model.add(cp_model.LinearExpr.weighted_sum(terms, coefficients) == T_MODULUS * step)
    return model, symbols, norm_modulus


def replay(record):
    prime, index, width = (record[k] for k in ("t_prime", "index", "williamson_order"))
    images = powers(record["twist"])
    labels, phases, representatives, shifts, _ = partition(
        prime, index, record["generator"], len(images), record.get("anchors", ())
    )
    if record["group"] != [prime, width] or record["order"] != 4*prime*width:
        raise ValueError("wrong target or group in the equivariant witness")
    if record["orbit_representatives"] != representatives or record["shift_representatives"] != shifts:
        raise ValueError("the multiplicative orbit partition differs")
    assignment = np.asarray(record["symbols"])
    if len(assignment) != len(representatives) or np.any((assignment < 0) | (assignment > 7)):
        raise ValueError("the signed coordinates differ from the orbit partition")
    if assignment[0] != 0:
        raise ValueError("the origin is not the first positive unit vector")
    words = ALPHABET[images[phases, assignment[labels]]].T
    return replay_words(words, prime, width)


def search(args):
    prime, index, width = args.prime, args.index, args.williamson
    if args.order != 4*prime*width:
        raise ValueError("target order differs from the T product dimensions")
    images = powers(args.twist)
    generator = args.generator if args.generator is not None else pow(primitive_root(prime), index, prime)
    labels, phases, representatives, shifts, size = partition(prime, index, generator, len(images), args.anchors)
    model, symbols, norm_modulus = build_model(prime, labels, phases, shifts, size, images)
    record = {
        "order": args.order, "group": [prime, width], "modulus": 512, "t_modulus": T_MODULUS,
        "t_prime": prime, "index": index, "williamson_order": width, "twist": args.twist,
        "generator": generator, "orbit_size": size, "line_norm_modulus": norm_modulus,
        "orbit_representatives": representatives, "shift_representatives": shifts,
        "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": 1,
    }
    if args.anchors:
        record["anchors"] = args.anchors
    if args.stop_file.exists():
        return {**record, "status": "UNKNOWN", "elapsed_seconds": 0}
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    finished = Event()
    Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        finished.set()
    if status == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    record.update(status=solver.status_name(status), elapsed_seconds=solver.wall_time, conflicts=solver.num_conflicts)
    if status == cp_model.INFEASIBLE:
        record.update(rows="EXCLUDED", columns="EXCLUDED")
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        record["symbols"] = [solver.value(s) for s in symbols]
        candidate = args.output.with_suffix(".candidate.json")
        candidate.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        record.update(replay(record))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int)
    parser.add_argument("--prime", type=int)
    parser.add_argument("--index", type=int)
    parser.add_argument("--williamson", type=int, choices=(1, 3), default=1)
    parser.add_argument("--twist", choices=TWISTS)
    parser.add_argument("--generator", type=int)
    parser.add_argument("--anchors", nargs="+", type=int, default=[])
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        previous = json.loads(args.replay.read_bytes())
        report = replay(previous)
        if any(k in previous and previous[k] != v for k, v in report.items()):
            raise ValueError("the equivariant T witness does not reproduce")
        if args.output:
            args.output.write_text(json.dumps({**previous, **report}, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(report))
        return
    if None in (args.order,args.prime,args.index,args.twist,args.seconds,args.stop_file,args.output) or args.seconds <= 0:
        parser.error("supply the field, orbit index, twist, order, time budget and receipt paths")
    record = search(args)
    temp = args.output.with_suffix(".tmp")
    temp.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    temp.replace(args.output)
    print(json.dumps(record))


if __name__ == "__main__":
    main()
