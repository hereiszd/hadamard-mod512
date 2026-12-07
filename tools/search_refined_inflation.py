"""Search 513-point inflations with two independently split opposite pairs."""

import argparse
import json
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from search_2876 import group_tables, square_f27
from search_fibre_2876 import verify_words
from search_inflation_supports import INNER, OUTER, expand, model_for, watch


def classes_for(point):
    plus, inverse = group_tables((3, 3, 3))
    if point <= 0 or point >= INNER or point in (1, int(inverse[1])):
        raise ValueError("the second opposite pair must be disjoint from zero and the first pair")
    squares = {square_f27(y) for y in range(1, INNER)}
    labels = np.array([0] + [1 if y in squares else 2 for y in range(1, INNER)])
    second = [point, int(inverse[point])]
    original = labels[second].tolist()
    labels[[1, int(inverse[1]), *second]] = [3, 4, 5, 6]
    size = len(np.bincount(labels))
    translations = {}
    for s in range(INNER):
        counts = np.bincount(size*labels+labels[plus[s]], minlength=size*size)
        translations.setdefault(tuple(counts), s)
    return labels, translations, original


def refine(model, words, original, n_refined):
    width = 7
    refined_words = []
    for j, line in enumerate(words):
        changed = []
        for x in range(OUTER):
            for singleton, quadratic_class in zip((5, 6), original, strict=True):
                refined = line[width*x+singleton]
                plain = line[width*x+quadratic_class]
                different = model.new_bool_var(f"changed_{j}_{x}_{singleton}")
                model.add(refined != plain).only_enforce_if(different)
                model.add(refined == plain).only_enforce_if(different.Not())
                changed.append(different)
        used = model.new_bool_var(f"refined_word_{j}")
        model.add_max_equality(used, changed)
        refined_words.append(used)
    model.add_linear_constraint(sum(refined_words), 1, n_refined)


def save(path, record):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, indent=2)+"\n", encoding="utf-8")
    tmp.replace(path)


def replay(record):
    labels, _, original = classes_for(record["second_point"])
    bits = np.asarray(record["negative_fibre_indicators"])
    expected = (record["rank"], OUTER*7)
    if bits.shape != expected or not np.isin(bits, (0, 1)).all():
        raise ValueError("invalid recorded refined indicators")
    table = bits.reshape(record["rank"], OUTER, 7)
    differences = table[:, :, [5, 6]] != table[:, :, original]
    if not 1 <= np.count_nonzero(np.any(differences, axis=(1, 2))) <= record["refined_words"]:
        raise ValueError("the sequence falls outside the recorded refinement scope")
    return verify_words(expand(bits, labels), record["order"], record["seed_order"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(2876, 3004), default=2876)
    parser.add_argument("--second-point", type=int, default=3)
    parser.add_argument("--refined-words", type=int, choices=(1, 2, 3, 4), default=2)
    parser.add_argument("--seconds", type=int, default=2400)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--random-seed", type=int, default=2876)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        record = json.loads(args.replay.read_bytes())
        result = replay(record)
        if record.get("full_matrix", result["full_matrix"]) != result["full_matrix"]:
            raise ValueError("the full witness differs on replay")
        print(json.dumps(result["full_matrix"]), flush=True)
        return
    if args.output is None or args.seconds <= 0 or args.workers <= 0:
        parser.error("a positive budget, worker count and output path are required")
    labels, shifts, original = classes_for(args.second_point)
    model, words, seed = model_for(args.order, 4, labels, shifts)
    refine(model, words, original, args.refined_words)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.num_workers = args.workers
    solver.parameters.random_seed = args.random_seed
    done = Event()
    if args.stop_file:
        Thread(target=watch, args=(args.stop_file, solver, done), daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        done.set()
    if status == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    record = {"order": args.order, "seed_order": seed, "group": [19, 3, 3, 3], "rank": 4,
              "modulus": 512, "second_point": args.second_point, "refined_words": args.refined_words,
              "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": args.workers,
              "elapsed_seconds": solver.wall_time, "status": solver.status_name(status),
              "conflicts": solver.num_conflicts, "branches": solver.num_branches}
    if status in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        record["negative_fibre_indicators"] = [[solver.value(x) for x in line] for line in words]
        save(args.output.with_suffix(".candidate"), record)
        record.update(replay(record))
    save(args.output, record)
    print(json.dumps({key: record[key] for key in ("order", "elapsed_seconds", "status")}), flush=True)


if __name__ == "__main__":
    main()
