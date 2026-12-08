"""Search symmetric eight-word direct inflations on the additive group of F_257."""

import argparse
import json
from itertools import combinations
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from replay_direct_inflations import find_corner, full_replay, replay, seed_descriptor
from search_2876 import coset_labels


P, RANK, MODULUS = 257, 8, 512
OVERLAP_MODULUS = MODULUS // 4
INDICES = (1, 2, 4, 8, 16, 32, 64, 128)


def profiles(order, index):
    """Surviving counts of 128-point and 256-point negative supports."""
    target = (-order // 4) % OVERLAP_MODULUS
    orbit_size = (P - 1) // index
    for balanced in range(0, RANK + 1, 2):
        for full in range(RANK + 1 - balanced):
            overlap_total = balanced * 128 * 127 + full * 256 * 255
            if (overlap_total - (P - 1) * target) % (orbit_size * OVERLAP_MODULUS):
                continue
            reduced = (target + full) % OVERLAP_MODULUS
            if balanced == 0 and reduced != 0:
                continue
            if balanced == 2 and 0 < reduced < 127:
                # The shifts attaining the smaller Hamming distance would form
                # a subgroup of order 255-2*reduced in the prime-order group.
                continue
            yield balanced, full, reduced


def support_model(index, balanced, target):
    labels = coset_labels(P, 3, index)
    if not np.array_equal(labels, labels[(-np.arange(P)) % P]):
        raise ValueError("the multiplicative subgroup must contain -1")
    orbit_size = (P - 1) // index
    model = cp_model.CpModel()
    choices = [[model.new_bool_var(f"support_{word}_{j}") for j in range(index)]
               for word in range(balanced)]
    # Every support contains 128 points and omits 0.
    for word in choices:
        model.add(sum(word) == index // 2)
    for position in zip(*choices, strict=True):
        model.add(sum(position) == (target % 2)
                  + 2 * model.new_int_var(0, balanced // 2, "overlap_parity"))

    if index <= 32:
        # Permuting words and multiplying every support by the same scalar
        # preserve the conditions. Sort masks and place a maximal rotation first.
        weights = [1 << j for j in range(index)]
        keys = [cp_model.LinearExpr.weighted_sum(word, weights) for word in choices]
        for first, second in zip(keys, keys[1:]):
            model.add(first >= second)
        for shift in range(1, index):
            rotated = choices[0][shift:] + choices[0][:shift]
            model.add(keys[0] >= cp_model.LinearExpr.weighted_sum(rotated, weights))

    pairs = list(combinations(range(index), 2))
    products = []
    for i, word in enumerate(choices):
        values = {pair: model.new_bool_var(f"pair_{i}_{pair[0]}_{pair[1]}") for pair in pairs}
        for (j, k), different in values.items():
            model.add_multiplication_equality(different, [word[j], word[k]])
        for j in range(index):
            model.add(sum(value for pair, value in values.items() if j in pair) ==
                      (index // 2 - 1) * word[j])
        products.append(values)

    steps = []
    points = np.arange(P)
    width = index + 1
    for orbit in range(1, width):
        shift = int(np.flatnonzero(labels == orbit)[0])
        right = labels[(points + shift) % P]
        pair_labels = np.minimum(labels, right) * width + np.maximum(labels, right)
        counts = np.bincount(pair_labels, minlength=width**2).reshape(width, width)[1:, 1:]
        centre = int(labels[(-shift * pow(2, -1, P)) % P]) - 1
        counts[centre, centre] -= 1
        if np.any(counts % 2):
            raise ValueError("a reflected pair contributes unevenly away from the midpoint")
        counts //= 2
        variables, coefficients = [], []
        for word, values in zip(choices, products, strict=True):
            for j, k in zip(*np.nonzero(counts), strict=True):
                variables.append(word[j] if j == k else values[j, k])
                coefficients.append(int(counts[j, k]))
        odd = target % 2
        midpoint = model.new_int_var(0, balanced // 2, "midpoint")
        model.add(sum(word[centre] for word in choices) == odd + 2 * midpoint)
        step = model.new_int_var(0, (balanced * 127 - target) // OVERLAP_MODULUS, "overlap_step")
        model.add(cp_model.LinearExpr.weighted_sum(variables, coefficients) + midpoint ==
                  target // 2 + (OVERLAP_MODULUS // 2) * step)
        steps.append(step)
    total = balanced * 128 * 127 // orbit_size
    model.add(sum(steps) == (total - index * target) // OVERLAP_MODULUS)
    return model, choices


def search(args):
    options = {(b, f): target for b, f, target in profiles(args.order, args.index)}
    if (args.balanced, args.full) not in options or args.balanced < 2:
        raise ValueError("select a surviving nonconstant support profile")
    target = options[args.balanced, args.full]
    model, choices = support_model(args.index, args.balanced, target)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    finished = Event()

    def watch_stop():
        while not finished.wait(0.5):
            if args.stop_file.exists():
                solver.stop_search()
                return

    if args.stop_file.exists():
        status, elapsed, conflicts = "UNKNOWN", 0, 0
    else:
        watcher = Thread(target=watch_stop, daemon=True)
        watcher.start()
        try:
            outcome = solver.solve(model)
        finally:
            finished.set()
            watcher.join()
        if outcome == cp_model.MODEL_INVALID:
            raise ValueError(model.validate())
        status, elapsed, conflicts = solver.status_name(outcome), solver.wall_time, solver.num_conflicts
    seed_order = args.order - RANK * (P - 1)
    receipt = {"order": args.order, "group": [P], "p": P, "seed_order": seed_order,
               "rank": RANK, "index": args.index, "modulus": MODULUS, "symmetric": True,
               "support_profile": [0] * (RANK - args.balanced - args.full)
               + [128] * args.balanced + [256] * args.full,
               "overlap_target_mod128": (-args.order // 4) % OVERLAP_MODULUS,
               "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": 1,
               "elapsed_seconds": elapsed, "conflicts": conflicts, "status": status}
    if status == "INFEASIBLE":
        receipt["rows"] = receipt["columns"] = "EXCLUDED"
    if status in ("FEASIBLE", "OPTIMAL"):
        masks = [sum(solver.value(bit) << j for j, bit in enumerate(word, start=1)) for word in choices]
        masks += [(1 << (args.index + 1)) - 2] * args.full
        masks += [0] * (RANK - len(masks))
        source = seed_descriptor(seed_order)
        receipt.update(seed=source, masks=masks)
        args.output.with_suffix(".candidate.json").write_text(json.dumps(receipt) + "\n", encoding="utf-8")
        receipt["corner"] = find_corner(seed_order, source, RANK)
        receipt["structured_gram"] = replay(receipt)
        receipt["full_matrix"] = full_replay(receipt)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int)
    parser.add_argument("--index", type=int, default=32, choices=INDICES)
    parser.add_argument("--balanced", type=int)
    parser.add_argument("--full", type=int)
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        receipt = json.loads(args.replay.read_bytes())
        if replay(receipt) != receipt["structured_gram"] or full_replay(receipt) != receipt["full_matrix"]:
            raise ValueError("the saved row or column Gram differs from the replay")
        print(json.dumps(receipt["full_matrix"]))
        return
    if (args.order is None or args.order <= RANK * (P - 1) or args.order % 4
            or None in (args.balanced, args.full, args.seconds, args.random_seed, args.stop_file, args.output)
            or args.seconds <= 0):
        parser.error("supply a valid order, support profile, time limit, seed and receipt paths")
    receipt = search(args)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
