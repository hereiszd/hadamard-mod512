"""Search couplings with both one- and two-point corners."""

import argparse
import json
from itertools import combinations
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from search_split_fibre import watch


MODULUS = 512


def layout(singles, doubles):
    sizes = np.array([1] * singles + [2] * doubles)
    blocks = np.repeat(np.arange(len(sizes)), sizes)
    corner = np.eye(len(blocks), dtype=np.int64)
    for start in range(singles, len(blocks), 2):
        corner[start:start + 2, start:start + 2] = [[1, 1], [1, -1]]
    return blocks, sizes[blocks], corner


def overlap_choices(residue, single_columns, double_columns, max_corner_term):
    """Possible scalar and paired overlaps and their required corner term."""
    for small in range(-single_columns, single_columns + 1, 2):
        for double in range(-double_columns, double_columns + 1, 2):
            value = (residue - 1) * small + (residue // 2 - 1) * double
            corner_term = (value + MODULUS // 2) % MODULUS - MODULUS // 2
            if abs(corner_term) <= max_corner_term:
                yield small, double, corner_term


def arithmetic_obstruction(residue, singles, doubles):
    if not singles or not doubles:
        return None
    between = list(overlap_choices(residue, singles - 1, 2 * doubles - 2, 3))
    if not any(abs(term) == 1 for _, _, term in between):
        return "cross_corner_term"
    possible = [
        overlap_choices(residue, singles - 2, 2 * doubles, 2),
        between,
        overlap_choices(residue, singles, 2 * doubles - 2, 0),
    ]
    if doubles > 1:
        possible.append(overlap_choices(residue, singles, 2 * doubles - 4, 4))
    if all(2 * small + double == 0 for group in possible for small, double, _ in group):
        return "weighted_real_orthogonality"
    return None


def verify(residue, singles, doubles, coupling):
    blocks, sizes, corner = layout(singles, doubles)
    same_block = blocks[:, None] == blocks
    if coupling.shape != same_block.shape or not np.issubdtype(coupling.dtype, np.integer):
        raise ValueError("invalid coupling shape or type")
    if np.any(coupling[same_block]) or not np.all(np.abs(coupling[~same_block]) == 1):
        raise ValueError("invalid coupling alphabet")
    weights = residue // sizes - 1
    for signs in (coupling, coupling.T):
        bordered = signs @ corner
        residual = (signs * weights) @ signs.T - bordered - bordered.T - np.diag(sizes)
        if np.any(residual % MODULUS):
            raise ValueError("a coupling Gram condition failed")


def search(residue, singles, doubles, seconds, workers, seed=0, stop_file=None):
    order = singles * (residue - 1) + doubles * (residue - 2)
    record = {"residue": residue, "single_blocks": singles, "double_blocks": doubles,
              "threshold": order, "modulus": MODULUS}
    if order <= residue or (order - residue) % MODULUS:
        raise ValueError("the splice must increase the order and preserve the residue")
    if obstruction := arithmetic_obstruction(residue, singles, doubles):
        return {**record, "status": "EXCLUDED", "obstruction": obstruction}

    blocks, sizes, corner = layout(singles, doubles)
    dimension = len(blocks)
    model = cp_model.CpModel()
    bits = np.full((dimension, dimension), None, dtype=object)
    for i, j in np.ndindex(bits.shape):
        if blocks[i] != blocks[j]:
            bits[i, j] = model.new_bool_var(f"negative_{i}_{j}")

    if singles:
        for j in range(1, dimension):
            model.add(bits[0, j] == 0)
        for i in range(singles + 1, dimension, 2):
            model.add(bits[i, 0] == 0)
        for start, end, step in ((1, singles, 1), (singles, dimension, 2)):
            for i in range(start, end - step, step):
                model.add(bits[i, 0] <= bits[i + step, 0])

    for transposed, entries in enumerate((bits, bits.T)):
        for i, j in combinations(range(dimension), 2):
            counts = [[], []]
            for k in range(dimension):
                if entries[i, k] is not None and entries[j, k] is not None:
                    diff = model.new_bool_var(f"different_{transposed}_{i}_{j}_{k}")
                    model.add_bool_xor([entries[i, k], entries[j, k], diff.Not()])
                    counts[int(sizes[k]) - 1].append(diff)
            small, double = (model.new_int_var(-len(values), len(values),
                                              f"overlap_{transposed}_{i}_{j}_{kind}")
                             for kind, values in enumerate(counts))
            model.add(small == len(counts[0]) - 2 * sum(counts[0]))
            model.add(double == len(counts[1]) - 2 * sum(counts[1]))
            max_term = int(sizes[i] + sizes[j]) if blocks[i] != blocks[j] else 0
            corner_term = model.new_int_var(-max_term, max_term, f"corner_{transposed}_{i}_{j}")
            terms = []
            for u, v in ((i, j), (j, i)):
                for k in np.flatnonzero(corner[:, v]):
                    if entries[u, k] is not None:
                        terms.append(int(corner[k, v]) * (1 - 2 * entries[u, k]))
            model.add(corner_term == sum(terms))
            model.add_allowed_assignments([small, double, corner_term],
                                          overlap_choices(residue, *map(len, counts), max_term))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.num_search_workers = workers
    solver.parameters.random_seed = seed
    done = Event()
    if stop_file is not None:
        Thread(target=watch, args=(stop_file, solver, done), daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        done.set()
    if status == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    record.update(status=solver.status_name(status), seconds_limit=seconds, workers=workers, seed=seed,
                  elapsed_seconds=round(solver.wall_time, 5), conflicts=solver.num_conflicts)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        coupling = np.zeros(bits.shape, dtype=np.int64)
        for i, j in np.ndindex(bits.shape):
            if bits[i, j] is not None:
                coupling[i, j] = 1 - 2 * solver.value(bits[i, j])
        verify(residue, singles, doubles, coupling)
        record["coupling"] = coupling.tolist()
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--residue", type=int)
    parser.add_argument("--single-blocks", type=int, default=0)
    parser.add_argument("--double-blocks", type=int, default=0)
    parser.add_argument("--seconds", type=float, default=600)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        record = json.loads(args.replay.read_bytes())
        verify(record["residue"], record["single_blocks"], record["double_blocks"],
               np.array(record["coupling"]))
        print(f"Verified coupling for residue {record['residue']}")
        return
    if (args.residue not in range(4, MODULUS, 8) or min(args.single_blocks, args.double_blocks) < 0
            or args.single_blocks + args.double_blocks < 2 or args.seconds <= 0 or args.workers < 1
            or not 0 <= args.random_seed < 2**31):
        parser.error("require a residue congruent to 4 modulo 8 and valid block counts and limits")
    record = search(args.residue, args.single_blocks, args.double_blocks, args.seconds,
                    args.workers, args.random_seed, args.stop_file)
    if args.output:
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")
        temporary.replace(args.output)
    print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
