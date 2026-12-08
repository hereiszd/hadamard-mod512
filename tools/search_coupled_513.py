"""Check four-word replacements with simultaneous multipliers on 513 points."""

import argparse
import json
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, gos_array, inflate
from correlation_pairs import match_large_rank4
from replay_conference_factors import class_counts
from replay_direct_inflations import seed_descriptor, seed_grams, seed_rows
from replay_extension_conference import field_character
from replay_rank_four_extensions import quotient_corner
from search_2876 import admissible_masks, first_impossible_shift, group_tables, words_for
from search_bordered_cosets import terms_by_shift
from search_split_fibre import watch


P = 513
RANK = 4
MODULUS = 512


@cache
def primitive_permutation(q):
    prime, polynomial, scale, digits, _ = field_character(q)
    degree = len(scale)
    for candidate in range(2, q):
        raw = np.zeros((q, 2*degree-1), dtype=np.int64)
        for i in range(degree):
            for j in range(degree):
                raw[:, i+j] += digits[:, i] * digits[candidate, j]
        for j in range(2*degree-2, degree-1, -1):
            raw[:, j-degree:j] -= raw[:, j, None] * polynomial[:-1]
        permutation = (raw[:, :degree] % prime) @ scale
        x, length = int(permutation[1]), 1
        while x != 1:
            x, length = int(permutation[x]), length + 1
        if length == q - 1:
            return permutation
    raise ValueError(f"no primitive multiplier for the field of order {q}")


def orbit_partition(kind, outer_step, inner_step):
    if kind == "cyclic":
        inner_group, multiplier = (27,), 2 * np.arange(27) % 27
    elif kind == "field":
        inner_group, multiplier = (3, 3, 3), primitive_permutation(27)
    else:
        inner_group = (9, 3) if kind == "9x3" else (3, 3, 3)
        first = 2 * np.arange(9) % 9 if kind == "9x3" else primitive_permutation(9)
        multiplier = (3 * first[:, None] + np.array([[0, 2, 1]])).ravel()
    inner = np.arange(27)
    for _ in range(inner_step):
        inner = multiplier[inner]
    permutation = (27 * (pow(2, outer_step, 19) * np.arange(19) % 19)[:, None] + inner).ravel()
    labels = np.full(P, -1, dtype=np.int64)
    count = 0
    for start in range(P):
        if labels[start] >= 0:
            continue
        index = start
        while labels[index] < 0:
            labels[index] = count
            index = permutation[index]
        count += 1
    return (19, *inner_group), labels


def quotient_norm(labels, axis_labels, nonzero_fibres):
    totals = np.bincount(labels).tolist()
    axis = np.bincount(axis_labels, minlength=len(totals)).tolist()
    pairs = {(0, 0)}
    for size, in_axis in zip(totals, axis, strict=True):
        pairs |= {(total+size, along+in_axis) for total, along in pairs}
    options = set()
    for total, along in pairs:
        if total % 128:
            continue
        elsewhere, remainder = divmod(total - along, nonzero_fibres)
        if remainder:
            raise ValueError("quotient transitivity does not hold on the partition")
        options.add(((total // 128) % 2, (2*(elsewhere-along))**2 % MODULUS))
    sums = {(0, 0)}
    for _ in range(RANK):
        sums = {(x ^ y, (u+v) % MODULUS) for x, u in sums for y, v in options}
    return sorted(options), sums


def projection_profiles(index):
    counts, _, sizes = class_counts(19, index)
    values = np.arange(-27, 28, 2, dtype=np.int64)
    signatures = {}
    tails = np.array(list(product(values, repeat=index)), dtype=np.int64)
    totals = tails @ sizes[1:]
    for line_sum in range(-511, 514, 256):
        first = line_sum - totals
        valid = np.abs(first) <= 27
        sums = np.column_stack((first[valid], tails[valid]))
        dots = np.einsum("mi,sij,mj->ms", sums, counts, sums, optimize=True)
        for word, dot in zip(sums, dots, strict=True):
            signature = ((line_sum-1)//256 % 2, *map(int, dot % MODULUS))
            signatures.setdefault(signature, word.tolist())
    return signatures


def projection_search(order, index):
    signatures = projection_profiles(index)
    target = (4 * P + 26 * (4-order), *((27*(4-order),) * index))
    pairs = {}
    result = {"order": order, "outer_index": index, "modulus": MODULUS,
              "compressed_signature_count": len(signatures), "compressed_paf_target": [x % MODULUS for x in target]}
    for left, right in combinations_with_replacement(signatures, 2):
        key = (left[0] ^ right[0], *((a+b) % MODULUS for a,b in zip(left[1:],right[1:],strict=True)))
        complement = (key[0], *((a-b) % MODULUS for a,b in zip(target,key[1:],strict=True)))
        previous = pairs.get(complement)
        if previous is None and key == complement:
            previous = left, right
        if previous is not None:
            return {**result, "status": "PROJECTION_MATCH",
                    "projected_words": [signatures[s] for s in (*previous,left,right)],
                    "pair_keys_before_match": len(pairs)}
        pairs.setdefault(key, (left, right))
    return {**result, "status": "EXCLUDED", "distinct_pair_keys": len(pairs),
            "rows": "EXCLUDED", "columns": "EXCLUDED"}


def exact_search(labels, width, plus, order, stop):
    _, masks, weights = admissible_masks(labels)
    reps = [int(np.flatnonzero(labels == i)[0]) for i in range(1, width)]
    signatures = {}
    result = {"method": "exact_correlation_matching", "admissible_masks": len(masks)}
    for start in range(0, len(masks), 128):
        if stop():
            return {**result, "status": "UNKNOWN"}
        sample = masks[start:start+128]
        words = words_for(sample, labels)
        dots = np.einsum("bsx,bx->bs", words[:, plus[reps]], words, dtype=np.int64)
        for mask, corr in zip(sample, dots, strict=True):
            signature = (int(weights[mask]//128) % 2, *map(int, corr % MODULUS))
            signatures.setdefault(signature, int(mask))
    needed = (4 - order) % MODULUS
    if first := first_impossible_shift(signatures, RANK, needed, reps):
        return {**result, "status": "EXCLUDED", "single_shift": first}
    witness, statistics = match_large_rank4(signatures, needed, stop=stop)
    if witness is not None:
        return {**result, **statistics, "status": "FEASIBLE", "masks": witness}
    status = "UNKNOWN" if statistics.get("interrupted") else "EXCLUDED"
    return {**result, **statistics, "status": status}


def solve_model(labels, plus, width, order, symmetric, args):
    model = cp_model.CpModel()
    sizes = np.bincount(labels).tolist()
    words = [[model.new_bool_var(f"word_{k}_{j}") for j in range(width)] for k in range(RANK)]
    supports = [model.new_int_var(0, P//128, f"population_{i}") for i in range(RANK)]
    for support, word in zip(supports, words, strict=True):
        model.add(cp_model.LinearExpr.weighted_sum(word, sizes) == 128*support)
    for left, right in zip(supports, supports[1:]):
        model.add(left <= right)
    model.add(sum(supports) == 2 * model.new_int_var(0, 8, "line_parity"))
    if symmetric:
        for j in range(1, width):
            model.add_bool_xor([word[j] for word in words])
    forms = terms_by_shift(labels, plus)
    relevant = sorted({(i,j) for terms in forms for i,j,_ in terms if i != j})
    products = []
    for k, word in enumerate(words):
        values = {(i,i): bit for i,bit in enumerate(word)}
        for i,j in relevant:
            value = model.new_bool_var(f"pair_{k}_{i}_{j}")
            model.add_multiplication_equality(value, [word[i], word[j]])
            values[i,j] = value
        products.append(values)
    target = (-order//4) % 128
    for form, shift in forms.items():
        factors = [correlations[i,j] for correlations in products for i,j,_ in form]
        coefficients = [number for _,_,number in form] * RANK
        multiple = model.new_int_var(0, (RANK*P-target)//128, f"overlap_step_{shift}")
        model.add(cp_model.LinearExpr.weighted_sum(factors, coefficients) == target + 128*multiple)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.num_workers = 1
    solver.parameters.random_seed = args.random_seed
    if args.stop_file.exists():
        return {"status": "UNKNOWN", "elapsed_seconds": 0}
    finished = Event()
    Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        finished.set()
    if status == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    result = {"method": "CP-SAT", "status": solver.status_name(status),
              "elapsed_seconds": solver.wall_time, "conflicts": solver.num_conflicts}
    if status in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        result["masks"] = [sum(solver.value(bit) << j for j,bit in enumerate(word)) for word in words]
    return result


def replay(receipt):
    group, labels = orbit_partition(receipt["inner_group"], receipt["outer_step"], receipt["inner_step"])
    if list(group) != receipt["group"] or receipt["seed_order"] + 4*(P-1) != receipt["order"]:
        raise ValueError("incorrect coupled-orbit dimensions")
    plus, inverse = group_tables(group)
    masks = receipt["masks"]
    if len(masks) != RANK or any(mask < 0 or mask >= 1 << (int(labels.max())+1) for mask in masks):
        raise ValueError("invalid word mask")
    words = words_for(masks, labels).astype(np.int8)
    sums = words.sum(axis=1)
    if np.any(sums % 256 != 1) or np.count_nonzero(sums % MODULUS == 257) % 2:
        raise ValueError("word sums do not preserve the border")
    order = receipt["order"]
    for shifts in (plus[1:], plus[inverse[1:]]):
        dots = np.einsum("ksx,kx->s", words[:, shifts], words, dtype=np.int64)
        if np.any((dots + order - 4) % MODULUS):
            raise ValueError("a word Gram fails at a nonzero shift")
    s = receipt["seed_order"]
    source = seed_descriptor(s)
    seed_grams(s, source)
    corner = quotient_corner(seed_rows(s, source, np.arange(4)))
    rows = corner["rows"] + sorted(set(range(s)) - set(corner["rows"]))
    columns = corner["columns"] + sorted(set(range(s)) - set(corner["columns"]))
    seed = seed_rows(s, source, np.array(rows))[:, columns]
    seed[:, :4] *= np.asarray(corner["column_signs"], dtype=np.int8)
    seed[:4, :] *= np.asarray(corner["row_signs"], dtype=np.int8)[:, None]
    full = check_matrix(inflate(seed, gos_array(words, plus[inverse], inverse), P, RANK))
    if full["order"] != order or not all(full[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("the full sign matrix fails its two-sided verification")
    return {"seed": source, "corner": corner, "word_sums": sums.tolist(), "full_matrix": full}


def search(args):
    group, labels = orbit_partition(args.inner_group, args.outer_step, args.inner_step)
    width = int(labels.max()) + 1
    plus, inverse = group_tables(group)
    symmetric = np.array_equal(labels[inverse], labels)
    report = {"order": args.order, "group": list(group), "modulus": MODULUS, "rank": RANK,
              "seed_order": args.order - RANK*(P-1), "inner_group": args.inner_group,
              "outer_step": args.outer_step, "inner_step": args.inner_step, "orbit_count": width,
              "symmetric": symmetric, "seconds_limit": args.seconds, "random_seed": args.random_seed}
    outer_index = gcd(args.outer_step, 18)
    transitive_quotients = []
    if outer_index == 1:
        transitive_quotients.append(("outer", labels[:27], 18))
    if args.inner_group == "field" and gcd(args.inner_step, 26) == 1:
        transitive_quotients.append(("inner", labels[::27], 26))
    for side, axis, nonzero in transitive_quotients:
        options, sums = quotient_norm(labels, axis, nonzero)
        report[f"{side}_quotient_norm_options"] = options
        if (0, args.order % MODULUS) not in sums:
            return {**report, "status": "EXCLUDED", "reason": f"{side}_quotient_norm",
                    "rows": "EXCLUDED", "columns": "EXCLUDED", "elapsed_seconds": 0}
    if outer_index <= 3:
        projection = projection_search(args.order, outer_index)
        if projection["status"] == "EXCLUDED":
            return {**report, "status": "EXCLUDED", "reason": "outer_quotient_correlations", "projection": projection,
                    "rows": "EXCLUDED", "columns": "EXCLUDED", "elapsed_seconds": 0}
    if width <= 18:
        from time import monotonic

        start = monotonic()
        def stop():
            return args.stop_file.exists() or monotonic() - start >= args.seconds

        report.update(exact_search(labels, width, plus, args.order, stop), elapsed_seconds=monotonic()-start)
    else:
        report.update(solve_model(labels, plus, width, args.order, symmetric, args))
    if report["status"] in ("EXCLUDED", "INFEASIBLE"):
        report.update(rows="EXCLUDED", columns="EXCLUDED")
    if report["status"] in ("OPTIMAL", "FEASIBLE"):
        args.output.with_suffix(".candidate.json").write_text(json.dumps(report) + "\n", encoding="utf-8")
        report.update(replay(report))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", choices=(2876, 3004), type=int)
    parser.add_argument("--inner-group", choices=("cyclic", "field", "mixed", "9x3"))
    parser.add_argument("--outer-step", type=int)
    parser.add_argument("--inner-step", type=int)
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--outer-projection", type=int, choices=(1, 2, 3))
    args = parser.parse_args()
    if args.replay:
        stored = json.loads(args.replay.read_bytes())
        recovered = replay(stored)
        if any(stored[key] != value for key, value in recovered.items()):
            raise ValueError("the coupled-orbit witness does not reproduce")
        print(json.dumps(recovered))
        return
    if args.outer_projection:
        if args.order is None:
            parser.error("a projection requires a target order")
        report = projection_search(args.order, args.outer_projection)
        if args.output is not None:
            args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(report))
        return
    if (None in (args.order, args.inner_group, args.outer_step, args.inner_step, args.seconds,
                 args.stop_file, args.output) or min(args.outer_step,args.inner_step,args.seconds) <= 0):
        parser.error("supply a target, multipliers, time limit and receipt paths")
    report = search(args)
    pending = args.output.with_suffix(".tmp")
    pending.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    pending.replace(args.output)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
