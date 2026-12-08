"""Check skew group-developed cores at the target order modulo 512."""

import argparse
import csv
import json
from math import prod
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix
from search_2876 import group_tables, words_for
from search_doubling_conference_cores import abelian_groups, factorization
from search_split_fibre import watch


MODULUS = 512


def doubling_obstruction(q):
    """Find an inconsistent relation between negation and doubling."""
    for prime, _ in factorization(q):
        power = 1
        for step in range(1, prime):
            power = 2 * power % prime
            if power in (1, prime - 1):
                if step % 2 != int(power == prime - 1):
                    return {"prime": prime, "first_doubling_power_to_pm1": step,
                            "sign_of_power": 1 if power == 1 else -1}
                break
    return None


def assign_doubling_orbits(group):
    q = prod(group)
    coords = np.indices(group, dtype=np.int64).reshape(len(group), q).T
    dims = np.array(group)
    inverse = np.ravel_multi_index((-coords % dims).T, group)
    double = np.ravel_multi_index((2 * coords % dims).T, group)
    orbits = np.full(q, -1, dtype=np.int16)
    signs = np.zeros(q, dtype=np.int8)
    reps = []
    for x in range(1, q):
        if orbits[x] != -1:
            continue
        label, current, sign = len(reps), x, 1
        reps.append(x)
        while orbits[current] == -1:
            orbits[current], signs[current] = label, sign
            current, sign = double[current], -sign
        if orbits[current] != label or signs[current] != sign:
            raise ValueError("doubling cycle has inconsistent signs")
    if not np.array_equal(orbits[inverse], orbits) or not np.array_equal(signs[inverse], -signs):
        raise ValueError("doubling cycle and inversion disagree")
    return coords, dims, orbits, signs, np.asarray(reps)


def forms(coords, dims, orbits, signs, representatives):
    width = len(representatives)
    result = []
    nonzero = np.arange(1, len(orbits))
    for x in representatives:
        shifted = np.ravel_multi_index(((coords[nonzero] + coords[x]) % dims).T, dims)
        keep = shifted != 0
        first, second = nonzero[keep], shifted[keep]
        counts = np.zeros((width, width), dtype=np.int64)
        np.add.at(counts, (orbits[first], orbits[second]), signs[first] * signs[second])
        result.append(counts)
    return result


def enumerate_signs(by_shift, stop):
    width = len(by_shift)
    # Changing every sign preserves every autocorrelation.
    count = 1 << (width - 1)
    positions = np.arange(width)
    for start in range(0, count, 4096):
        if stop():
            return {"status": "UNKNOWN", "masks_checked": start, "mask_domain_size": count}
        masks = np.arange(start, min(start + 4096, count), dtype=np.int64) << 1
        for corr in by_shift:
            if not len(masks):
                break
            words = words_for(masks, positions).astype(np.int64)
            values = np.sum((words @ corr) * words, axis=1)
            masks = masks[(values + 1) % MODULUS == 0]
        if len(masks):
            return {"status": "CORRELATION_MATCH", "mask": int(masks[0]), "mask_domain_size": count}
    return {"status": "EXCLUDED", "masks_checked": count, "mask_domain_size": count}


def solve_signs(by_shift, seconds, seed, stop_file):
    width = len(by_shift)
    model = cp_model.CpModel()
    bits = [model.new_bool_var(f"sign_{i}") for i in range(width)]
    model.add(bits[0] == 0)
    pairs = {}
    period = MODULUS // 2
    for shift, corr in enumerate(by_shift):
        weights = corr + corr.T
        left, right = np.nonzero(np.triu(weights, k=1))
        coefficients = [int(weights[i, j]) for i, j in zip(left, right, strict=True)]
        variables = []
        for i, j in zip(left, right, strict=True):
            if (i, j) not in pairs:
                bit = model.new_bool_var(f"diff_{i}_{j}")
                model.add_bool_xor([bits[i], bits[j], bit.Not()])
                pairs[i, j] = bit
            variables.append(pairs[i, j])
        target = ((int(corr.sum()) + 1) // 2) % period
        lower = sum(c for c in coefficients if c < 0)
        upper = sum(c for c in coefficients if c > 0)
        if (lower - target + period - 1) // period > (upper - target) // period:
            return {"status": "EXCLUDED", "reason": "unattainable_shift_residue", "elapsed_seconds": 0}
        multiple = model.new_int_var((lower - target + period - 1) // period,
                                     (upper - target) // period, f"period_{shift}")
        model.add(cp_model.LinearExpr.weighted_sum(variables, coefficients) == target + period * multiple)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.random_seed = seed
    solver.parameters.num_workers = 1
    if stop_file.exists():
        return {"status": "UNKNOWN", "elapsed_seconds": 0}
    finished = Event()
    Thread(target=watch, args=(stop_file, solver, finished), daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        finished.set()
    if status == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    result = {"status": solver.status_name(status), "elapsed_seconds": solver.wall_time,
              "conflicts": solver.num_conflicts}
    if status == cp_model.INFEASIBLE:
        result["status"] = "EXCLUDED"
    elif status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        result.update(status="CORRELATION_MATCH", mask=sum(solver.value(bit) << i for i, bit in enumerate(bits)))
    return result


def verify(group, mask):
    coords, dims, orbits, signs, representatives = assign_doubling_orbits(group)
    if not 0 <= mask < 1 << len(representatives):
        raise ValueError("mask outside the doubling orbit domain")
    word = np.empty(len(coords), dtype=np.int8)
    word[0], word[1:] = 0, words_for([mask], orbits[1:])[0] * signs[1:]
    if word.sum():
        raise ValueError("skew word has a nonzero line sum")
    # Each power of doubling changes the two factors in a correlation by the same sign.
    structured = {}
    for side, orientation in (("rows", 1), ("columns", -1)):
        for x in representatives:
            points = np.ravel_multi_index(((coords + orientation * coords[x]) % dims).T, group)
            if (1 + np.dot(word.astype(np.int64), word[points])) % MODULUS:
                raise ValueError(f"the {side} Gram fails at shift {x}")
        structured[side] = {"nonzero_shifts": len(word) - 1, "checked_orbits": len(representatives),
                            "line_sum": 0, "mod512": True}
    result = {"structured_gram": structured}
    if len(word) + 1 <= 12000:
        plus, inverse = group_tables(group)
        full = np.eye(len(word) + 1, dtype=np.int8)
        full[0, 1:], full[1:, 0] = 1, -1
        full[1:, 1:] += word[plus[inverse]]
        result["full_matrix"] = check_matrix(full)
        if not all(result["full_matrix"][side]["mod512"] for side in ("rows", "columns")):
            raise ValueError("the full skew matrix fails a Gram check")
    return result


def search(order, group, seconds, seed, stop_file):
    q = order - 1
    if order % 8 != 4 or prod(group) != q:
        raise ValueError("invalid group order for a skew modular core")
    result = {"order": order, "core_order": q, "group": list(group), "modulus": MODULUS,
              "seconds_limit": seconds, "random_seed": seed}
    if obstruction := doubling_obstruction(q):
        return {**result, "status": "EXCLUDED_BY_DOUBLING", "obstruction": obstruction,
                "rows": "EXCLUDED", "columns": "EXCLUDED"}
    partition = assign_doubling_orbits(group)
    width = len(partition[-1])
    result["nonzero_doubling_orbits"] = width
    if width > 100:
        return {**result, "status": "NOT_ENUMERATED"}
    by_shift = forms(*partition)
    if width <= 20:
        result.update(method="enumeration", **enumerate_signs(by_shift, stop_file.exists))
    else:
        result.update(method="CP-SAT", **solve_signs(by_shift, seconds, seed, stop_file))
    if result["status"] == "EXCLUDED":
        result["rows"] = result["columns"] = "EXCLUDED"
    return result


def screen(csv_path):
    with csv_path.open(newline="", encoding="utf-8") as stream:
        for base in csv.DictReader(stream):
            if base["status"] not in ("unresolved", "witness_mod256"):
                continue
            order = int(base["order"])
            obstruction = doubling_obstruction(order - 1)
            if obstruction is not None:
                yield {"order": order, "core_order": order - 1, "modulus": MODULUS,
                       "status": "EXCLUDED_BY_DOUBLING", "obstruction": obstruction,
                       "rows": "EXCLUDED", "columns": "EXCLUDED"}
            else:
                for group in abelian_groups(order - 1):
                    width = len(assign_doubling_orbits(group)[-1])
                    yield {"order": order, "group": list(group), "modulus": MODULUS,
                           "status": "ELIGIBLE", "nonzero_doubling_orbits": width}


def primitive_two(prime):
    power = 1
    for step in range(1, prime):
        power = 2 * power % prime
        if power == 1:
            return step == prime - 1
    return False


def fibre_weights(orbits, signs, selection, width):
    return np.abs(np.bincount(orbits[selection], weights=signs[selection], minlength=width).astype(np.int64))


def signed_sums(weights):
    sums = {0}
    for weight in weights:
        if weight:
            sums = {s + sign * int(weight) for s in sums for sign in (-1, 1)}
    return sums


def plane_projection_8108(coords, orbits, signs, width):
    # In F_11^2 each nonzero line has one representative. On that line the
    # compressed word is the representative's amplitude times the quadratic character.
    representatives = [(1, a) for a in range(11)] + [(0, 1)]
    expected_weights = [1, 33, 33]
    for rep in representatives:
        chosen = np.all(coords[:, :2] == rep, axis=1)
        weights = fibre_weights(orbits, signs, chosen, width)
        if sorted(weights[weights != 0]) != expected_weights:
            raise ValueError("unexpected 67-point fibre weights")
    amplitudes = signed_sums(expected_weights)
    decompositions = {(c, e) for c in (-1, 0, 1) for e in (-1, 1)}
    if amplitudes != {66 * c + e for c, e in decompositions} or not primitive_two(11):
        raise ValueError("unexpected 11-point line amplitudes")
    # Every direction omits one line and uses the other eleven amplitudes with
    # coefficients ±1. If their coarse sum is always even, all twelve coarse
    # coefficients have the same parity. Eleven odd coefficients sum to an odd
    # number, and twelve even coefficients would all be zero.
    coarse_sums = {c for c in range(-11, 12)
                   if any(((66*c + e)**2 - 737) % MODULUS == 0 for e in range(-11, 12, 2))}
    if not coarse_sums or any(c == 0 or c % 2 for c in coarse_sums):
        raise ValueError("the parity contradiction did not reproduce")
    return {"method": "projective_line_parity", "plane_order": 121, "line_count": 12,
            "fibre_weights": expected_weights, "coarse_sums": sorted(coarse_sums),
            "quotient_order": 11, "required_square_mod512": 737 % MODULUS}


def projection_screen(csv_path):
    for case in screen(csv_path):
        if case["status"] != "ELIGIBLE":
            continue
        group = tuple(case["group"])
        coords, _, orbits, signs, reps = assign_doubling_orbits(group)
        q, width = prod(group), len(reps)
        obstruction = None
        for axis, length in enumerate(group):
            prime, _ = factorization(length)[0]
            if not primitive_two(prime):
                continue
            chosen = coords[:, axis] % prime == 1
            weights = fibre_weights(orbits, signs, chosen, width)
            sums = signed_sums(weights)
            # The projected sequence is a scalar times the quadratic word.
            if all((amplitude**2 - q//prime) % MODULUS for amplitude in sums):
                obstruction = {"method": "prime_quotient_square", "quotient_order": prime, "axis": axis,
                               "kernel_order": q//prime, "required_square_mod512": (q//prime) % MODULUS,
                               "nonzero_fibre_weights": sorted(weights[weights != 0].tolist()),
                               "fibre_sum_count": len(sums)}
                break
        if obstruction is None and group == (11, 11, 67):
            obstruction = plane_projection_8108(coords, orbits, signs, width)
        if obstruction:
            yield {**case, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
                   **obstruction}
        else:
            yield {**case, "status": "NOT_EXCLUDED_BY_PROJECTION"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int)
    parser.add_argument("--group", nargs="+", type=int)
    parser.add_argument("--seconds", type=float, default=120)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--screen", type=Path)
    parser.add_argument("--project", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        receipt = json.loads(args.replay.read_bytes())
        recovered = verify(tuple(receipt["group"]), receipt["mask"])
        if any(receipt[key] != value for key, value in recovered.items()):
            raise ValueError("stored skew core differs from replay")
        print(json.dumps(recovered))
        return
    if args.output is None:
        parser.error("supply an output path")
    if args.project:
        result = list(projection_screen(args.project))
    elif args.screen:
        result = list(screen(args.screen))
    else:
        if None in (args.order, args.group, args.stop_file):
            parser.error("supply a target order, group and stop file")
        result = search(args.order, tuple(args.group), args.seconds, args.random_seed, args.stop_file)
        if result["status"] == "CORRELATION_MATCH":
            args.output.with_suffix(".candidate.json").write_text(json.dumps(result) + "\n", encoding="utf-8")
            result.update(verify(tuple(args.group), result["mask"]), status="PROVED")
    temp = args.output.with_suffix(".tmp")
    temp.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    temp.replace(args.output)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
