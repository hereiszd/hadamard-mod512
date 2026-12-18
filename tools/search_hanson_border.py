"""Reuse width-12, width-20 and width-28 borders modulo 512."""

import argparse
import json
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, gos_array
from replay_conference_factors import product_labels
from search_2876 import group_tables, words_for
from search_bordered_cosets import partition as field_partition
from search_bordered_cosets import shift_quadratic, terms_by_shift
from search_quadratic_translate_gs import partition as translated_partition
from search_split_fibre import watch


SOURCE = Path("data/sources/hanson/VERIFIED_2396_SOLUTION.json")
SOURCE_SHA256 = "2f37856b2ffb4d599875c4f840ab9ffeffce954d5bf9b692ccff79a3a2357d15"
TABLE_A2 = Path("data/sources/wide_borders.json")
TABLE_A2_SHA256 = "585d38c51a7a47d5729269d94f5b796ca6df2e176f35b5556df71a737474521c"
QUOTIENT = (2, 3)
MODULUS = 512


def array(words, plus, inverse):
    """Use the sign convention of the public certificate."""
    signs = np.asarray([[1], [-1], [-1], [-1]], dtype=words.dtype)
    return gos_array(words * signs, plus[inverse], inverse)


def compress(words, cosets, size):
    return np.stack([words[:, cosets == i].sum(axis=1) for i in range(size)], axis=1)


def read_hanson():
    raw = SOURCE.read_bytes()
    if sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("unexpected public certificate digest")
    cert = json.loads(raw)
    group = tuple(cert["dims"])
    coords = np.indices(group).reshape(len(group), -1)
    cosets = 3 * coords[0] + coords[2] % 3
    if group != (2, 3, 9, 11) or not np.array_equal(cosets, cert["coset_ids"]):
        raise ValueError("unexpected quotient map in the public certificate")
    words = np.array([cert[name] for name in "XYZW"], dtype=np.int8)
    blocks = tuple(np.array(cert[name], dtype=np.int64) for name in "KEF")
    return QUOTIENT, group, cosets, words, blocks, SOURCE_SHA256


def decode_hex(rows, size):
    return np.stack([1 - 2 * np.unpackbits(np.frombuffer(bytes.fromhex(row + "0" * (len(row) % 2)),
                                                        dtype=np.uint8))[:size].astype(np.int8)
                     for row in rows])


def read_table_frame(order):
    raw = TABLE_A2.read_bytes()
    if sha256(raw).hexdigest() != TABLE_A2_SHA256:
        raise ValueError("unexpected digest for the Appendix A2 data")
    frame = next(frame for frame in json.loads(raw)["frames"] if frame["order"] == order)
    group, quotient = tuple(frame["group"]), tuple(frame["quotient"])
    coords = np.indices(group).reshape(len(group), -1)
    moduli = np.array(quotient)[:, None]
    cosets = np.ravel_multi_index(coords[:len(quotient)] % moduli, quotient)
    k = prod(quotient)
    words = decode_hex(frame["words"], prod(group))
    top = decode_hex(frame["top_rows"], 4 * k).astype(np.int64)
    left = decode_hex(frame["left_columns"], 4 * k).T.astype(np.int64)
    plus, inverse = group_tables(quotient)
    compressed_core = array(compress(words, cosets, k), plus, inverse)
    scaled_corner = -top @ compressed_core.T @ left
    if np.any(scaled_corner % (4 * k)):
        raise ValueError("the published frame has a nonintegral corner")
    return quotient, group, cosets, words, (scaled_corner // (4 * k), top, left), TABLE_A2_SHA256


def read_border(order):
    quotient, group, cosets, words, blocks, digest = read_hanson() if order == 2396 else read_table_frame(order)
    k, (corner, top, left) = prod(quotient), blocks
    border = 4 * (k - 1)
    if 4 * prod(group) + border != order or any(not np.isin(block, (-1, 1)).all() for block in blocks):
        raise ValueError("invalid dimensions or signs in the border data")
    corner_target = border * np.eye(border, dtype=np.int64)
    border_target = 4 * k * np.eye(border, dtype=np.int64)
    constants = np.kron(np.eye(4, dtype=np.int64), np.ones((k, 1), dtype=np.int64))
    projection = 4 * k * np.eye(4 * k, dtype=np.int64) - 4 * (constants @ constants.T)
    checks = (
        (corner @ corner.T, corner_target), (corner.T @ corner, corner_target),
        (top @ top.T, border_target), (left.T @ left, border_target),
        (top.T @ top, projection), (left @ left.T, projection),
    )
    if any(not np.array_equal(actual, expected) for actual, expected in checks):
        raise ValueError("a row or column border identity fails")
    if np.any(top @ constants) or np.any(left.T @ constants):
        raise ValueError("border incidence does not annihilate constants")
    compressed = compress(words, cosets, k)
    check_compressed(compressed, blocks, quotient, len(cosets) // k, modulus=None)
    return quotient, group, cosets, words, blocks, compressed, digest


def check_compressed(compressed, blocks, quotient, size, modulus):
    corner, top, left = blocks
    k = prod(quotient)
    constants = np.kron(np.eye(4, dtype=np.int64), np.ones((k, 1), dtype=np.int64))
    plus, inverse = group_tables(quotient)
    core = array(compressed, plus, inverse)
    target = (4 * (k - 1) * np.eye(4 * k, dtype=np.int64)
              + 4 * size * (constants @ constants.T))
    errors = (core @ top.T + left @ corner.T, core.T @ left + top.T @ corner,
              core @ core.T - target, core.T @ core - target)
    if any(np.any(error if modulus is None else error % modulus) for error in errors):
        raise ValueError("a compressed row or column identity fails")


def verify_matrix(words, group, cosets, blocks, quotient, modulus=MODULUS):
    k, v = prod(quotient), prod(group)
    plus, inverse = group_tables(group)
    expected = 4 - 4 * k * (cosets == 0).astype(np.int64)
    expected[0] = 4 * v
    for side, shifts in (("rows", plus), ("columns", plus[inverse])):
        for start in range(0, v, 64):
            sample = slice(start, start + 64)
            correlations = np.einsum("ksx,kx->s", words[:, shifts[sample]], words, dtype=np.int64)
            error = correlations - expected[sample]
            if np.any(error if modulus is None else error % modulus):
                raise ValueError(f"nonzero correlation error for {side}")
    check_compressed(compress(words, cosets, k), blocks, quotient, v // k, modulus)
    corner, top, left = (block.astype(np.int8) for block in blocks)
    fibres = (k * np.arange(4)[:, None] + cosets[None, :]).ravel()
    full = np.block([[corner, top[:, fibres]], [left[fibres, :], array(words, plus, inverse)]])
    report = check_matrix(full)
    for side in ("rows", "columns"):
        if not report[side]["mod512"] or (modulus is None and report[side]["gcd"]):
            raise ValueError(f"full matrix Gram fails for {side}")
    return report


def partition(fields, indices, quotient, split=(), inner_binary=0, anchors=()):
    if anchors:
        if not fields or indices[-1] != 2 or split:
            raise ValueError("quadratic-character anchors require index two on the last prime field")
        group, prefix = product_labels(fields[:-1], indices[:-1])
        last = translated_partition(fields[-1], anchors)
        inner = (int(last.max()+1) * prefix[:, None] + last[None, :]).ravel()
        group = (*group, fields[-1])
    elif split:
        (_, *group), inner = field_partition(1, fields, indices, split, False)
    else:
        group, inner = product_labels(fields, indices)
    if inner_binary:
        width = int(inner.max()) + 1
        inner = (np.arange(1 << inner_binary)[:, None] * width + inner[None, :]).ravel()
        group = (2,) * inner_binary + tuple(group)
    size = len(inner)
    width = int(inner.max()) + 1
    k = prod(quotient)
    cosets = np.repeat(np.arange(k), size)
    return (*quotient, *group), cosets, (width * cosets + np.tile(inner, k)), np.bincount(inner)


def possible_adjustments(compressed, weights):
    populations = 1
    for weight in weights:
        populations |= populations << int(weight)
    size = int(weights.sum())
    sums = [size - 2 * p for p in range(size + 1) if populations >> p & 1]
    return [tuple(sorted(set.intersection(*({s - int(c) for s in sums} for c in word))))
            for word in compressed]


def mismatch_forms(cosets, labels, plus, coarse=None, orbit_size=1):
    forms = {}
    orbit_forms = {}
    k = int(cosets.max()) + 1
    size = len(cosets) // k
    width = int(labels.max()) + 1
    cases = (terms_by_shift(labels, plus).items() if coarse is None else
             ((shift_quadratic(labels, points, width), s) for s, points in enumerate(plus[1:], 1)))
    for terms, shift in cases:
        coeffs = tuple((i, j, weight) for i, j, weight in terms if i != j)
        period = (MODULUS // 2) * (orbit_size if shift % size == 0 else 1)
        target = (2 * len(cosets) - 2 + 2 * k * int(cosets[shift] == 0)) % period
        old_target, _, old_period = forms.setdefault(coeffs, (target, shift, period))
        if (target - old_target) % min(period, old_period):
            return None, []
        if period > old_period:
            forms[coeffs] = target, shift, period
        if coarse is not None:
            orbit_forms.setdefault(int(coarse[shift]), {})[coeffs] = None
    return forms, [tuple(group) for group in orbit_forms.values() if len(group) > 1]


def norm_compatible(compressed, offsets, order, period):
    k = compressed.shape[1]
    residues = [{d: (int(row.sum()) + k*d)**2 % period for d in domain}
                for row, domain in zip(compressed, offsets, strict=True)]
    first, second, third, fourth = residues
    pair_left = {(a+b) % period for a,b in product(first.values(), second.values())}
    match = pair_left.intersection((order-a-b) % period for a,b in product(third.values(), fourth.values()))
    allowed = [set() for _ in range(4)]
    for first_offset, second_offset in product(first, second):
        if (first[first_offset] + second[second_offset]) % period in match:
            allowed[0].add(first_offset)
            allowed[1].add(second_offset)
    for third_offset, fourth_offset in product(third, fourth):
        if (order - third[third_offset] - fourth[fourth_offset]) % period in match:
            allowed[2].add(third_offset)
            allowed[3].add(fourth_offset)
    return [tuple(sorted(values)) for values in allowed]


def support_model(compressed, adjustments, weights, forms, order, norm_period, equal_forms):
    model = cp_model.CpModel()
    inner_width = len(weights)
    k = compressed.shape[1]
    width = k * inner_width
    size = int(weights.sum())
    choices = [[model.new_bool_var(f"word_{w}_{j}") for j in range(width)] for w in range(4)]
    squares = []
    for w, (baseline, offsets, word) in enumerate(zip(compressed, adjustments, choices, strict=True)):
        offset = model.new_int_var_from_domain(cp_model.Domain.from_values(offsets), f"offset_{w}")
        for i, value in enumerate(baseline):
            weight = cp_model.LinearExpr.weighted_sum(word[i*inner_width:(i+1)*inner_width], weights.tolist())
            model.add(2 * weight + offset == size - int(value))
        norm = model.new_int_var(0, norm_period - 1, f"word_square_{w}")
        model.add_allowed_assignments([offset, norm], [
            (d, (int(baseline.sum()) + k * d)**2 % norm_period) for d in offsets
        ])
        squares.append(norm)
    model.add(sum(squares) == order % norm_period + norm_period * model.new_int_var(0, 3, "line_norm_step"))

    pairs = sorted({(j, k) for form in forms for j, k, _ in form})
    differences = []
    for w, word in enumerate(choices):
        values = {}
        for j, k in pairs:
            bit = model.new_bool_var(f"word_{w}_difference_{j}_{k}")
            model.add_bool_xor([word[j], word[k], bit.Not()])
            values[j, k] = bit
        differences.append(values)
    expressions = {}
    for form, (target, shift, period) in forms.items():
        variables = [values[j, k] for values in differences for j, k, _ in form]
        coefficients = [weight for _, _, weight in form] * len(choices)
        maximum = sum(coefficients)
        if maximum < target:
            model.add_bool_or([])
            return model, choices
        step = model.new_int_var(0, (maximum - target) // period, f"distance_step_{shift}")
        expressions[form] = cp_model.LinearExpr.weighted_sum(variables, coefficients)
        model.add(expressions[form] == target + period * step)
    for group in equal_forms:
        root = expressions[group[0]]
        for form in group[1:]:
            model.add(expressions[form] == root)
    return model, choices


def replay(receipt):
    quotient, _, _, _, blocks, baseline, digest = read_border(receipt.get("frame_order", 2396))
    group, cosets, labels, _ = partition(receipt["fields"], receipt["indices"], quotient,
                                        receipt.get("split", ()), receipt.get("inner_binary", 0),
                                        receipt.get("anchors", ()))
    border = blocks[0].shape[0]
    if (list(group) != receipt["group"] or 4 * len(cosets) + border != receipt["order"]
            or digest != receipt["border_source_sha256"]):
        raise ValueError("search group disagrees with the receipt")
    masks = receipt["masks"]
    if len(masks) != 4 or any(not 0 <= m < 1 << (int(labels.max()) + 1) for m in masks):
        raise ValueError("a word mask lies outside the search partition")
    words = words_for(masks, labels).astype(np.int8)
    compressed = compress(words, cosets, prod(quotient))
    shifts = compressed - baseline
    if np.any(shifts != shifts[:, :1]):
        raise ValueError("the words do not belong to the fixed-border compression")
    return {"offsets": shifts[:, 0].tolist(), "compressed_words": compressed.tolist(),
            "full_matrix": verify_matrix(words, group, cosets, blocks, quotient)}


def search(args):
    quotient, _, _, _, blocks, compressed, digest = read_border(args.frame)
    split = getattr(args, "split", ())
    inner_binary = getattr(args, "inner_binary", 0)
    anchors = getattr(args, "anchors", ())
    group, cosets, labels, weights = partition(args.fields, args.indices, quotient, split, inner_binary, anchors)
    border = blocks[0].shape[0]
    order = 4 * len(cosets) + border
    if order != args.order:
        raise ValueError("target and bordered group orders differ")
    plus, _ = group_tables(group)
    k = prod(quotient)
    orbit_size, norm_period, coarse = 1, MODULUS, None
    # Changing up to 63 signs produces a difference below 512 between the
    # correlations at two shifts in the same old orbit. They were congruent
    # modulo 512, so the new correlations must still agree exactly.
    if split and not inner_binary and len(args.fields) == 1 and 4 * k * len(split) <= 63:
        orbit_size = (args.fields[0] - 1) // args.indices[0]
        norm_period *= k * orbit_size
        _, _, coarse, _ = partition(args.fields, args.indices, quotient)
    forms, equal_forms = mismatch_forms(cosets, labels, plus, coarse, orbit_size)
    options = possible_adjustments(compressed, weights)
    receipt = {"order": order, "group": list(group), "modulus": MODULUS, "border": border,
               "frame_order": args.frame, "quotient": list(quotient),
               "fields": args.fields, "indices": args.indices, "border_source_sha256": digest,
               "split": list(split), "inner_binary": inner_binary, "line_norm_modulus": norm_period,
               "refined_shift_orbits": len(equal_forms),
               "orbits_per_fibre": len(weights), "compressed_offset_counts": [len(o) for o in options],
               "nonzero_shift_forms": len(forms) if forms is not None else None,
               "seconds_limit": args.seconds, "random_seed": args.random_seed, "workers": 1}
    if anchors:
        receipt["anchors"] = list(anchors)
    if forms is None or not all(options):
        reason = "conflicting_shift_forms" if forms is None else "empty_fibre_sum_profile"
        return {**receipt, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
                "reason": reason, "elapsed_seconds": 0}
    options = norm_compatible(compressed, options, order, norm_period)
    receipt["norm_compatible_offset_counts"] = [len(o) for o in options]
    if not all(options):
        return {**receipt, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
                "reason": "empty_line_norm_profile", "elapsed_seconds": 0}
    model, choices = support_model(compressed, options, weights, forms, order, norm_period, equal_forms)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.random_seed = args.random_seed
    solver.parameters.num_workers = 1
    finished = Event()
    if args.stop_file.exists():
        return {**receipt, "status": "UNKNOWN", "elapsed_seconds": 0}
    Thread(target=watch, args=(args.stop_file, solver, finished), daemon=True).start()
    try:
        outcome = solver.solve(model)
    finally:
        finished.set()
    if outcome == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    status = solver.status_name(outcome)
    receipt.update(status=status, elapsed_seconds=solver.wall_time, conflicts=solver.num_conflicts)
    if status == "INFEASIBLE":
        receipt.update(rows="EXCLUDED", columns="EXCLUDED")
    if status in ("FEASIBLE", "OPTIMAL"):
        receipt["masks"] = [sum(solver.value(bit) << j for j, bit in enumerate(word)) for word in choices]
        args.output.with_suffix(".candidate.json").write_text(json.dumps(receipt) + "\n", encoding="utf-8")
        receipt.update(replay(receipt))
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--frame", type=int, choices=(1388, 1436, 1916, 2396), default=2396)
    parser.add_argument("--order", type=int)
    parser.add_argument("--fields", nargs="+", type=int)
    parser.add_argument("--indices", nargs="+", type=int)
    refinement = parser.add_mutually_exclusive_group()
    refinement.add_argument("--split", nargs="+", type=int, default=[])
    refinement.add_argument("--anchors", nargs="+", type=int, default=[])
    parser.add_argument("--inner-binary", type=int, default=0)
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int, default=0)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.control:
        quotient, group, cosets, words, blocks, compressed, digest = read_border(args.frame)
        report = verify_matrix(words, group, cosets, blocks, quotient, modulus=None)
        print(json.dumps({"source_sha256": digest, "compressed_words": compressed.tolist(),
                          "full_matrix": report}, indent=2))
        return
    if args.replay:
        receipt = json.loads(args.replay.read_bytes())
        verified = replay(receipt)
        if any(receipt[key] != value for key, value in verified.items()):
            raise ValueError("stored witness differs from replay")
        print(json.dumps(verified))
        return
    if (None in (args.order, args.fields, args.indices, args.seconds, args.stop_file, args.output)
            or len(args.fields) != len(args.indices) or args.seconds <= 0 or args.inner_binary < 0):
        parser.error("supply the group, time limit, stop file and receipt path")
    receipt = search(args)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
