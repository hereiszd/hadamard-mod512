"""Use conference patches and pairs of signed impulses in ordinary Hadamard seeds."""

import argparse
import json
from pathlib import Path

import numpy as np

from build_controls import check_matrix, gos_array, inflate
from replay_conference_patches import (check_patch_grams, make_patch, patch_specification, patch_words,
                                      replay_patch_blocks, replay_patch_side)
from replay_direct_inflations import check_patch_grams as check_gs_grams
from replay_direct_inflations import seed_descriptor, seed_grams, seed_rows
from replay_octonion_conference import coefficients


RECEIPT = Path("results/realified_inflation_witnesses.json")
REALIFICATION = np.array([[1, 1], [1, -1]], dtype=np.int8)


def cross_structure(spec, impulse_pair=False):
    """Return the required origin signs and differences from constant blocks."""
    _, words = patch_words(spec)
    p, h = spec["p"], len(words)
    shifts = spec.get("shifts", [0]*h)
    if len(shifts) != h or any(not 0 <= shift < p for shift in shifts):
        raise ValueError("invalid group shifts")
    if not np.all(words[np.arange(h), shifts] == 1):
        raise ValueError("the shifted words do not preserve the origin signs")
    if h == 8:
        basis = coefficients()
    elif h in (2, 4):
        basis = np.stack([gos_array(word[:, None], np.zeros((1, 1), dtype=int), np.zeros(1, dtype=int))
                          for word in np.eye(h, dtype=np.int8)])
    elif h == 1:
        basis = np.ones((1, 1, 1), dtype=np.int8)
    else:
        raise ValueError("the conference patch has an unsupported width")
    active = np.any(basis[np.ptp(words, axis=1) != 0], axis=0)
    cross_signs = basis.sum(axis=0) * active
    deltas = words.sum(axis=1) - p
    cross_correction = np.einsum("w,wij->ij", deltas, basis)
    if not impulse_pair:
        cross_signs = np.kron(REALIFICATION, cross_signs)
        cross_correction = np.kron(REALIFICATION, cross_correction)
    width = len(cross_signs)
    target = np.zeros((2*width, 2*width), dtype=np.int8)
    correction = np.zeros_like(target, dtype=np.int64)
    target[:width, width:] = cross_signs
    target[width:, :width] = cross_signs.T
    correction[:width, width:] = cross_correction
    correction[width:, :width] = cross_correction.T
    locations = np.arange(h)
    if impulse_pair:
        target[locations, locations] = 1
        target[h+locations, h+locations] = -1
    else:
        target[locations, h+locations] = -1
        target[h+locations, locations] = -1
        target[2*h+locations, 2*h+locations] = 1
        target[3*h+locations, 3*h+locations] = -1
    correction[:width, :width] = -2*(p-1)*target[:width, :width].astype(np.int64)
    correction[width:, width:] = -2*(p-1)*target[width:, width:].astype(np.int64)
    return target, correction


def find_corner(order, source, target, attempts=4096):
    width = len(target)
    rng = np.random.default_rng(order+width)
    for _ in range(attempts):
        rows = rng.choice(order, size=width, replace=False)
        patterns = seed_rows(order, source, rows)
        matches = []
        for pattern in target.T:
            required = np.flatnonzero(pattern)
            probes = patterns[required] * pattern[required, None]
            matches.append(np.flatnonzero(np.all(probes == probes[0], axis=0)).tolist())
        occupied = set()
        columns = [-1]*width
        for j in sorted(range(width), key=lambda k: len(matches[k])):
            col = next((i for i in matches[j] if i not in occupied), None)
            if col is None:
                break
            columns[j] = col
            occupied.add(col)
        else:
            first = np.argmax(target != 0, axis=0)
            signs = patterns[first, columns] * target[first, np.arange(width)]
            return {"rows": rows.tolist(), "columns": columns, "column_signs": signs.tolist()}
    raise ValueError(f"no compatible width-{width} corner in the sampled order-{order} rows")


def seed_corner(order, source, location, target):
    rows, cols, signs = (location[key] for key in ("rows", "columns", "column_signs"))
    width = len(target)
    if (len(rows) != width or len(cols) != width or len(signs) != width
            or len(set(rows)) != width or len(set(cols)) != width
            or min(rows+cols) < 0 or max(rows+cols) >= order or any(s not in (-1, 1) for s in signs)):
        raise ValueError("invalid seed corner coordinates")
    actual = seed_rows(order, source, np.array(rows))[:, cols] * signs
    required = target != 0
    if not np.array_equal(actual[required], target[required]):
        raise ValueError("the seed corner differs at a nonconstant block")
    return actual


def patch_matrix(corner, template, target, p, impulse_pair=False):
    h = len(template)//p
    width = len(corner)//2
    cross = template if impulse_pair else np.kron(REALIFICATION, template)
    expanded = np.repeat(np.repeat(corner, p, axis=0), p, axis=1).astype(np.int8)
    blocks = expanded.reshape(2*width, p, 2*width, p).transpose(0, 2, 1, 3)
    cross_blocks = cross.reshape(width, p, width, p).transpose(0, 2, 1, 3)
    selected = target[:width, width:] != 0
    blocks[:width, width:][selected] = cross_blocks[selected]
    blocks[width:, :width][selected.T] = cross_blocks.transpose(1, 0, 3, 2)[selected.T]
    impulse = np.ones((p, p), dtype=np.int8) - 2*np.eye(p, dtype=np.int8)
    for i in range(h):
        if impulse_pair:
            blocks[i, i], blocks[h+i, h+i] = -impulse, impulse
        else:
            blocks[i, h+i] = blocks[h+i, i] = impulse
            blocks[2*h+i, 2*h+i] = -impulse
            blocks[3*h+i, 3*h+i] = impulse
    return expanded


def replay(case):
    s, p, source, spec = case["seed_order"], case["patch"]["p"], case["seed"], case["patch"]
    h = len(spec["masks"])
    impulse_pair = case.get("impulse_pair", False)
    width = (2 if impulse_pair else 4)*h
    if s % 8 != 4 or p <= 1 or p % 256 != 1 or case["order"] != s + width*(p-1):
        raise ValueError("incompatible realified-inflation dimensions")
    seed = seed_grams(s, source)
    target, correction = cross_structure(spec, impulse_pair)
    seed_corner(s, source, case["corner"], target)
    layout = patch_specification(spec)
    if impulse_pair:
        _, proof = check_gs_grams(layout, (s-4) % 512)
        proof_name = "goethals_seidel_patch"
    else:
        _, proof = check_patch_grams(layout, (s//2-1) % 256)
        proof_name = "conference_patch"
    report = {"modulus": 512, "constrained_positions": int(np.count_nonzero(target))}
    for side, oriented in (("rows", correction), ("columns", correction.T)):
        if np.any(oriented % 256) or np.any(oriented.sum(axis=1) % 512):
            raise ValueError(f"the {side} constant-coordinate Gram condition failed")
        report[side] = {**seed[side], proof_name: proof[side],
                        "constant_coordinate_gram_mod512": True, "mod512": True}
    if literal := case.get(f"literal_{proof_name}"):
        plus, diff, raw, corner, _ = make_patch(spec)
        for side, array, angle in (("rows", raw, corner), ("columns", raw.T, corner.T)):
            independent = (replay_patch_blocks(array, plus, diff, angle, (s-4) % 512, 512)
                           if impulse_pair else replay_patch_side(array, plus, diff, angle, (s//2-1) % 256))
            if independent != literal[side]:
                raise ValueError(f"the literal {side} Gram receipt differs")
    # On zero-sum coordinates the first layout is the realification of
    # [-I B; B.T I]. The impulse-pair layout is [2I B; B.T -2I].
    return report


def full_replay(case):
    replay(case)
    s, source, spec, corner = (case[k] for k in ("seed_order", "seed", "patch", "corner"))
    p = spec["p"]
    impulse_pair = case.get("impulse_pair", False)
    target, _ = cross_structure(spec, impulse_pair)
    _, _, template, _, _ = make_patch(spec)
    rows, cols = (corner[k] for k in ("rows", "columns"))
    row_order = rows + sorted(set(range(s)) - set(rows))
    col_order = cols + sorted(set(range(s)) - set(cols))
    original = seed_rows(s, source, np.array(row_order))[:, col_order].astype(np.int8)
    original[:, :len(cols)] *= np.array(corner["column_signs"], dtype=np.int8)
    replacement = patch_matrix(original[:len(rows), :len(cols)], template, target, p, impulse_pair)
    report = check_matrix(inflate(original, replacement, p, len(rows)))
    if report["order"] != case["order"] or not all(report[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("the assembled sign matrix failed its two-sided check")
    return report


def candidate(order, spec, attempts, impulse_pair=False):
    spec = json.loads(patch_specification(spec))
    _, words = patch_words(spec)
    p, h = spec["p"], len(words)
    if "shifts" not in spec:
        shifts = [int(np.flatnonzero(word == 1)[0]) for word in words]
        if any(shifts):
            spec["shifts"] = shifts
        elif h < 8 and spec.get("coset_indices"):
            spec["factor_replay"] = True
    s = order - (2 if impulse_pair else 4)*h*(p-1)
    source = seed_descriptor(s)
    if source is None:
        raise ValueError(f"no ordinary seed builder for order {s}")
    target, correction = cross_structure(spec, impulse_pair)
    if np.any(correction % 256):
        raise ValueError("the patch does not preserve the seed corner modulo 256")
    case = {"order": order, "seed_order": s, "seed": source, "patch": spec,
            "corner": find_corner(s, source, target, attempts)}
    if impulse_pair:
        case["impulse_pair"] = True
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--full", type=int)
    args = parser.parse_args()
    cases = json.loads(args.receipt.read_bytes())
    if args.full is not None:
        case = next(case for case in cases if case["order"] == args.full)
        report = full_replay(case)
        if "full_matrix" in case and case["full_matrix"] != report:
            raise ValueError(f"the assembled replay differs at order {case['order']}")
        print(json.dumps(report))
        return
    for case in cases:
        if replay(case) != case["structured_gram"]:
            raise ValueError(f"the structural replay differs at order {case['order']}")
    print(json.dumps({"orders": [case["order"] for case in cases], "rows": True, "columns": True}))


if __name__ == "__main__":
    main()
