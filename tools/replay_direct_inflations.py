"""Verify direct Hadamard inflations over factored additive groups."""

import argparse
import json
from functools import lru_cache
from itertools import chain
from pathlib import Path

import numpy as np

from build_controls import F2, F4, check_matrix, gos_array, inflate
from reduction import prime_power
from replay_conference_factors import patch_grams
from replay_conference_patches import patch_specification, patch_words, replay_patch_blocks
from replay_extension_conference import seed_grams as extension_grams, seed_rows as extension_rows
from replay_group_gs_seed import descriptor as gs_descriptor, gs_rows, seed_data as gs_data
from replay_marked_progressions import (paley_seed_grams, raster_receipts, seed_descriptor as ordinary_descriptor,
                                        seed_rows as ordinary_rows)
from replay_octonion_conference import coefficients, octonion_array, octonion_patch_grams
from search_2876 import group_tables


RECEIPT = Path("results/direct_inflation_witnesses.json")
CORNERS = {2: F2, 4: F4, 8: coefficients().sum(axis=0)}


def seed_descriptor(order):
    source = ordinary_descriptor(order)
    if source is not None:
        return source
    q = order//2-1
    if order % 4 == 0 and q % 4 == 1 and prime_power(q):
        return {"paley_extension": q}
    return gs_descriptor(order)


def seed_rows(order, source, rows):
    if "group_gs" in source:
        return gs_rows(order, source, rows)
    if "paley_extension" not in source:
        return ordinary_rows(order, source, rows)
    q = source["paley_extension"]
    locations = rows % (q+1)
    exterior = extension_rows(q, locations)
    diag = locations[:, None] == np.arange(q+1)
    above, below = exterior + diag, exterior - diag
    second = (rows > q)[:, None]
    return np.hstack((np.where(second, below, above), np.where(second, -above, below)))


def find_corner(order, source, width, occupied_rows=(), occupied_columns=()):
    target = CORNERS[width]
    wanted = (target * target[0]).T
    free_rows = np.array(sorted(set(range(order)) - set(occupied_rows)))
    free_cols = np.array(sorted(set(range(order)) - set(occupied_columns)))
    if min(len(free_rows), len(free_cols)) < width:
        raise ValueError("not enough unused seed rows or columns")
    rng = np.random.default_rng(order+width)
    attempts = 4096 if width == 8 else 256
    candidates = chain((free_rows[:width],), (rng.choice(free_rows, size=width, replace=False) for _ in range(attempts)))
    for rows in candidates:
        signs = seed_rows(order, source, rows)[:, free_cols]
        normalized = signs * signs[0]
        matches = [np.flatnonzero(np.all(normalized == pattern[:, None], axis=0)) for pattern in wanted]
        if all(len(positions) for positions in matches):
            cols = [int(positions[0]) for positions in matches]
            return {"rows": rows.tolist(), "columns": free_cols[cols].tolist(),
                    "column_signs": (signs[0, cols]*target[0]).tolist()}
    raise ValueError(f"no width-{width} corner was found in the seed of order {order}")


def seed_grams(s, source):
    if source is None or source != seed_descriptor(s):
        raise ValueError("the exact seed differs from the designated local source")
    if "paley_seed" in source:
        evidence = paley_seed_grams(*source["paley_seed"])
    elif "paley_extension" in source:
        evidence = extension_grams(source["paley_extension"])
    elif "group_gs" in source:
        values, _ = gs_data(s, source["group_gs"], source["sha256"])
        evidence = {side: {"seed_gram_exact": True, "seed_gs_shifts": values.shape[1]-1}
                    for side in ("rows", "columns")}
    else:
        if s == 2396:
            receipt = json.loads(Path("results/local_witnesses.json").read_bytes())[str(s)]
        else:
            receipt = raster_receipts()[str(s)]
        if receipt["matrix_sha256"] != source["matrix_seed"]["matrix_sha256"]:
            raise ValueError("the ordinary seed is different from the prior replay")
        evidence = {side: {"seed_exact_gcd": receipt[f"{side}_gcd"], "seed_gram_exact": True}
                    for side in ("rows", "columns")}
        if any(value["seed_exact_gcd"] for value in evidence.values()):
            raise ValueError("the prior seed replay is not exact on both sides")
    return evidence


def check_corner(s, source, h, corner):
    rows, cols, signs = (corner[key] for key in ("rows", "columns", "column_signs"))
    if (len(rows) != h or len(cols) != h or len(signs) != h or len(set(rows)) != h or len(set(cols)) != h
            or min(rows+cols) < 0 or max(rows+cols) >= s or any(x not in (-1,1) for x in signs)):
        raise ValueError("invalid direct-inflation corner coordinates")
    if not np.array_equal(seed_rows(s, source, np.array(rows))[:, cols] * signs, CORNERS[h]):
        raise ValueError("the exact seed does not contain the prescribed corner")


def checked_seed(case):
    s, p, h = case["seed_order"], case["p"], len(case["masks"])
    repetitions = case.get("repetitions", 1)
    if (s % 4 or p <= 1 or p % 256 != 1 or h not in CORNERS or type(repetitions) is not int
            or repetitions < 1 or case["order"] != s+repetitions*h*(p-1)):
        raise ValueError("incompatible direct inflation size or rank")
    source = case["seed"]
    evidence = seed_grams(s, source)
    check_corner(s, source, h, case["corner"])
    return evidence


def direct_patch_checks(case, s):
    return check_patch_grams(patch_specification(case), s % 512)


@lru_cache(maxsize=128)
def check_patch_grams(specification, s):
    case = json.loads(specification)
    h = len(case["masks"])
    if h == 8:
        return octonion_patch_grams(case, CORNERS[h], s, 512)
    if "coset_indices" in case:
        return patch_grams({**case, "shifts": []}, CORNERS[h], s, 512)
    group, words = patch_words(case)
    plus, inverse = group_tables(group)
    diff = plus[inverse]
    patch = gos_array(words, diff, inverse)
    return words.sum(axis=1).tolist(), {
        side: replay_patch_blocks(array, plus, diff, corner, s, 512)
        for side, array, corner in (("rows", patch, CORNERS[h]), ("columns", patch.T, CORNERS[h].T))
    }


def replay(case):
    seed = checked_seed(case)
    s, h = case["seed_order"], len(case["masks"])
    shifts = case.get("shifts", [0]*h)
    if len(shifts) != h or any(not 0 <= j < case["p"] for j in shifts):
        raise ValueError("invalid group shifts in the direct patch")
    if case.get("repetitions", 1) > 1:
        _, words = patch_words(case)
        if not np.all(words[np.arange(h), shifts] == 1):
            raise ValueError("the direct patch does not retain the reusable origin corner")
    sums, checks = direct_patch_checks(case, s)
    # The constant-coordinate Gram reduces to the seed Gram. Each repeated
    # class has size 1+256k, h is even, and the corrections divisible by 256
    # have even row and column sums after division by 256. The zero-sum
    # coordinates are acted on only by the replacement block.
    return {"modulus":512,"word_sums":sums.copy(),**{
        side: {**seed[side], **checks[side], "mod512":True} for side in ("rows", "columns")
    }}


def full_replay(case):
    replay(case)
    h, s, p = len(case["masks"]), case["seed_order"], case["p"]
    rows, cols, signs = (case["corner"][k] for k in ("rows", "columns", "column_signs"))
    row_order = rows + sorted(set(range(s)) - set(rows))
    col_order = cols + sorted(set(range(s)) - set(cols))
    exact = seed_rows(s, case["seed"], np.array(row_order))[:, col_order].astype(np.int8)
    exact[:, :h] *= np.array(signs, dtype=np.int8)
    group, words = patch_words(case)
    plus, inv = group_tables(group)
    if shifts := case.get("shifts"):
        words = words[np.arange(h)[:, None], plus[shifts]]
    witness = octonion_array(words, plus[inv], inv) if h == 8 else gos_array(words, plus[inv], inv)
    matrix = inflate(exact, witness, p, h)
    origins = list(range(0, h*p, p))
    for _ in range(1, case.get("repetitions", 1)):
        perm = origins + sorted(set(range(len(matrix))) - set(origins))
        matrix = inflate(matrix[np.ix_(perm, perm)], witness, p, h)
    assembled = check_matrix(matrix)
    if assembled["order"] != case["order"] or not all(assembled[k]["mod512"] for k in ("rows", "columns")):
        raise ValueError("the assembled direct-inflation matrix failed")
    return assembled


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--full", type=int)
    args = parser.parse_args()
    cases = json.loads(args.receipt.read_bytes())
    if args.full:
        print(json.dumps(full_replay(next(c for c in cases if c["order"] == args.full))))
        return
    for case in cases:
        if replay(case) != case["structured_gram"]:
            raise ValueError(f"the direct-inflation Gram differs at {case['order']}")
    print(json.dumps({"orders":[case["order"] for case in cases], "rows":True, "columns":True}))


if __name__ == "__main__":
    main()
