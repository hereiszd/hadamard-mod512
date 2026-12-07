"""Replay two-sided mod-512 certificates from replicated Paley conferences."""

import argparse
import json
from functools import lru_cache
from itertools import chain, combinations_with_replacement
from pathlib import Path

import numpy as np

from build_controls import F2, F4, gos_array
from replay_conference_factors import factored_grams, product_labels
from replay_extension_conference import seed_grams, seed_rows
from replay_octonion_conference import coefficients, octonion_array, octonion_grams
from search_2876 import group_tables, orbit_labels, words_for


RECEIPT = Path("results/conference_patches.json")
CORNERS = {1: np.ones((1, 1), dtype=np.int8), 2: F2, 4: F4, 8: coefficients().sum(axis=0)}


def find_corner(q, h, occupied=()):
    target = CORNERS[h]
    free = np.array(sorted(set(range(q + 1)) - set(occupied)), dtype=int)
    patterns = (target * target[0]).T
    row_sets = (free[offset:offset+h] for offset in range(min(128, len(free) - 2 * h + 1)))
    if h == 8 and len(free) >= 2*h:
        rng = np.random.default_rng(q + len(free))
        row_sets = chain(row_sets, (rng.choice(free, size=h, replace=False) for _ in range(2048)))
    for rows in row_sets:
        available_columns = free[~np.isin(free, rows)]
        signs = seed_rows(q, rows)[:, available_columns]
        normalized = signs * signs[0]
        matches = [np.flatnonzero(np.all(normalized == pattern[:, None], axis=0)) for pattern in patterns]
        if all(len(positions) for positions in matches):
            indices = [positions[0] for positions in matches]
            return {"rows": rows.tolist(), "columns": available_columns[indices].tolist(),
                    "column_switches": (signs[0, indices] * target[0]).tolist()}
    raise ValueError(f"no remaining corner of width {h} in the Paley seed at {q}")


def replay_patch_blocks(patch, translations, differences, corner, norm, modulus):
    """Check the patch Gram by using translation orbits on each pair of blocks."""
    h = len(corner)
    p = len(translations)
    blocks = patch.reshape(h, p, h, p).transpose(0, 2, 1, 3)
    real_sums = np.empty_like(corner, dtype=np.int64)
    for i, j in np.ndindex(h, h):
        block = blocks[i, j]
        orbit = differences if i == j else translations
        if not np.array_equal(block, block[0, orbit]):
            raise ValueError("incorrect translation action in the patch")
        real_sums[i, j] = block[0].sum()
    correction = real_sums - p * corner.astype(np.int64)
    if np.any(correction % (modulus//2)) or any(np.any(correction.sum(axis=axis) % modulus) for axis in (0, 1)):
        raise ValueError("the patch has an incorrect constant-vector Gram")

    off_block_residue = (h * p - norm) % modulus
    for i, k in combinations_with_replacement(range(h), 2):
        same_shift = np.zeros(p, dtype=np.int64)
        opposite_shift = np.zeros(p, dtype=np.int64)
        for j in range(h):
            # After shifting the contracted coordinate, the right row index is
            # y-x for equal translation orientations and y+x otherwise.
            accumulator = same_shift if (i == j) == (k == j) else opposite_shift
            accumulator += (blocks[i, j, 0] * blocks[k, j]).sum(axis=1)
        if i == k:
            if same_shift[0] != h * p or np.any(same_shift[1:] % modulus != off_block_residue):
                raise ValueError("incorrect diagonal Gram block")
        elif (np.any((same_shift - same_shift[0]) % modulus)
              or np.any((opposite_shift + same_shift[0]) % modulus)):
            # Both shifts are free because the additive group has odd order.
            raise ValueError("incorrect off-diagonal Gram block")
    return {"shift_count": p, "diagonal_block_count": h,
            "off_diagonal_block_count": h * (h - 1) // 2,
            f"patch_nonzero_shift_mod{modulus}": off_block_residue}


def replay_patch_side(patch, translations, differences, corner, q):
    result = replay_patch_blocks(patch, translations, differences, corner, q-1, 256)
    result["conference_orthogonal_complement_gram_mod256"] = q % 256
    return result


def specifications(case):
    q, n = case["q"], case["order"]
    patches = case.get("patches", [case])
    growth = sum(2 * len(spec["masks"]) * (spec["p"] - 1) for spec in patches)
    if not patches or n != 2 * (q + 1 + growth) or n % 8 != 4:
        raise ValueError("invalid conference replication order")
    occupied = [i for spec in patches for side in ("rows", "columns") for i in spec["corner"][side]]
    if len(set(occupied)) != len(occupied):
        raise ValueError("the patches must use disjoint seed positions")
    return patches


def check_corner(q, h, corner):
    rows, cols, switches = (corner[key] for key in ("rows", "columns", "column_switches"))
    if (len(rows) != h or len(cols) != h or len(switches) != h
            or len(set(rows + cols)) != 2 * h or min(rows + cols) < 0 or max(rows + cols) > q
            or any(s not in (-1, 1) for s in switches)):
        raise ValueError("invalid conference corner indices or switches")
    if not np.array_equal(seed_rows(q, np.array(rows))[:, cols] * switches, CORNERS[h]):
        raise ValueError("the switched Paley seed does not contain the required corner")


def patch_words(case):
    p, index, masks = (case[key] for key in ("p", "index", "masks"))
    if indices := case.get("coset_indices"):
        group, labels = product_labels(case.get("field_orders", case["group"]), indices)
    else:
        group, labels = orbit_labels(p, index)
    if list(group) != case["group"] or len(labels) != p:
        raise ValueError("the orbit partition has the wrong group")
    if any(not 0 <= m < 1 << (int(labels.max()) + 1) for m in masks):
        raise ValueError("mask outside the stated orbit family")
    return group, words_for(masks, labels).astype(np.int8)


def setup_patch(q, case):
    p, h = case["p"], len(case["masks"])
    if p <= 1 or p % 128 != 1:
        raise ValueError("invalid conference replication size")
    check_corner(q, h, case["corner"])
    return make_patch(case)


def make_patch(case):
    p, h = case["p"], len(case["masks"])
    group, words = patch_words(case)
    plus, inverse = group_tables(group)
    diff = plus[inverse]
    if shifts := case.get("shifts"):
        if len(shifts) != h or any(not 0 <= k < p for k in shifts):
            raise ValueError("invalid word shifts")
        words = words[np.arange(h)[:, None], plus[shifts]]
    if h == 8:
        patch = octonion_array(words, diff, inverse)
    else:
        patch = words[0, diff] if h == 1 else gos_array(words, diff, inverse)
    return plus, diff, patch, CORNERS[h], words.sum(axis=1).tolist()


@lru_cache(maxsize=128)
def check_patch_grams(specification, q):
    spec = json.loads(specification)
    rank = len(spec["masks"])
    if spec["p"] <= 1 or spec["p"] % 128 != 1:
        raise ValueError("invalid conference replication size")
    if rank == 8:
        return octonion_grams(spec, CORNERS[8], q)
    if spec.get("factor_replay"):
        return factored_grams(spec, CORNERS[rank], q)
    plus, diff, patch, corner, sums = make_patch(spec)
    return sums, {side: replay_patch_side(array, plus, diff, signs, q)
                  for side, array, signs in (("rows", patch, corner), ("columns", patch.T, corner.T))}


def replay(case):
    q = case["q"]
    seed = seed_grams(q)
    patches = specifications(case)
    # On the subspace constant on each repeated class the action is C + 128E.
    # The size weights and the new diagonal give even row and column sums of E
    # (the seed has even order and an even number of positions are repeated).
    # The cross-block correction is checked above. Since C = J-I mod 2,
    # the anticommutator CE + EC vanishes mod 2 and the squared action is qI.
    # On the complementary subspace the nonconstant part is [-I B; B^t I].
    # Different patches have constant blocks between them and act independently.
    # Realification of the symmetric conference doubles its squared Gram plus I.
    words = []
    grams = {side: [] for side in ("rows", "columns")}
    for spec in patches:
        check_corner(q, len(spec["masks"]), spec["corner"])
        sums, checks = check_patch_grams(patch_specification(spec), q % 256)
        words.append(sums.copy())
        for side in grams:
            grams[side].append(checks[side].copy())
    if "patches" not in case:
        return {"word_sums": words[0], "modulus": 512, **{
            side: {**seed[side], **grams[side][0], "mod512": True} for side in grams
        }}
    return {"word_sums": words, "modulus": 512, **{
        side: {**seed[side], "patches": grams[side], "mod512": True} for side in grams
    }}


def patch_specification(case):
    fields = ("p", "group", "field_orders", "index", "coset_indices", "masks", "shifts", "factor_replay")
    return json.dumps({k: case[k] for k in fields if k in case}, sort_keys=True)


def full_replay(case):
    """Materialize and check both full sign Grams for an individually selected order."""
    from hashlib import sha256
    from verify_mod512 import gram_summary

    q = case["q"]
    seed_grams(q)
    patches = specifications(case)
    selected = []
    replication = []
    switches = np.ones(q + 1, dtype=np.int8)
    for spec in patches:
        rows, cols = spec["corner"]["rows"], spec["corner"]["columns"]
        switches[cols] = spec["corner"]["column_switches"]
        selected.extend(rows + cols)
        replication.extend([spec["p"]] * (len(rows) + len(cols)))
    rest = sorted(set(range(q + 1)) - set(selected))
    perm = np.array(selected + rest)
    seed = seed_rows(q, perm)[:, perm] * switches[perm, None] * switches[perm]
    indices = np.repeat(np.arange(q + 1), replication + [1] * len(rest))
    conference = seed[np.ix_(indices, indices)]
    offset = 0
    for spec in patches:
        _, _, patch, corner, _ = setup_patch(q, spec)
        p, h = spec["p"], len(corner)
        for i in range(2*h):
            section = slice(offset + i*p, offset + (i+1)*p)
            conference[section, section] = 1 if i < h else -1
        first, second = slice(offset, offset+h*p), slice(offset+h*p, offset+2*h*p)
        conference[first, second] = patch
        conference[second, first] = patch.T
        offset += 2*h*p
    np.fill_diagonal(conference, 0)
    eye = np.eye(len(conference), dtype=np.int8)
    above, below = conference + eye, conference - eye
    matrix = np.block([[above, below], [below, -above]])
    if len(matrix) != case["order"] or np.any(np.abs(matrix) != 1):
        raise ValueError("invalid materialized sign matrix")
    digest = None
    sides = {}
    for side, array in (("rows", matrix), ("columns", matrix.T)):
        packed = np.packbits(array < 0, axis=1, bitorder="little")
        if side == "rows":
            digest = sha256(packed).hexdigest()
        sides[side] = gram_summary([int.from_bytes(vector, "little") for vector in packed], len(array))
        if not sides[side]["mod512"]:
            raise ValueError(f"full {side} Gram failed")
    return {"order": len(matrix), "sha256_packed_rows": digest, **sides}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipt", type=Path, default=RECEIPT)
    parser.add_argument("--full", type=int, help="materialize and check this one order")
    args = parser.parse_args()
    cases = json.loads(args.receipt.read_bytes())
    if args.full is not None:
        print(json.dumps(full_replay(next(case for case in cases if case["order"] == args.full))))
        return
    for case in cases:
        if replay(case) != case["structured_gram"]:
            raise ValueError(f"different structured receipt for order {case['order']}")
    print(json.dumps({"orders": [case["order"] for case in cases], "rows": True, "columns": True}))


if __name__ == "__main__":
    main()
