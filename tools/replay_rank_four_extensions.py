"""Replay direct extensions from modular or exact seeds with a four-row corner."""

import argparse
import json
from math import gcd, isqrt
from pathlib import Path

import numpy as np

from build_controls import F4
from replay_conference_patches import patch_words
from replay_direct_inflations import direct_patch_checks
from replay_gs import replay as replay_yum


RESULT = Path("results/rank_four_extensions.json")
TEMPLATE_SOURCE = Path("results/direct_inflation_progressions.json")
THIS_RESIDUE = 492
PALEY_BLOCKS = "https://arxiv.org/html/2610.27175v2#S4"
RECIPES = ((10732, "yum_cyclic"), (15852, "yum_cyclic"), (28140, "paley_block_product"))


def quotient_corner(first):
    """Select the four patterns of one parity class after column normalization."""
    required = (F4 * F4[0]).T
    normalized = first * first[0]
    for last_sign in (1, -1):
        row_signs = np.array([1, 1, 1, last_sign], dtype=np.int8)
        patterns = normalized * row_signs[:, None]
        matches = [np.flatnonzero(np.all(patterns == wanted[:, None], axis=0)) for wanted in required]
        if all(len(columns) for columns in matches):
            columns = [int(positions[0]) for positions in matches]
            column_signs = first[0, columns] * F4[0]
            if not np.array_equal(first[:, columns] * row_signs[:, None] * column_signs, F4):
                raise ValueError("normalization failed at the four-row corner")
            return {"rows": [0, 1, 2, 3], "columns": columns, "row_signs": row_signs.tolist(),
                    "column_signs": column_signs.tolist()}
    raise ValueError("the four-row Gram implies that the corner must exist")


def yum_seed(order):
    path = Path(f"data/sources/yum/words/{order}.json")
    recorded = replay_yum(path)
    if recorded["order"] != order or recorded["group_lengths"] != [order // 4]:
        raise ValueError("the seed certificate does not specify one cyclic group")
    words = np.asarray(json.loads(path.read_bytes())["W"][0], dtype=np.int8)
    length = order // 4
    coords = np.arange(length)
    evidence = {}
    for side, orientation in (("rows", 1), ("columns", -1)):
        gram_gcd = 0
        for start in range(1, length, 64):
            shifts = coords[start:start+64]
            translates = (coords[None, :] + orientation * shifts[:, None]) % length
            dots = np.einsum("ksx,kx->s", words[:, translates], words, dtype=np.int64)
            gram_gcd = gcd(gram_gcd, *dots.tolist())
        if gram_gcd % 512 or gram_gcd != recorded[f"{side}_gcd"]:
            raise ValueError(f"the cyclic seed's {side} Gram does not reproduce")
        evidence[side] = {"shift_count": length - 1, "gcd": gram_gcd, "mod512": True}
    offsets = np.arange(4)[:, None]
    first_rows = np.hstack((words[0, (coords[None, :] - offsets) % length],
                            *(-word[(-coords[None, :] - offsets) % length] for word in words[1:])))
    return {"kind": "yum_cyclic", "source": path.as_posix(), "source_sha256": recorded["certificate_sha256"],
            "corner": quotient_corner(first_rows), **evidence}


def paley_block_seed(order):
    q, t = 4019, 7
    if order != (q + 1) * t or q % 8 != 3 or any(q % d == 0 for d in range(2, isqrt(q) + 1)):
        raise ValueError("the Paley block product parameters do not reproduce")
    # Base sequences BS(4,3) give the following disjoint ternary T-sequences.
    sequences = np.array([[1, 0, 0, 0, 0, 0, 0], [0, 1, 1, -1, 0, 0, 0],
                          [0, 0, 0, 0, 1, 0, 1], [0, 0, 0, 0, 0, -1, 0]], dtype=np.int64)
    if not np.array_equal(np.sum(np.abs(sequences), axis=0), np.ones(t)):
        raise ValueError("the T-sequence supports are not a partition")
    evidence = {}
    for side, direction in (("rows", 1), ("columns", -1)):
        if any(np.sum(sequences * np.roll(sequences, direction*shift, axis=1)) for shift in range(1, t)):
            raise ValueError("the T-matrices fail a nonzero Gram shift")
        evidence[side] = {"t_matrix_nonzero_shifts": t - 1, "seed_gram_exact": True, "mod512": True}
    return {"kind": "paley_block_product", "source": PALEY_BLOCKS, "prime": q,
            "t_matrix_order": t, "t_sequences": sequences.tolist(), **evidence}


def replay():
    progressions = json.loads(TEMPLATE_SOURCE.read_bytes())
    entry = next(row for row in progressions if row["residue"] == THIS_RESIDUE)
    template = next(t for t in entry["templates"] if t["p"] == 4097 and len(t["masks"]) == 4)
    p = template["p"]
    if p % 256 != 1:
        raise ValueError("the fibre size does not preserve the outside Gram blocks")
    _, words = patch_words(template)
    if not np.all(words[np.arange(4), template["shifts"]] == 1):
        raise ValueError("the patch does not preserve its origin corner")
    recipes = []
    for order, kind in RECIPES:
        if order % 512 != THIS_RESIDUE or order % 8 != 4:
            raise ValueError("the seed order does not support the four-row argument")
        seed = yum_seed(order) if kind == "yum_cyclic" else paley_block_seed(order)
        sums, gram = direct_patch_checks(template, order)
        step = 4 * (p - 1)
        for side in ("rows", "columns"):
            if gram[side] != entry["certificate"][side][str(step)] or not seed[side]["mod512"]:
                raise ValueError(f"the {side} patch Gram differs from its progression evidence")
        recipes.append({"order": order + step, "seed_order": order, "step": step, "modulus": 512,
                        "template_source": TEMPLATE_SOURCE.as_posix(), "template": template,
                        "seed": seed, "patch_word_sums": sums,
                        "rows": {**gram["rows"], "mod512": True},
                        "columns": {**gram["columns"], "mod512": True}})
    return recipes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    learned = replay()
    if args.write:
        RESULT.write_text(json.dumps(learned, indent=2) + "\n", encoding="utf-8")
    elif learned != json.loads(RESULT.read_bytes()):
        raise ValueError("the rank-four extension certificates do not reproduce")
    print(json.dumps({"orders": [case["order"] for case in learned], "rows": True, "columns": True}))


if __name__ == "__main__":
    main()
