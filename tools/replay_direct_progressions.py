"""Verify progressions obtained by repeating direct sign-matrix inflations."""

import json
from pathlib import Path

import numpy as np

from replay_conference_patches import patch_words
from replay_direct_inflations import CORNERS, check_corner, direct_patch_checks, seed_grams


RECEIPT = Path("results/direct_inflation_progressions.json")


def replay(record):
    a, period = record["residue"], record["period"]
    if not 0 < a < 512 or a % 8 != 4 or period <= 0 or period % 512:
        raise ValueError("invalid direct-inflation residue or period")
    sides = {"rows": {}, "columns": {}}
    ranks = set()
    for spec in record["templates"]:
        p, rank = spec["p"], len(spec["masks"])
        step = rank * (p-1)
        if rank not in CORNERS or p <= 1 or p % 256 != 1 or str(step) in sides["rows"]:
            raise ValueError("invalid template for a reusable direct inflation")
        ranks.add(str(rank))
        _, words = patch_words(spec)
        shifts = spec["shifts"]
        if (len(shifts) != rank or any(not 0 <= j < p for j in shifts)
                or not np.all(words[np.arange(rank), shifts] == 1)):
            raise ValueError("the translated words do not preserve the reusable corner")
        # The row- and column-side G-S identities depend only on the line sums
        # and autocorrelations, which are invariant under these translations.
        _, checks = direct_patch_checks(spec, a)
        for side in sides:
            sides[side][str(step)] = checks[side].copy()
    if str(period) not in sides["rows"]:
        raise ValueError("the chosen period has no template")
    for order, entry in record["seeds"].items():
        n = int(order)
        if n % 512 != a or set(entry["corners"]) != ranks:
            raise ValueError("an exact seed has incompatible residue or corner ranks")
        seed_grams(n, entry["source"])
        rows, cols = set(), set()
        for rank, corner in entry["corners"].items():
            check_corner(n, entry["source"], int(rank), corner)
            if rows.intersection(corner["rows"]) or cols.intersection(corner["columns"]):
                raise ValueError("different recurrent corners must have disjoint row and column sets")
            rows.update(corner["rows"])
            cols.update(corner["columns"])
    starts = {}
    for phase, entry in record["phases"].items():
        if str(entry["seed_order"]) not in record["seeds"] or any(str(d) not in sides["rows"] for d in entry["steps"]):
            raise ValueError("a starting construction uses an uncertified seed or step")
        start = entry["seed_order"] + sum(entry["steps"])
        if str(start % period) != phase:
            raise ValueError("a starting construction is in the wrong phase")
        starts[phase] = start
    if set(starts) != {str(n%period) for n in range(a, a+period, 512)}:
        raise ValueError("the direct progressions leave some phases uncovered")
    return {"T": max(a, max(starts.values())-period+512), "phase_seeds":starts, **sides}
