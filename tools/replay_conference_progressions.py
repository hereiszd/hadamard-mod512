"""Verify infinite order progressions by reusing the corners of a conference."""

import json
from pathlib import Path

import numpy as np

from replay_conference_factors import factored_grams
from replay_conference_patches import CORNERS, check_corner, patch_words, replay_patch_side, setup_patch
from replay_extension_conference import seed_grams
from replay_octonion_conference import octonion_grams


RECEIPT = Path("results/conference_progressions.json")


def replication_step(spec):
    return 4 * len(spec["masks"]) * (spec["p"] - 1)


def replay(record):
    a, period = record["residue"], record["period"]
    if not 0 < a < 512 or a % 8 != 4 or period <= 0 or period % 512:
        raise ValueError("invalid residue or period")
    templates = record["templates"]
    ranks = {len(spec["masks"]) for spec in templates}
    steps = {replication_step(spec) for spec in templates}
    if period not in steps or len(steps) != len(templates) or any(step <= 0 or step % 512 for step in steps):
        raise ValueError("invalid progression steps")
    seeds = record["seed_corners"]
    if not seeds:
        raise ValueError("no seeds for the progression")
    for field, corners in seeds.items():
        q = int(field)
        if 2 * (q + 1) % 512 != a or {int(key) for key in corners} != ranks:
            raise ValueError("incompatible seed or corner ranks")
        seed_grams(q)
        occupied = set()
        for key, corner in corners.items():
            check_corner(q, int(key), corner)
            slots = set(corner["rows"] + corner["columns"])
            if slots & occupied:
                raise ValueError("different reusable corners must be disjoint")
            occupied.update(slots)

    field, corners = next(iter(seeds.items()))
    q = int(field)
    sides = {"rows": {}, "columns": {}}
    for spec in templates:
        size, rank = spec["p"], len(spec["masks"])
        # All starting seeds and all intermediate conference orders have the
        # same norm q modulo 256. The verified patch Grams apply at every step.
        step = str(replication_step(spec))
        if rank == 8:
            if any(m & 1 for m in spec["masks"]):
                raise ValueError("the octonion words do not preserve the reusable corner")
            _, checks = octonion_grams(spec, CORNERS[rank], q)
            sides["rows"][step] = checks["rows"]
            sides["columns"][step] = checks["columns"]
        elif spec.get("factor_replay"):
            _, words = patch_words(spec)
            shifts = spec.get("shifts", [0] * rank)
            if (len(shifts) != rank or any(not 0 <= j < size for j in shifts)
                    or not np.all(words[np.arange(rank), shifts] == 1)):
                raise ValueError("the shifted words do not preserve the reusable corner")
            # Translating each input preserves its line sum and autocorrelation.
            # Both Goethals–Seidel Grams have identical diagonal blocks formed
            # from the sum of circulant Grams; off-diagonal terms cancel using
            # commutativity and inversion, which hold for the translated inputs.
            _, checks = factored_grams({**spec, "shifts": []}, CORNERS[rank], q)
            sides["rows"][step] = checks["rows"]
            sides["columns"][step] = checks["columns"]
        else:
            plus, diff, patch, target, _ = setup_patch(q, {**spec, "corner": corners[str(rank)]})
            if not np.array_equal(patch[::size, ::size], target):
                raise ValueError("the origin copies do not preserve the reusable corner")
            sides["rows"][step] = replay_patch_side(patch, plus, diff, target, q)
            sides["columns"][step] = replay_patch_side(patch.T, plus, diff, target.T, q)

    starts = {}
    for phase, path in record["phases"].items():
        field = path["q"]
        if str(field) not in seeds or not set(path["steps"]) <= steps:
            raise ValueError("the starting path uses an unknown seed or step")
        n = 2 * (field + 1) + sum(path["steps"])
        if str(n % period) != phase:
            raise ValueError("the start is in the wrong phase")
        starts[phase] = n
    if set(starts) != {str(n % period) for n in range(a, a + period, 512)}:
        raise ValueError("some phases have no starting construction")
    return {"phase_seeds": starts, "T": max(a, max(starts.values()) - period + 512), **sides}


def main():
    records = json.loads(RECEIPT.read_bytes())
    for record in records:
        if replay(record) != record["certificate"]:
            raise ValueError(f"different progression certificate at residue {record['residue']}")
    print(json.dumps({"residues": [record["residue"] for record in records], "rows": True, "columns": True}))


if __name__ == "__main__":
    main()
