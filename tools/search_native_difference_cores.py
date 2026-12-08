"""Enumerate group-developed normalized sign cores without a skew restriction."""

import argparse
import json
from pathlib import Path

import numpy as np

from build_controls import check_matrix
from replay_conference_factors import product_class_counts, product_labels
from search_2876 import group_tables, words_for


def search(fields, indices, stop, previous=None):
    group, labels = product_labels(fields, indices)
    q = len(labels)
    order = q + 1
    if order % 8 != 4:
        raise ValueError("the target must be four modulo eight")
    counts, _, sizes = product_class_counts(fields, indices)
    spec = {"order": order, "group": list(group), "modulus": 512, "fields": list(fields),
            "indices": list(indices)}
    return search_classes(spec, counts[1:], sizes, stop, previous)


def search_classes(spec, nonidentity_counts, sizes, stop, previous=None):
    domain = 1 << len(sizes)
    population_target = spec["order"] // 2 % 256
    overlap_target = spec["order"] // 4 % 128
    spec = {**spec, "orbits": len(sizes), "mask_domain_size": domain,
            "population_mod256": population_target, "overlap_mod128": overlap_target}
    positions = np.arange(len(sizes))
    next_mask = previous["masks_checked"] if previous else 0
    surviving_populations = previous["population_compatible_masks"] if previous else 0
    for start in range(next_mask, domain, 4096):
        if stop():
            return {**spec, "status": "CHECKPOINT", "masks_checked": start,
                    "population_compatible_masks": surviving_populations}
        masks = np.arange(start, min(start + 4096, domain), dtype=np.int64)
        selected = ((masks[:, None] >> positions) & 1).astype(np.int64)
        valid = (selected @ sizes) % 256 == population_target
        masks, selected = masks[valid], selected[valid]
        surviving_populations += len(masks)
        for counts_at_shift in nonidentity_counts:
            if not len(masks):
                break
            overlaps = np.sum((selected @ counts_at_shift) * selected, axis=1)
            valid = overlaps % 128 == overlap_target
            masks, selected = masks[valid], selected[valid]
        if len(masks):
            return {**spec, "status": "CORRELATION_MATCH", "mask": int(masks[0])}
    return {**spec, "status": "EXCLUDED", "masks_checked": domain,
            "population_compatible_masks": surviving_populations, "rows": "EXCLUDED", "columns": "EXCLUDED"}


def replay(receipt):
    group, labels = product_labels(receipt["fields"], receipt["indices"])
    q = len(labels)
    width = int(labels.max()) + 1
    mask = receipt["mask"]
    if list(group) != receipt["group"] or q + 1 != receipt["order"] or not 0 <= mask < 1 << width:
        raise ValueError("incorrect core dimensions or mask")
    word = words_for([mask], labels)[0].astype(np.int64)
    if (word.sum() + 1) % 512:
        raise ValueError("the core has an incompatible line sum")
    points = np.indices(group).reshape(len(group), q).T
    dims = np.asarray(group, dtype=np.int64)
    reps = [int(np.flatnonzero(labels == j)[0]) for j in range(1, width)]
    structured = {}
    for side, orientation in (("rows", 1), ("columns", -1)):
        for shift in reps:
            perm = np.ravel_multi_index(((points + orientation * points[shift]) % dims).T, group)
            if (word @ word[perm] + 1) % 512:
                raise ValueError(f"the {side} Gram fails at representative shift {shift}")
        structured[side] = {"nonzero_shifts": q - 1, "checked_shift_orbits": len(reps),
                            "core_line_sum": int(word.sum()), "mod512": True}
    result = {"structured_gram": structured}
    if q + 1 <= 12000:
        plus, inverse = group_tables(group)
        full = np.ones((q + 1, q + 1), dtype=np.int8)
        full[1:, 1:] = word[plus[inverse]]
        result["full_matrix"] = check_matrix(full)
        if not all(result["full_matrix"][side]["mod512"] for side in ("rows", "columns")):
            raise ValueError("the full sign matrix fails a Gram check")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fields", type=int, nargs="+")
    parser.add_argument("--indices", type=int, nargs="+")
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        stored = json.loads(args.replay.read_bytes())
        recovered = replay(stored)
        if any(stored[key] != value for key, value in recovered.items()):
            raise ValueError("the normalized core does not reproduce")
        print(json.dumps(recovered))
        return
    if (not args.fields or not args.indices or args.output is None or len(args.fields) != len(args.indices)
            or np.prod([i+1 for i in args.indices]) > 22):
        parser.error("supply fields, indices with at most 22 orbits, and an output path")
    result = search(args.fields, args.indices, args.stop_file.exists if args.stop_file else lambda: False)
    if result["status"] == "CORRELATION_MATCH":
        args.output.with_suffix(".candidate.json").write_text(json.dumps(result) + "\n", encoding="utf-8")
        result.update(replay(result), status="PROVED")
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
