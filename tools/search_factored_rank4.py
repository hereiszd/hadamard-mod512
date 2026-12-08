"""Match all four-word signatures on a specified product of field cosets."""

import argparse
import json
from math import prod
from pathlib import Path
from time import monotonic

import numpy as np

from correlation_pairs import match_large_rank4
from replay_conference_factors import product_class_counts, product_labels
from replay_direct_inflations import find_corner, full_replay, replay, seed_descriptor
from search_2876 import first_impossible_shift, words_for


def signatures(fields, indices, stopped):
    p = prod(fields)
    counts, _, sizes = product_class_counts(fields, indices)
    weights = np.zeros(1, dtype=np.int32)
    for size in sizes:
        weights = np.concatenate((weights, size + weights))
    allowed = np.flatnonzero(weights % 128 == 0)
    found = {}
    label_ids = np.arange(len(sizes))
    for start in range(0, len(allowed), 128):
        if stopped():
            return None, len(allowed)
        masks = allowed[start:start + 128]
        negative = (words_for(masks, label_ids) < 0).astype(np.int64)
        overlaps = np.einsum("sxy,kx,ky->ks", counts[1:], negative, negative, optimize=True)
        flags = ((p - 2 * weights[masks] - 1) // 256) % 2
        correlations = (p + 4 * overlaps) % 512
        for flag, row, mask in zip(flags.tolist(), correlations.tolist(), masks.tolist(), strict=True):
            found.setdefault((flag, *row), mask)
    return found, len(allowed)


def check_scope(order, fields, indices, values, admissible, stop, seconds):
    p = prod(fields)
    seed_order = order - 4 * (p - 1)
    expected = (4 - seed_order) % 512
    group, _ = product_labels(fields, indices)
    report = {"order": order, "group": list(group), "field_orders": list(fields), "p": p,
              "seed_order": seed_order, "rank": 4, "index": None, "coset_indices": list(indices),
              "modulus": 512, "seconds_limit": seconds,
              "admissible_masks": admissible, "target_paf_mod512": expected}
    if values is None or stop():
        return {**report, "status": "UNKNOWN"}
    report["distinct_word_signatures"] = len(values)
    start = monotonic()
    obstruction = first_impossible_shift(values, 4, expected, range(1, prod(i + 1 for i in indices)))
    if obstruction is not None:
        return {**report, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
                "single_shift_class": obstruction, "elapsed_seconds": monotonic() - start}
    masks, stats = match_large_rank4(values, expected, stop=stop)
    report.update(stats)
    report["elapsed_seconds"] = monotonic() - start
    if masks is None:
        if stats.get("interrupted"):
            return {**report, "status": "UNKNOWN"}
        return {**report, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED"}
    return {**report, "status": "CORRELATION_MATCH", "masks": masks}


def certify(report):
    s = report["seed_order"]
    seed = seed_descriptor(s)
    if seed is None:
        raise ValueError(f"ordinary seed {s} is unavailable for direct replay")
    case = {**report, "seed": seed, "corner": find_corner(s, seed, 4)}
    case["structured_gram"] = replay(case)
    case["full_matrix"] = full_replay(case)
    case["status"] = "PROVED"
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--fields", type=int, nargs="+", required=True)
    parser.add_argument("--indices", type=int, nargs="+", required=True)
    parser.add_argument("--seconds", type=float, default=300)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    p = prod(args.fields)
    if (p <= 1 or p % 256 != 1 or args.order < 4 * p or args.order % 4
            or len(args.fields) != len(args.indices) or prod(i + 1 for i in args.indices) > 22):
        parser.error("supply a compatible product and at most 22 orbits")
    deadline = monotonic() + args.seconds

    def stop():
        return monotonic() >= deadline or (args.stop_file is not None and args.stop_file.exists())

    values, admissible = signatures(args.fields, args.indices, stop)
    report = check_scope(args.order, args.fields, args.indices, values, admissible, stop, args.seconds)
    if report["status"] == "CORRELATION_MATCH":
        args.output.with_suffix(".candidate.json").write_text(json.dumps(report) + "\n", encoding="utf-8")
        report = certify(report)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
