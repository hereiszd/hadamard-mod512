"""Independently match pairs of full-group overlap vectors in a small border scope."""

import argparse
from collections import defaultdict
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from time import monotonic

import numpy as np

from search_2876 import group_tables
from search_bordered_cosets import specifications, terms_by_shift, verify


def signatures(labels, plus, shifts):
    m, width = len(labels), int(labels.max()) + 1
    sizes = np.bincount(labels)
    weights = np.zeros(1, dtype=np.int16)
    for size in sizes:
        weights = np.concatenate((weights, weights + size))
    buckets = [[] for _ in range(len(shifts) + 1)]
    for k, row in enumerate(np.vstack((labels, labels[plus[shifts]]))):
        masks = [bytearray((m + 7) // 8) for _ in range(width)]
        for x, j in enumerate(row):
            masks[j][x // 8] |= 1 << (x % 8)
        buckets[k] = [int.from_bytes(mask, "little") for mask in masks]

    signatures_by_sum, mask_counts = [], []
    for required in (2, 0):
        compatible = np.flatnonzero(weights % 256 == ((m - required) // 2) % 256).tolist()
        by_overlap = {}
        for mask in compatible:
            selected = [j for j in range(width) if mask & (1 << j)]
            support = sum(buckets[0][j] for j in selected)
            vector = 0
            for i, translated in enumerate(buckets[1:]):
                both = support & sum(translated[j] for j in selected)
                vector |= (both.bit_count() % 128) << (8 * i)
            by_overlap.setdefault(vector, mask)
        signatures_by_sum.append(by_overlap)
        mask_counts.append(len(compatible))
    return signatures_by_sum, mask_counts


def bucket_pairs(left, right, count, target, stopped):
    lane_mask = sum(127 << (8 * i) for i in range(count))
    bias = sum((128 + target) << (8 * i) for i in range(count))
    pivot = max(range(count), key=lambda i: len({(v >> (8 * i)) & 127 for v in right}))
    parts = []
    for signatures in (left, right):
        part = defaultdict(list)
        for vector in signatures:
            part[(vector >> (8 * pivot)) & 127].append(vector)
        parts.append(part)
    a_parts, b_parts = parts
    tables = defaultdict(list)
    for x, y in combinations_with_replacement(sorted(b_parts), 2):
        tables[(x+y) % 128].append((x, y))
    completed, compared = 0, 0
    for residue, keys in sorted(tables.items()):
        query = [(part, b_parts[(target - residue - x) % 128]) for x, part in a_parts.items()
                 if (target - residue - x) % 128 in b_parts]
        if not query:
            continue
        table = {}
        for x, y in keys:
            pairs = (combinations_with_replacement(b_parts[x], 2) if x == y
                     else product(b_parts[x], b_parts[y]))
            for i, (c, d) in enumerate(pairs):
                if i % 2048 == 0 and stopped():
                    return None, completed, compared, False
                table.setdefault((c + d) & lane_mask, (c, d))
        for a_group, b_group in query:
            for i, (a, b) in enumerate(product(a_group, b_group)):
                if i % 2048 == 0 and stopped():
                    return None, completed, compared, False
                compared += 1
                wanted = (bias - ((a + b) & lane_mask)) & lane_mask
                if wanted in table:
                    c, d = table[wanted]
                    return [left[a], right[b], right[c], right[d]], completed, compared, True
        completed += 1
    return None, completed, compared, True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", type=Path, required=True)
    parser.add_argument("--seconds", type=float, required=True)
    parser.add_argument("--stop-file", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    case = json.loads(args.scope.read_bytes())
    labels = specifications(case)
    if labels.max() >= 18:
        parser.error("the exact pair replay allows at most 18 orbits")
    start = monotonic()
    plus, _ = group_tables(case["group"])
    shifts = sorted(terms_by_shift(labels, plus).values())
    (a, b), mask_counts = signatures(labels, plus, shifts)

    def stopped():
        return args.stop_file.exists() or monotonic() - start >= args.seconds

    target = (len(labels) - 2) % 128
    masks, buckets, compared, complete = bucket_pairs(a, b, len(shifts), target, stopped)
    status = "FEASIBLE" if masks else "EXCLUDED" if complete else "UNKNOWN"
    result = {"order": case["order"], "group": case["group"], "modulus": 512, "border": 4,
              "orbits": case["orbits"], "line_sums_mod512": [2, 0, 0, 0], "nonzero_overlap_mod128": target,
              "shift_representatives": shifts, "admissible_mask_counts": mask_counts,
              "distinct_overlap_signatures": [len(a), len(b)], "completed_pair_buckets": buckets,
              "pairs_queried": compared, "status": status, "elapsed_seconds": monotonic() - start,
              "seconds_limit": args.seconds}
    if status == "EXCLUDED":
        result["rows"] = result["columns"] = "EXCLUDED"
    if masks:
        result["masks"] = masks
        result.update(verify(result))
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
