"""Search four Goethals-Seidel words constant on quadratic-character patterns."""

import argparse
import json
from functools import cache
from pathlib import Path

import numpy as np

from build_controls import check_matrix, gos_array
from reduction import prime_power
from search_2876 import group_tables, words_for
from search_modular_t_matrices import split_counts
from search_product_templates import pack


def partition(p, anchors):
    if prime_power(p) != (p, 1) or p % 2 != 1:
        raise ValueError("the characteristic-vector partition requires an odd prime")
    if len(anchors) < 2 or len(set(anchors)) != len(anchors) or not all(0 <= a < p for a in anchors):
        raise ValueError("supply distinct field points")
    points = np.arange(p, dtype=np.int64)
    character = np.full(p, -1, dtype=np.int64)
    character[0] = 0
    character[points[1:]**2 % p] = 1
    patterns = character[(points[:, None] - np.array(anchors)) % p]
    _, labels = np.unique(patterns, axis=0, return_inverse=True)
    return labels


def third_points(p):
    """Represent triples under translation, dilation and reordering."""
    for point in range(2, p):
        inverse = pow(point, -1, p)
        complement_inverse = pow((1-point) % p, -1, p)
        mates = (1-point, inverse, 1-inverse, complement_inverse, 1-complement_inverse)
        if point <= min(value % p for value in mates):
            yield point


@cache
def negative_masks(width):
    masks = 2 * np.arange(1 << (width-1), dtype=np.int64)
    supports = (masks[:, None] >> np.arange(width)) & 1
    products = (supports[:, :, None] * supports[:, None, :]).reshape(len(masks), -1)
    return masks, supports, products


def verify(p, anchors, masks, *, labels=None):
    if labels is None:
        labels = partition(p, anchors)
    width = int(labels.max()) + 1
    if len(masks) != 4 or any(mask < 0 or mask >= 1 << width for mask in masks):
        raise ValueError("a mask exceeds the quadratic-character partition")
    words = words_for(masks, labels)
    plus, inverse = group_tables((p,))
    for side, selector in (("rows", plus), ("columns", plus[inverse])):
        for start in range(1, p, 128):
            correlations = np.einsum("ksx,kx->s", words[:, selector[start:start+128]], words, dtype=np.int64)
            if np.any(correlations % 512):
                raise ValueError(f"the {side} Gram fails at a nonzero shift")
    full = check_matrix(gos_array(words, plus[inverse], inverse))
    if not all(full[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("the assembled matrix fails the two Gram checks")
    return full


def search(p, anchors):
    if len(anchors) not in (2, 3):
        raise ValueError("the exact pair enumeration supports two or three anchors")
    labels = partition(p, anchors)
    width = int(labels.max()) + 1
    sizes = np.bincount(labels)
    masks, supports, products = negative_masks(width)
    # Reflection gives the missing shifts, since each individual autocorrelation is even.
    counts = split_counts(labels)[1:p//2+1].reshape(p//2, -1)
    weights = (supports @ sizes)[:, None] - products @ counts.T
    distinct, representative = np.unique(weights % 128, axis=0, return_index=True)
    first, second = np.triu_indices(len(distinct))
    projection = np.linspace(0, distinct.shape[1]-1, min(7, distinct.shape[1]), dtype=int)
    packed = pack(distinct[:, projection]).ravel()
    ones = int(pack(np.ones((1, len(projection)), dtype=np.int64))[0, 0])
    clear_carries = 127 * ones
    target = (128 + p % 128) * ones
    pair_keys = (packed[first] + packed[second]) & clear_carries
    order = np.argsort(pair_keys, kind="stable")
    sorted_keys = pair_keys[order]
    complement = (target - pair_keys) & clear_carries
    starts = np.searchsorted(sorted_keys, complement, side="left")
    ends = np.searchsorted(sorted_keys, complement, side="right")
    report = {"order":4*p,"prime":p,"anchors":list(anchors),"modulus":512,"orbit_sizes":sizes.tolist(),
              "normalized_words":len(masks),"distinct_word_signatures":len(distinct),
              "pairs":len(pair_keys),"projected_complement_pairs":int(np.sum(ends-starts))}
    for i in np.flatnonzero(ends > starts):
        subtotal = distinct[first[i]] + distinct[second[i]]
        for start in range(int(starts[i]), int(ends[i]), 4096):
            candidate = order[start:min(start+4096, int(ends[i]))]
            other = distinct[first[candidate]] + distinct[second[candidate]]
            matches = np.flatnonzero(np.all((subtotal + other) % 128 == p % 128, axis=1))
            if len(matches):
                j = candidate[matches[0]]
                selected = masks[representative[[first[i],second[i],first[j],second[j]]]].tolist()
                return {**report, "status":"PROVED", "masks":selected, "full_matrix":verify(p, anchors, selected)}
    return {**report, "status":"EXCLUDED", "rows":"EXCLUDED", "columns":"EXCLUDED"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=int)
    parser.add_argument("--anchors", nargs="+", type=int, default=(0,1))
    parser.add_argument("--all-triplets", action="store_true")
    parser.add_argument("--stop-file", type=Path)
    file = parser.add_mutually_exclusive_group(required=True)
    file.add_argument("--output", type=Path)
    file.add_argument("--replay", type=Path)
    args = parser.parse_args()
    if args.replay:
        saved = args.replay.read_text(encoding="utf-8")
        receipts = json.loads(saved) if saved.lstrip().startswith("[") else map(json.loads, saved.splitlines())
        for receipt in receipts:
            if args.stop_file is not None and args.stop_file.exists():
                raise SystemExit("the project paused before the next replay")
            if search(receipt["prime"], receipt["anchors"]) != receipt:
                raise ValueError(f"the scope at {receipt['prime']}, {receipt['anchors']} differs")
        return
    if args.prime is None or args.prime % 2 != 1 or prime_power(args.prime) != (args.prime, 1):
        parser.error("supply an odd prime field order")
    scopes = [(0,1,k) for k in third_points(args.prime)] if args.all_triplets else [args.anchors]
    with args.output.open("x", encoding="utf-8") as output:
        for anchors in scopes:
            if args.stop_file is not None and args.stop_file.exists():
                break
            record = search(args.prime, anchors)
            output.write(json.dumps(record) + "\n")
            output.flush()
            if record["status"] == "PROVED":
                print(json.dumps(record),flush=True)
        print(f"Saved {args.output.name}.",flush=True)


if __name__ == "__main__":
    main()
