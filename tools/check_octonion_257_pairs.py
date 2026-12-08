"""Exhaust the four balanced words of a small even-overlap octonion profile."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path
from time import monotonic

from replay_direct_inflations import find_corner, full_replay, replay, seed_descriptor
from search_coset_word_pair import necklace_count, necklaces, orbit_bits, packed_overlaps
from search_octonion_257 import P, RANK, profiles


def match(index, target, stopped):
    cosets, representatives = orbit_bits(P, index)
    lane_mask = sum(127 << (8 * j) for j in range(index))
    bias = sum((128 + target) << (8 * j) for j in range(index))
    signatures = {}
    for selected in combinations(range(index), index // 2):
        mask = sum(1 << j for j in selected)
        support = sum(cosets[j] for j in selected)
        signatures[mask] = packed_overlaps(support, representatives, P, 8) & lane_mask

    completed_buckets = 0
    pairs_examined = 0
    for weight in range(0, index + 1, 2):
        orbit_count = 0
        for difference, _ in necklaces(cosets, weight):
            if stopped():
                return None, completed_buckets, pairs_examined, False
            by_signature = {}
            bucket_count = 0
            for left, code in signatures.items():
                right = left ^ difference
                if right < left or right not in signatures:
                    continue
                bucket_count += 1
                paired = (code + signatures[right]) & lane_mask
                wanted = (bias - paired) & lane_mask
                if wanted == paired:
                    return (left, right, left, right), completed_buckets, pairs_examined + bucket_count, True
                if wanted in by_signature:
                    return (left, right, *by_signature[wanted]), completed_buckets, pairs_examined + bucket_count, True
                by_signature.setdefault(paired, (left, right))
            expected = comb(weight, weight // 2) * comb(index - weight, (index - weight) // 2)
            if weight:
                expected //= 2
            if bucket_count != expected:
                raise ValueError("the fixed-XOR pair count disagrees with the binomial count")
            pairs_examined += bucket_count
            completed_buckets += 1
            orbit_count += 1
        if orbit_count != necklace_count(index, weight):
            raise ValueError("the XOR representatives disagree with the orbit count")
    return None, completed_buckets, pairs_examined, True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--index", type=int, required=True, choices=(2, 4, 8, 16))
    parser.add_argument("--full", type=int, required=True)
    parser.add_argument("--seconds", type=float, required=True)
    parser.add_argument("--stop-file", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    target = next((r for b, f, r in profiles(args.order, args.index) if b == 4 and f == args.full), None)
    if target is None or target % 2:
        parser.error("select a surviving four-balanced-word profile with even reduced overlap")
    start = monotonic()

    def stopped():
        return args.stop_file.exists() or monotonic() - start >= args.seconds

    masks, buckets, pairs, complete = match(args.index, target, stopped)
    status = "FEASIBLE" if masks else "EXCLUDED" if complete else "UNKNOWN"
    seed_order = args.order - RANK * (P - 1)
    result = {"order": args.order, "modulus": 512, "group": [P], "p": P, "index": args.index,
              "seed_order": seed_order, "rank": RANK, "symmetric": True,
              "support_profile": [0] * (4 - args.full) + [128] * 4 + [256] * args.full,
              "reduced_overlap_mod128": target, "balanced_masks": comb(args.index, args.index // 2),
              "xor_buckets_completed": buckets, "unordered_pairs_examined": pairs,
              "elapsed_seconds": monotonic() - start, "seconds_limit": args.seconds, "status": status}
    if status == "EXCLUDED":
        result["rows"] = result["columns"] = "EXCLUDED"
    if masks:
        source = seed_descriptor(seed_order)
        result.update(seed=source, masks=[mask << 1 for mask in masks]
                      + [(1 << (args.index+1)) - 2] * args.full + [0] * (4 - args.full),
                      corner=find_corner(seed_order, source, RANK))
        result["structured_gram"] = replay(result)
        result["full_matrix"] = full_replay(result)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
