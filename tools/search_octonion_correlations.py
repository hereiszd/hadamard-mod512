"""Check the eight-periodic-word condition for selected order-eight orthogonal designs."""

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from search_2876 import admissible_masks, coset_labels, group_tables, orbit_labels, words_for


def projection(p, index):
    if p == 257:
        moduli, labels = orbit_labels(p, index)
        _, masks, _ = admissible_masks(labels)
    else:
        moduli = (3, 43)
        labels = (3 * coset_labels(3, 2, 2)[:, None] + coset_labels(43, 3, 2)[None, :]).ravel()
        masks = np.arange(512)
    plus, inversion = group_tables(moduli)
    words = words_for(masks, labels)
    symmetry = np.all(words == words[:, inversion], axis=1)
    masks, words = masks[symmetry], words[symmetry]
    shifts = [int(np.flatnonzero(labels == i)[0]) for i in range(1, int(labels.max()) + 1)]
    correlations = (words[:, None, :] * words[:, plus[shifts]]).sum(axis=2)
    parity = ((words.sum(axis=1) - 1) // 256) % 2 if p == 257 else np.zeros(len(words), dtype=np.int8)
    if np.any(correlations % 4 != 1):
        raise ValueError("expected PAF values congruent to one modulo four")
    codes = {}
    for mask, row, flag in zip(masks, correlations, parity, strict=True):
        encoded = sum(int((x - 1) // 4 % 128) << (8 * k) for k, x in enumerate(row))
        codes.setdefault(encoded | (int(flag) << (8 * len(shifts))), int(mask))
    return masks, codes, shifts, words, plus


def check_case(p, index):
    masks, codes, shifts, words, plus = projection(p, index)
    keys = list(codes)
    carry_mask = sum(127 << (8 * k) for k in range(len(shifts))) | (1 << (8 * len(shifts)))
    half_support = {}
    for i, j, k, l in combinations_with_replacement(range(len(keys)), 4):
        a = (keys[i] + keys[j]) & carry_mask
        b = (keys[k] + keys[l]) & carry_mask
        half_support.setdefault((a + b) & carry_mask, (i, j, k, l))
    output = []
    for order in (2876, 2956, 3004):
        seed = order - 8 * (p - 1)
        normalized = (-seed // 4) % 128
        bias = sum((128 + normalized) << (8 * k) for k in range(len(shifts))) | (128 << (8 * len(shifts)))
        report = {
            "order": order, "seed_order": seed, "rank": 8, "group_order": p, "index": index,
            "symmetric_masks": len(masks), "distinct_signatures": len(codes),
            "half_rank_signature_count": len(half_support), "target_mod512": (8 - seed) % 512,
            "row_sum_filter": p == 257, "status": "EXCLUDED",
        }
        for code, left in half_support.items():
            right = half_support.get((bias - code) & carry_mask)
            if right is None:
                continue
            match = [codes[keys[i]] for i in (*left, *right)]
            witness = words[[int(np.flatnonzero(masks == m)[0]) for m in match]]
            full_paf = (witness[:, None, :] * witness[:, plus]).sum(axis=(0, 2))
            if np.any((full_paf[1:] - (8 - seed)) % 512):
                raise ValueError("check on every shift disagrees with projected correlation")
            report.update(status="PAF_MATCH", masks=match, sums=witness.sum(axis=1).tolist())
            break
        output.append(report)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/octonion_correlation_search.json"))
    args = parser.parse_args()
    output = []
    for p, index in ((129, 2), (257, 2), (257, 4), (257, 8)):
        output.extend(check_case(p, index))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(len(output), "cases", sum(r["status"] == "EXCLUDED" for r in output), "excluded")


if __name__ == "__main__":
    main()
