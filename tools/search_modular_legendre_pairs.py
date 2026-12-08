"""Match two product-coset Legendre words for a two-row bordered matrix."""

import argparse
import json
from math import prod
from pathlib import Path

import numpy as np

from build_controls import check_matrix
from replay_conference_factors import product_class_counts, product_labels
from search_2876 import group_tables, words_for


MODULUS = 512


def search(fields, indices, stop):
    q = prod(fields)
    residue = (q - 3) // 2 % 128
    counts, _, sizes = product_class_counts(fields, indices)
    weights = np.zeros(1, dtype=np.int32)
    for size in sizes:
        weights = np.concatenate((weights, weights + size))
    masks = np.flatnonzero(weights % 256 == (q - 1) // 2 % 256)
    report = {"order": 2 * (q + 1), "fields": list(fields), "coset_indices": list(indices),
              "modulus": MODULUS, "orbit_count": len(sizes), "admissible_masks": len(masks),
              "nonzero_overlap_mod128": residue}
    signatures = {}
    for start in range(0, len(masks), 128):
        if stop():
            return {**report, "status": "CHECKPOINT", "masks_checked": start}
        batch = masks[start:start + 128]
        negative = (words_for(batch, np.arange(len(sizes))) < 0).astype(np.int64)
        overlap = np.einsum("sxy,kx,ky->ks", counts[1:], negative, negative, optimize=True)
        for vector, mask in zip((overlap % 128).tolist(), batch.tolist(), strict=True):
            key = bytes(vector)
            complement = bytes((residue - value) % 128 for value in vector)
            if complement == key or complement in signatures:
                return {**report, "status": "CORRELATION_MATCH", "masks": [mask, signatures.get(complement, mask)]}
            signatures.setdefault(key, mask)
    return {**report, "status": "EXCLUDED", "distinct_signatures": len(signatures),
            "rows": "EXCLUDED", "columns": "EXCLUDED"}


def verify(record):
    fields, indices = record["fields"], record["coset_indices"]
    group, labels = product_labels(fields, indices)
    q = prod(group)
    masks = record["masks"]
    if record["order"] != 2 * (q + 1) or len(masks) != 2 or any(not 0 <= x < 1 << (labels.max()+1) for x in masks):
        raise ValueError("invalid two-word witness scope")
    words = words_for(masks, labels).astype(np.int8)
    if np.any(words.sum(axis=1) % MODULUS != 1):
        raise ValueError("the two word sums must be one modulo 512")
    # Use the actual additive group here, independently of the coset-count search.
    axes = np.asarray(group)
    coords = np.indices(group, dtype=np.int32).reshape(len(group), q).T
    grams = {}
    for side, sign in (("rows", 1), ("columns", -1)):
        for start in range(0, q, 64):
            shifts = coords[start:start + 64]
            indices_by_shift = np.ravel_multi_index(((coords[None, :, :] + sign * shifts[:, None, :]) % axes)
                                                    .transpose(2, 0, 1), group)
            sums = np.einsum("ksx,kx->s", words[:, indices_by_shift], words, dtype=np.int64)
            expected = -2 * np.ones(len(shifts), dtype=np.int64)
            if start == 0:
                expected[0] = 2 * q
            if np.any((sums - expected) % MODULUS):
                raise ValueError(f"the bordered sequence condition fails in the {side} Gram")
        grams[side] = {"shift_count": q, "nonzero_paf_mod512": 510, "mod512": True}
    result = {"group": list(group), "structured_gram": grams}
    if record["order"] <= 12000:
        plus, inverse = group_tables(group)
        a, b = words[:, plus[inverse]]
        ones = np.ones((1, q), dtype=np.int8)
        h2 = np.array([[1, 1], [1, -1]], dtype=np.int8)
        built = np.block([[-h2, np.kron(h2, ones)],
                          [np.kron(h2, ones.T), np.block([[a, b], [b.T, -a.T]])]])
        full = check_matrix(built)
        if not all(full[side]["mod512"] for side in ("rows", "columns")):
            raise ValueError("the assembled matrix failed one of the two Grams")
        result["full_matrix"] = full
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
        reproduced = verify(stored)
        if any(stored[key] != value for key, value in reproduced.items()):
            raise ValueError("the saved two-sided witness differs when replayed")
        print(json.dumps(reproduced))
        return
    if (not args.fields or not args.indices or args.output is None or len(args.fields) != len(args.indices)
            or prod(index + 1 for index in args.indices) > 20):
        parser.error("supply a product of odd prime-power fields with at most 20 orbits and an output path")
    result = search(args.fields, args.indices, args.stop_file.exists if args.stop_file else lambda: False)
    if result["status"] == "CORRELATION_MATCH":
        args.output.with_suffix(".candidate.json").write_text(json.dumps(result) + "\n", encoding="utf-8")
        result.update(verify(result))
        result["status"] = "PROVED"
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
