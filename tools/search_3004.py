"""Check the 3004 dyadic inflation and exhaust its quadratic-class masks."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from build_controls import check_matrix, inflate, paley_skew_prime, prescribed_corner
from replay_gs import SOURCE
from search_2876 import coset_labels, group_tables, orbit_labels, words_for


def skew_double(matrix):
    return np.block([[matrix, matrix], [-matrix.T, matrix.T]])


def published_matrix(item):
    order, seed_order, p, a, b, rank, ell = (item[k] for k in ("N", "s", "p", "a", "b", "t", "h"))
    if (item["seed"] != ["I", seed_order - 1] or (a, ell, rank) != (3, 4, 8)
            or p != a * b or order != seed_order + rank * (p - 1)):
        raise ValueError("unexpected parameters for a published dyadic inflation")
    labels = (3 * coset_labels(a, 2, 2)[:, None] + coset_labels(b, 3, 2)[None, :]).ravel()
    plus, inversion = group_tables((a, b))
    w, v, z = words_for(item["masks"], labels)[:, plus[inversion]]
    skew = skew_double(skew_double(np.ones((1, 1), dtype=np.int8)))
    identity = np.eye(ell, dtype=np.int8)
    off_diag = skew - identity
    patch = np.block([
        [np.kron(skew, w), np.kron(off_diag, v) + np.kron(identity, z)],
        [np.kron(off_diag, v) - np.kron(identity, z), np.kron(skew.T, w.T)],
    ])
    seed, operations = prescribed_corner(paley_skew_prime(seed_order - 1), skew_double(skew))
    return inflate(seed, patch, p, rank), operations


def search_p257():
    plus, inversion = group_tables((257,))
    cases = []
    for index in (2, 4, 8):
        _, labels = orbit_labels(257, index)
        words = words_for(np.arange(2 ** (index + 1)), labels)
        if not np.array_equal(words[:, inversion], words):
            raise ValueError("the intended cyclotomic words must be symmetric")
        representatives = [int(np.flatnonzero(labels == i)[0]) for i in range(1, index + 1)]
        paf = (words[:, None, :] * words[:, plus[representatives]]).sum(axis=2) % 512
        signatures = Counter(map(tuple, paf))
        for order in (2876, 2956, 3004):
            seed_order = order - 8 * 256
            target = (8 - seed_order) % 512
            passing = sum(
                count_w * count_v * signatures[tuple((target - 4*x - 3*y) % 512 for x, y in zip(w, v))]
                for w, count_w in signatures.items() for v, count_v in signatures.items()
            )
            cases.append({
                "order": order, "seed_order": seed_order, "group_order": 257, "rank": 8, "index": index,
                "target_mod512": target, "ordered_triples_in_scope": len(words) ** 3,
                "passing_mod512_patch_paf": passing,
            })
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/search_3004.json"))
    args = parser.parse_args()
    path = Path("data/sources/yum/dyadic_verified.json")
    item = json.loads(path.read_text(encoding="utf-8"))["3004"]
    order, seed_order, p, a, b, t, ell = (item[k] for k in ("N", "s", "p", "a", "b", "t", "h"))
    const = (a, b, ell, seed_order, order)
    if const != (3, 43, 4, 1980, 3004) or t != 2 * ell or a * b != p or order != seed_order + t * (p - 1):
        raise ValueError("unexpected order-3004 source parameters")
    labels = (3 * coset_labels(a, 2, 2)[:, None] + coset_labels(b, 3, 2)[None, :]).ravel()
    plus, inversion = group_tables((a, b))
    words = words_for(np.arange(512), labels)
    symmetric = np.flatnonzero(np.all(words[:, inversion] == words, axis=1))
    representatives = [int(np.flatnonzero(labels == i)[0]) for i in range(1, 9)]
    paf = (words[:, None, :] * words[:, plus[representatives]]).sum(axis=2)
    target = (t - seed_order) % 512
    by_signature = Counter(tuple(row % 512) for row in paf[symmetric])
    passing = sum(
        by_signature[tuple((target - 4 * row - 3 * paf[v]) % 512)]
        for row in paf for v in symmetric
    )
    w, v, z = item["masks"]
    if v not in symmetric or z not in symmetric:
        raise ValueError("published V and Z must be symmetric")
    original = 4 * paf[w] + 3 * paf[v] + paf[z]
    if np.any((original - target) % 256):
        raise ValueError("published mod-256 weighted autocorrelation failed")
    matrix, operations = published_matrix(item)
    verification = check_matrix(matrix)
    if (verification["rows"]["gcd"], verification["columns"]["gcd"]) != (256, 256):
        raise ValueError("the 3004 reconstruction disagrees with published gcds")
    result = {
        "order": order, "seed_order": seed_order, "rank": t, "group_moduli": [a, b],
        "formula": "4 PAF(W) + 3 PAF(V) + PAF(Z), V and Z symmetric",
        "orbit_sizes": np.bincount(labels).tolist(),
        "nonzero_shift_representatives": representatives,
        "target_mod512": target, "unrestricted_W_masks": len(words), "symmetric_masks": len(symmetric),
        "ordered_triples_in_scope": len(words) * len(symmetric) ** 2,
        "passing_mod512_patch_paf": passing,
        "source": SOURCE + "kit256/r6/dyadic_verified.json",
        "published_masks": [w, v, z], "published_weighted_paf_at_representatives": original.tolist(),
        "published_reconstruction": verification, "seed_corner": operations,
        "p257_additional_cases": search_p257(),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print("3004", result["ordered_triples_in_scope"], "triples,", passing, "passing")


if __name__ == "__main__":
    main()
