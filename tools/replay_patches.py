"""Replay the rank, developed, and bordered patches in Yum's mod-512 subset."""

import argparse
import json
import re
from hashlib import sha256
from math import prod
from pathlib import Path

import numpy as np

from build_controls import paley_skew_prime
from reduction import prime_power
from replay_gs import SOURCE, cyclic_paf
from search_2876 import group_tables, words_for

DATA = Path("data/sources/yum")


def check_paley(order, seed):
    kind, q = seed
    if not prime_power(q):
        raise ValueError(f"seed field does not have prime-power order {q}")
    if kind == "I" and q % 4 == 3 and order == q + 1:
        return
    if kind == "II" and q % 4 == 1 and order == 2 * (q + 1):
        return
    raise ValueError(f"inconsistent Paley seed {seed}, order {order}")


def evidence(order, path, upstream_path, **details):
    return {
        "order": order, "status": "verified_mod512_two_sided",
        "source": f"results/yum_inflation_replay.json (order {order})",
        "certificate_source": SOURCE + upstream_path,
        "certificate_sha256": sha256(path.read_bytes()).hexdigest(),
        **details,
    }


def quadratic_labels(p):
    if prime_power(p) != (p, 1) or p % 2 == 0:
        raise ValueError("expected an odd prime field for this patch")
    labels = np.full(p, 2, dtype=np.int16)
    labels[np.arange(1, p, dtype=np.int64) ** 2 % p] = 1
    labels[0] = 0
    return labels


def rank_patch(item, path):
    order, s, t, p = (item[key] for key in ("N", "s", "t", "p"))
    a, b = item["a"], item["b"]
    if p % 256 != 1 or t not in (2, 4) or order != s + t * (p - 1) or p != a * b:
        raise ValueError(f"invalid rank inflation parameters for {order}")
    check_paley(s, item["seed"])
    masks = item["masks"]
    if len(masks) != t or any(mask < 0 or mask >= 512 for mask in masks):
        raise ValueError(f"invalid rank mask for {order}")
    labels = (3 * quadratic_labels(a)[:, None] + quadratic_labels(b)[None, :]).ravel()
    words = words_for(masks, labels)
    sums = words.sum(axis=1)
    if np.any(sums % 256 != 1) or int(np.count_nonzero(sums % 512 == 257)) % 2:
        raise ValueError(f"rank-patch line sums failed for {order}")
    plus, _ = group_tables((a, b))
    histogram = {}
    for start in range(1, p, 64):
        corr = (words[:, None, :] * words[:, plus[start : start + 64]]).sum(axis=(0, 2))
        if np.any((corr - (t - s)) % 512):
            raise ValueError(f"rank-patch PAF failed for {order}")
        values, counts = np.unique(corr, return_counts=True)
        for value, count in zip(values, counts, strict=True):
            histogram[int(value)] = histogram.get(int(value), 0) + int(count)
    return evidence(
        order, path, "kit256/r6/patch_candidates.json", construction=f"rank-{t} inflation",
        seed_order=s, group_moduli=[a, b], masks=masks, word_sums=sums.tolist(),
        nonzero_shifts_checked=p - 1, paf_histogram=histogram,
    )


def parse_word(word):
    if not word or set(word) - {"+", "-"}:
        raise ValueError("invalid sign word")
    return [1 if char == "+" else -1 for char in word]


def bordered(path):
    matches = re.findall(r'def bw19148_([0-3]) : Array ℤ := inflToArr "([+-]+)"', path.read_text(encoding="utf-8"))
    if [index for index, _ in matches] != list("0123"):
        raise ValueError("could not read the four 19148 words")
    words = [parse_word(bits) for _, bits in matches]
    if any(len(word) != 4786 for word in words):
        raise ValueError("a 19148 word has the wrong length")
    sums = [sum(word) for word in words]
    corr = cyclic_paf(words)
    if [value % 512 for value in sums] != [2, 0, 0, 0] or any((value + 4) % 512 for value in corr[1:]):
        raise ValueError("order-19148 bordered GS conditions failed")
    return evidence(
        19148, path, "lean/Hadamard256Infl/R2/B19148.lean", construction="bordered GS",
        group_moduli=[4786], word_sums=sums, nonzero_shifts_checked=4785,
    )


def developed(path):
    item = json.loads(path.read_text(encoding="utf-8"))
    order, s, t, p = (item[key] for key in ("N", "s", "t", "p"))
    if order != s + t * (p - 1) or p % 512 != 1:
        raise ValueError("invalid developed patch parameters")
    check_paley(s, item["seed"])
    if item["seed"][0] != "I" or prime_power(item["seed"][1]) != (item["seed"][1], 1):
        raise ValueError("this seed reconstruction uses Paley I over a prime field")
    group = item["group"]
    moduli = [group[key]["prime"] for key in ("A", "B") for _ in range(group[key]["dim"])]
    if group["kind"] != "prod" or prod(moduli) != p:
        raise ValueError("invalid developed patch additive group")
    patch = np.array([[parse_word(word) for word in row] for row in item["k"]], dtype=np.int32)
    if patch.shape != (t, t, p):
        raise ValueError("invalid kernel dimensions")
    seed = paley_skew_prime(item["seed"][1])
    rows, cols, rs, cs = (np.array(item[key]) for key in ("rows", "cols", "rs", "cs"))
    if len(set(rows)) != t or len(set(cols)) != t or not np.isin(rs, (-1, 1)).all() or not np.isin(cs, (-1, 1)).all():
        raise ValueError("invalid seed corner indices or signs")
    corner = seed[np.ix_(rows, cols)] * rs[:, None] * cs[None, :]
    if not np.array_equal(corner, item["A"]):
        raise ValueError("seed corner does not match the certificate")
    outside_rows = np.setdiff1d(np.arange(s), rows)
    outside_cols = np.setdiff1d(np.arange(s), cols)
    b = seed[np.ix_(rows, outside_cols)] * rs[:, None]
    c = seed[np.ix_(outside_rows, cols)] * cs[None, :]
    delta = patch.sum(axis=2) - corner
    if np.any((delta @ c.T) % 512) or np.any((delta.T @ b) % 512):
        raise ValueError("row or column cross-Gram patch condition failed")
    plus, _ = group_tables(moduli)
    identity = s * np.eye(t, dtype=np.int32)
    for words, seed_corner in ((patch, corner), (patch.transpose(1, 0, 2), corner.T)):
        layout = np.ascontiguousarray(words.reshape(t, -1))
        expected = seed_corner @ seed_corner.T - identity
        for shift, indices in enumerate(plus):
            shifted = np.ascontiguousarray(words[:, :, indices].reshape(t, -1))
            corr = layout @ shifted.T
            if np.any((corr - expected - (identity if shift == 0 else 0)) % 512):
                raise ValueError(f"developed patch Gram failed at shift {shift}")
    return evidence(
        order, path, "m256/infl_export/cp_11516.json", construction="rank-8 developed inflation",
        seed_order=s, group_moduli=moduli, row_and_column_local_congruences=2 * t * t * p,
        row_and_column_cross_gram_checked=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/yum_inflation_replay.json"))
    args = parser.parse_args()
    path = DATA / "patch_candidates.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    results = [rank_patch(data[str(order)], path) for order in (10172, 14284, 16316, 29164, 29420)]
    results.append(bordered(DATA / "B19148.lean"))
    results.append(developed(DATA / "cp_11516.json"))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({item["order"]: item for item in results}, indent=2) + "\n", encoding="utf-8")
    print("PASS", sorted(item["order"] for item in results))


if __name__ == "__main__":
    main()
