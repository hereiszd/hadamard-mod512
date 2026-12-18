"""Exhaust orbit-constant aligned bases for the width-one and width-three Golay lifts."""

import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from build_controls import check_matrix, gos_array
from reduction import prime_power
from replay_conference_factors import field_labels, product_class_counts, product_labels
from search_2876 import group_tables

INPUTS = {
    2876: ((1, (359,), (1,)), (1, (359,), (2,))),
    3004: ((1, (3, 125), (1, 2)), (1, (3, 125), (2, 2))),
    5892: ((3, (5, 49), (1, 2)), (3, (5, 49), (2, 2)), (3, (5, 7, 7), (1, 1, 1))),
}
RECEIPT = Path("results/aligned_golay_bases_20261210.json")


def partition(fields, indices, cyclic_factors, split_points):
    if not cyclic_factors and not split_points:
        dims, labels = product_labels(fields, indices)
        counts, inverse, sizes = product_class_counts(fields, indices)
        return dims, labels, counts[1:], inverse, sizes

    dims, labels = (), np.zeros(1, dtype=int)
    for q, index in zip(fields, indices, strict=True):
        if q in cyclic_factors:
            prime, exponent = prime_power(q)
            if exponent < 2 or index != 1:
                raise ValueError("cyclic prime powers use full unit orbits")
            group, inner = (q,), np.empty(q, dtype=int)
            inner[0] = 0
            for value in range(1, q):
                point, valuation = value, 0
                while point % prime == 0:
                    valuation += 1
                    point //= prime
                inner[value] = 1 + valuation
        else:
            group, inner = field_labels(q, index)
        dims += group
        labels = ((int(inner.max()) + 1) * labels[:, None] + inner[None, :]).ravel()
    for point in split_points:
        if not 0 < point < len(labels):
            raise ValueError("split points must be nonzero group coordinates")
        labels[point] = int(labels.max()) + 1
    _, labels = np.unique(labels, return_inverse=True)
    sizes = np.bincount(labels)
    width = len(sizes)
    plus, inverse = group_tables(dims)
    _, representatives = np.unique(labels, return_index=True)
    negative = labels[inverse[representatives]]
    if not np.array_equal(labels[inverse], negative[labels]):
        raise ValueError("the partition must be preserved by inversion")
    counts = np.array([np.bincount(width * labels + labels[shift], minlength=width ** 2).reshape(width, width)
                       for shift in plus[1:]])
    return dims, labels, np.unique(counts, axis=0), negative, sizes


def search(order, lift_width, fields, indices, stop=lambda: False, *, cyclic_factors=(), split_points=()):
    dims, labels, forms, inverse, sizes = partition(fields, indices, cyclic_factors, split_points)
    size, width = len(labels), len(sizes)
    if size % 2 != 1 or order != 4 * lift_width * (2 * size + 1):
        raise ValueError("wrong odd group order for the target")
    full = (1 << width) - 1
    nonzero = full ^ 1

    @cache
    def words(mask, line_sum):
        positions = [i for i in range(width) if mask & (1 << i)]
        rows = np.zeros((1 << len(positions), width), dtype=np.int64)
        if positions:
            codes = np.arange(len(rows), dtype=np.int64)[:, None]
            rows[:, positions] = 1 - 2 * ((codes >> np.arange(len(positions))) & 1)
        if line_sum is not None:
            rows = rows[rows @ sizes == line_sum]
        paf = np.einsum("bi,sij,bj->bs", rows, forms, rows) % 256
        return {bytes(key): row for key, row in zip(paf.astype(np.uint8), rows, strict=True)}

    @cache
    def pair(mask, total, second_sum):
        flipped = total ^ mask
        first_sum = None if second_sum is None else second_sum[0]
        next_sum = None if second_sum is None else second_sum[1]
        result = {}
        for left, right in product(words(mask, first_sum).items(), words(flipped, next_sum).items()):
            key = bytes((a + b) % 256 for a, b in zip(left[0], right[0], strict=True))
            result.setdefault(key, (left[1], right[1]))
        return result

    first = {}
    metrics = {"aligned_supports_12": 0, "aligned_supports_34": 0,
               "u_matches_mod128": 0, "uv_matches_mod256": 0}
    for mask in range(0, full + 1, 2):
        if stop():
            raise InterruptedError
        inverse_mask = sum(1 << int(inverse[i]) for i in range(width) if mask & (1 << i))
        if inverse_mask != mask:
            continue
        signatures = pair(mask, nonzero, (0, 0))
        if signatures:
            metrics["aligned_supports_12"] += 1
        for key, values in signatures.items():
            projection = bytes(value % 128 for value in key)
            first.setdefault(projection, []).append((mask, key, values))

    receipt = {"order": order, "odd_group": list(dims), "fields": list(fields), "indices": list(indices),
               "lift_width": lift_width, "modulus": 512, "orbit_sizes": sizes.tolist(),
               "u_sums": [0, 0, 1, 0]}
    if cyclic_factors:
        receipt["cyclic_factors"] = list(cyclic_factors)
    if split_points:
        receipt["split_points"] = list(split_points)
    # Inversion preserves the autocorrelations and sums of word 4. Use its reversed word
    # during the search, so its support is the literal complement of word 3.
    for mask in range(full + 1):
        if stop():
            raise InterruptedError
        signatures = pair(mask, full, (1, 0))
        if signatures:
            metrics["aligned_supports_34"] += 1
        for key, right_u in signatures.items():
            desired = bytes((-2 - value) % 128 for value in key)
            for first_mask, left_key, left_u in first.get(desired, ()):
                metrics["u_matches_mod128"] += 1
                first_v = pair(full ^ first_mask, nonzero, None)
                fourth_v = pair(full ^ mask, full, None)
                desired = bytes((-2 - a - b) % 256 for a, b in zip(left_key, key, strict=True))
                for left_v_key, left_v in first_v.items():
                    right_v_key = bytes((a - b) % 256 for a, b in zip(desired, left_v_key, strict=True))
                    if right_v_key not in fourth_v:
                        continue
                    metrics["uv_matches_mod256"] += 1
                    right_v = fourth_v[right_v_key]
                    u = np.array([*left_u, right_u[0], right_u[1][inverse]], dtype=int)
                    v = np.array([*left_v, right_v[0], right_v[1][inverse]], dtype=int)
                    return {**receipt, **metrics, "status": "ALIGNED_BASE",
                            "u_orbit_words": u.tolist(), "v_orbit_words": v.tolist(),
                            **verify_base(order, lift_width, dims, labels, u, v)}
    return {**receipt, **metrics, "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED"}


def verify_base(order, lift_width, dims, labels, u, v):
    u, v = u[:, labels], v[:, labels]
    plus, inverse = group_tables(dims)
    support = (u != 0)
    if not np.all(np.abs(u) + np.abs(v) == 1) or not np.array_equal(support[:2], support[:2, inverse]):
        raise ValueError("the aligned supports differ")
    if not np.array_equal(support[3], ~support[2, inverse]) or tuple(u.sum(axis=1)) != (0, 0, 1, 0):
        raise ValueError("wrong aligned support or line sums")
    if support.sum() != 2 * len(labels) - 1:
        raise ValueError("wrong total support")
    a = np.einsum("ksx,kx->s", u[:, plus[1:]], u)
    b = np.einsum("ksx,kx->s", v[:, plus[1:]], v)
    if np.any((a + 2) % 128) or np.any((a + b + 2) % 256):
        raise ValueError("the aligned base fails its independent correlations")
    if lift_width == 3:
        from replay_aligned_golay_border import assemble
        report = assemble(dims, u, v)
        if report["order"] != order:
            raise ValueError("wrong order after the aligned lift")
        return {"base_shifts_checked": len(a), "full_matrix": report}
    if lift_width != 1:
        return {"base_shifts_checked": len(a)}
    from search_bordered_cosets import BORDER, E, F
    words = np.hstack((u + v, u - v))[[2, 0, 1, 3]]
    group = (2, *dims)
    plus, inverse = group_tables(group)
    ones = np.ones((1, len(labels) * 2), dtype=np.int8)
    matrix = np.block([[BORDER, np.kron(E, ones)],
                       [np.kron(F, ones.T), gos_array(words, plus[inverse], inverse)]])
    report = check_matrix(matrix)
    if report["order"] != order or not all(report[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("the complete matrix fails a Gram check")
    return {"base_shifts_checked": len(a), "full_matrix": report}


def replay(path=RECEIPT):
    rows = json.loads(path.read_bytes())["finished"]
    for row in rows:
        actual = search(row["order"], row["lift_width"], tuple(row["fields"]), tuple(row["indices"]),
                        cyclic_factors=row.get("cyclic_factors", ()), split_points=row.get("split_points", ()))
        if actual != row:
            raise ValueError(f"the stored scope does not reproduce: {row['order']}, {row['indices']}")
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=RECEIPT)
    args = parser.parse_args()
    print(json.dumps({"replayed": replay(args.replay)}))


if __name__ == "__main__":
    main()
