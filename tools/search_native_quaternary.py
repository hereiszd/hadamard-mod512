"""Search skew-Hermitian quaternary conference cores modulo 256."""

import argparse
import json
from math import prod
from pathlib import Path

import numpy as np

from build_controls import check_matrix
from replay_conference_factors import product_class_counts, product_labels
from search_2876 import group_tables


REAL = np.array([1, 0, -1, 0, 0], dtype=np.int32)
IMAG = np.array([0, 1, 0, -1, 0], dtype=np.int32)


def doubling_classes(group, labels):
    coords = np.indices(group, dtype=np.int32).reshape(len(group), len(labels))
    translate = labels[np.ravel_multi_index((2 * coords) % np.array(group)[:, None], group)]
    representatives = [int(np.flatnonzero(labels == i)[0]) for i in range(int(labels.max()) + 1)]
    doubled = translate[representatives]
    if not np.array_equal(translate, doubled[labels]):
        raise ValueError("doubling does not permute the coset partition")
    return doubled


def search(fields, indices, stop):
    group, labels = product_labels(fields, indices)
    doubled = doubling_classes(group, labels)
    counts, inverse, sizes = product_class_counts(fields, indices)
    radices = [(i, j, 2 if i == j else 4) for i, j in enumerate(inverse) if 0 < i <= j]
    assignments = prod(radix for _, _, radix in radices)
    seen_decimations = seen_sums = 0
    q = len(labels)
    result = {"order": 2 * (q + 1), "core_order": q, "group": list(group), "fields": list(fields),
              "indices": list(indices), "core_modulus": 256, "hadamard_modulus": 512,
              "nonzero_orbits": len(sizes) - 1, "phase_assignments": assignments}
    for start in range(0, assignments, 4096):
        if stop():
            return {**result, "status": "CHECKPOINT", "assignments_checked": start}
        number = np.arange(start, min(start + 4096, assignments), dtype=np.int32)
        phase = np.full((len(number), len(sizes)), 4, dtype=np.int8)
        for i, j, radix in radices:
            digit = number % radix
            number //= radix
            if i == j:
                phase[:, i] = 1 + 2 * digit
            else:
                phase[:, i], phase[:, j] = digit, (2 - digit) % 4
        phase = phase[np.all((phase ^ phase[:, doubled]) % 2 == 0, axis=1)]
        seen_decimations += len(phase)
        phase = phase[(REAL[phase] @ sizes % 256 == 0) & (IMAG[phase] @ sizes % 256 == 0)]
        seen_sums += len(phase)
        for block in counts[1:]:
            if len(phase) == 0:
                break
            real, imag = REAL[phase], IMAG[phase]
            p, q_values = real @ block, imag @ block
            real_corr = np.sum(p * real + q_values * imag, axis=1)
            imag_corr = np.sum(q_values * real - p * imag, axis=1)
            phase = phase[((real_corr + 1) % 256 == 0) & (imag_corr % 256 == 0)]
        if len(phase):
            return {**result, "status": "CORRELATION_MATCH", "phase_exponents": phase[0].tolist()}
    return {**result, "status": "EXCLUDED", "assignments_checked": assignments,
            "doubling_compatible": seen_decimations, "line_sum_compatible": seen_sums,
            "rows": "EXCLUDED", "columns": "EXCLUDED"}


def verify(case):
    group, labels = product_labels(case["fields"], case["indices"])
    q = len(labels)
    if list(group) != case["group"] or case["order"] != 2 * (q + 1):
        raise ValueError("incorrect conference witness dimensions")
    phase = np.asarray(case["phase_exponents"])
    if len(phase) != int(labels.max()) + 1 or phase[0] != 4 or np.any((phase[1:] < 0) | (phase[1:] > 3)):
        raise ValueError("phase exponents outside the prescribed alphabet")
    x, y = REAL[phase[labels]], IMAG[phase[labels]]
    axes = np.array(group, dtype=np.int32)
    coords = np.indices(group, dtype=np.int32).reshape(len(group), q).T
    inverse = np.ravel_multi_index((-coords % axes).T, group)
    if not np.array_equal(x, -x[inverse]) or not np.array_equal(y, y[inverse]):
        raise ValueError("the core is not skew-Hermitian")
    if x.sum() % 256 or y.sum() % 256:
        raise ValueError("the core line sums fail the bordered Gram")
    grams = {}
    for side, sign in (("rows", 1), ("columns", -1)):
        for start in range(0, q, 64):
            shifts = coords[start:start + 64]
            translate = np.ravel_multi_index(((coords[None, :, :] + sign * shifts[:, None, :]) % axes)
                                            .transpose(2, 0, 1), group)
            real = (x[translate] @ x) + (y[translate] @ y)
            imag = (x[translate] @ y) - (y[translate] @ x)
            expected = np.full(len(shifts), -1, dtype=np.int64)
            if start == 0:
                expected[0] = q - 1
            if np.any((real - expected) % 256) or np.any(imag % 256):
                raise ValueError(f"the complex {side} Gram fails a nonzero shift")
        grams[side] = {"shifts": q, "core_mod256": True, "hadamard_mod512": True}
    record = {"structured_gram": grams}
    if case["order"] <= 12000:
        plus, inverse = group_tables(group)
        r = np.eye(q + 1, dtype=np.int8)
        h = np.zeros_like(r)
        r[0, 1:], r[1:, 0] = 1, -1
        r[1:, 1:] += x[plus[inverse]].astype(np.int8)
        h[1:, 1:] = y[plus[inverse]].astype(np.int8)
        matrix = np.block([[r - h, r + h], [r + h, h - r]])
        full = check_matrix(matrix)
        if not all(full[side]["mod512"] for side in ("rows", "columns")):
            raise ValueError("the realification fails one of the two Grams")
        record["full_matrix"] = full
    return record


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
        recovered = verify(stored)
        if any(stored[key] != value for key, value in recovered.items()):
            raise ValueError("stored conference witness differs on replay")
        print(json.dumps(recovered))
        return
    if (not args.fields or not args.indices or args.output is None or len(args.fields) != len(args.indices)
            or prod(args.fields) % 4 != 1 or prod(i + 1 for i in args.indices) > 19):
        parser.error("supply a field product of size 1 modulo 4, at most 19 orbits and an output path")
    record = search(args.fields, args.indices, args.stop_file.exists if args.stop_file else lambda: False)
    if record["status"] == "CORRELATION_MATCH":
        args.output.with_suffix(".candidate.json").write_text(json.dumps(record) + "\n", encoding="utf-8")
        record.update(verify(record), status="PROVED")
    args.output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(record))


if __name__ == "__main__":
    main()
