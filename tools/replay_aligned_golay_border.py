"""Rebuild the width-three aligned Golay border and its exact controls."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from build_controls import check_matrix, gos_array
from replay_conference_factors import product_labels
from search_2876 import group_tables

RECEIPT = Path("results/aligned_golay_width3_border_20261210.json")
BASE_SHA256 = "782e0e9a4c7c9216b3541dda94ac9c09e6db14ac14b3232674bb1241af330756"
SOURCE = "https://github.com/yairlv/hadamard-6876/blob/7af833ec1cea455833e73c657e8ae567ffd82167/base-95.json"


def width_three_words(u, v, inverse):
    """Apply the length-one binary Golay pair in the order-three coordinate."""
    u1, u2, u3, u4 = u
    v1, v2, v3, v4 = v
    zero = np.zeros_like(u1)
    U = np.array([[-u3 + u4[inverse], u1, zero], [u2, zero, u3[inverse] + u4],
                  [u2, u1[inverse], -u4], [u2, -u1[inverse], -u3[inverse]]])
    V = np.array([[zero, v1[inverse], v3[inverse] - v4], [v2[inverse], -v3 - v4[inverse], zero],
                  [v2, v1[inverse], v4], [v2, -v1[inverse], v3[inverse]]])
    words = np.stack((U + V, U - V), axis=2).reshape(4, -1)
    if not np.isin(words, (-1, 1)).all():
        raise ValueError("the lift produced a non-sign entry")
    return words.astype(np.int8)


def verify_frame(frame):
    forward, inverse = group_tables((3,))
    compression = gos_array(np.array([[-2, 0, 0], [0, 0, 2], [0, 0, 0], [0, 0, -2]]),
                            forward[inverse], inverse)
    identity = 12 * np.eye(12, dtype=int)
    K, E, F = (np.array(frame[name], dtype=int) for name in ("K", "E", "F"))
    for block in (K, E, F):
        if block.shape != (12, 12) or not np.isin(block, (-1, 1)).all():
            raise ValueError("invalid border signs or dimensions")
        if not np.array_equal(block @ block.T, identity) or not np.array_equal(block.T @ block, identity):
            raise ValueError("a border Gram failed")
    if not np.array_equal(compression, frame["compressed"]):
        raise ValueError("the compressed core differs")
    if np.any(K @ F.T + E @ compression.T) or np.any(K.T @ E + F.T @ compression):
        raise ValueError("a mixed border Gram failed")
    return K.astype(np.int8), E.astype(np.int8), F.astype(np.int8)


def assemble(dims, u, v, frame=None):
    if frame is None:
        frame = json.loads(RECEIPT.read_bytes())["frame"]
    K, E, F = verify_frame(frame)
    _, inverse = group_tables(dims)
    words = width_three_words(u, v, inverse)
    plus, inverse = group_tables((3, 2, *dims))
    fibre = 2 * u.shape[1]
    expected = np.asarray(frame["compressed"])
    quotient_add, quotient_inverse = group_tables((3,))
    quotient_words = words.reshape(4, 3, fibre).sum(axis=2)
    if not np.array_equal(gos_array(quotient_words, quotient_add[quotient_inverse], quotient_inverse), expected):
        raise ValueError("the new base has the wrong compression")
    ones = np.ones((1, fibre), dtype=np.int8)
    matrix = np.block([[K, np.kron(E, ones)],
                       [np.kron(F, ones.T), gos_array(words, plus[inverse], inverse)]])
    report = check_matrix(matrix)
    if not all(report[side]["mod512"] for side in ("rows", "columns")):
        raise ValueError("one of the complete Grams failed")
    return report


def controls(frame, base95):
    from check_aligned_golay_bases import search

    small = search(28, 1, (3,), (2,))
    dims, labels = product_labels((3,), (2,))
    u = np.array(small["u_orbit_words"])[:, labels]
    v = np.array(small["v_orbit_words"])[:, labels]
    small_report = assemble(dims, u, v, frame)
    symbols = {"0": 0, "+": 1, "-": -1}
    source = np.array([[[symbols[c] for c in word] for word in pair] for pair in base95])
    if source.shape != (4, 2, 95):
        raise ValueError("invalid published control dimensions")
    large = assemble((95,), source[:, 0], source[:, 1], frame)
    for report in (small_report, large):
        if any(report[side]["max_abs_off_diagonal"] for side in ("rows", "columns")):
            raise ValueError("a width-three exact control failed")
    return [small_report, large]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frame", type=Path)
    parser.add_argument("--base-archive", type=Path)
    args = parser.parse_args()
    if args.frame is not None:
        archive = args.base_archive.read_bytes()
        if sha256(archive).hexdigest() != BASE_SHA256:
            raise ValueError("the Lavi base digest differs")
        frame = json.loads(args.frame.read_bytes())
        base95 = json.loads(archive)["base"]
        receipt = {"frame": frame, "base95": base95, "base95_source": SOURCE,
                   "base95_sha256": BASE_SHA256, "base95_author": "Yair Lavi", "base95_license": "CC BY 4.0",
                   "controls": controls(frame, base95)}
        RECEIPT.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    else:
        receipt = json.loads(RECEIPT.read_bytes())
        if receipt["controls"] != controls(receipt["frame"], receipt["base95"]):
            raise ValueError("the width-three control reports differ")
    print(json.dumps([{"order": r["order"], "row_pairs": r["rows"]["pairs_checked"],
                       "column_pairs": r["columns"]["pairs_checked"]} for r in receipt["controls"]]))


if __name__ == "__main__":
    main()
