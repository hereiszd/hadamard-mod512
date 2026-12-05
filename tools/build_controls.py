"""Rebuild the 2676 splice and verify the published 2876 mod-256 control."""

import argparse
import gzip
import json
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

from reduction import check_coupling
from verify_mod512 import verify_packed

F2 = np.array([[1, -1], [1, 1]], dtype=np.int8)
F4 = np.array([[1, -1, -1, -1], [1, 1, -1, 1], [1, 1, 1, -1], [1, -1, 1, 1]], dtype=np.int8)
A2 = np.array([[1, 1], [1, -1]], dtype=np.int8)


def matrix_packed(matrix):
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not np.isin(matrix, (-1, 1)).all():
        raise ValueError("expected a square sign matrix")
    return np.packbits(matrix < 0, axis=1, bitorder="little").tobytes()


def check_matrix(matrix):
    return verify_packed(matrix_packed(matrix), len(matrix))


def read_math74_matrix(path, order):
    from PIL import Image

    with Image.open(path) as image:
        width, height = image.size
        if image.mode != "P" or width != height or width < order or width % order:
            raise ValueError(f"unexpected PNG mode or shape in {path}")
        pixels = np.asarray(image)
    if not np.array_equal(np.unique(pixels), [0, 1]):
        raise ValueError(f"unexpected palette indices in {path}")
    scale = width // order
    blocks = pixels.reshape(order, scale, order, scale)
    entries = blocks[:, 0, :, 0]
    if not np.all(blocks == entries[:, None, :, None]):
        raise ValueError(f"image cells do not form uniform {scale}x{scale} blocks in {path}")
    return np.where(entries == 0, 1, -1).astype(np.int8), scale


def exact_from_png(path, order, source):
    matrix, scale = read_math74_matrix(path, order)
    report = check_matrix(matrix)
    if report["rows"]["gcd"] or report["columns"]["gcd"]:
        raise ValueError(f"ordinary Hadamard verification failed for {path}")
    report["source"] = source
    report["source_sha256"] = sha256(path.read_bytes()).hexdigest()
    report["pixels_per_entry"] = scale
    return matrix, report


def exact_from_hanson():
    path = Path("data/sources/hanson/H_2396.txt.gz")
    original = gzip.decompress(path.read_bytes())
    digest = sha256(original).hexdigest()
    if digest != "5541488d9d8542767e99d419aa0bb9677a2fe9a1aa647604a506883570bc45b1":
        raise ValueError("the order-2396 data differ from the published matrix")
    lines = original.splitlines()
    if len(lines) != 2396 or any(len(line) != 2396 for line in lines):
        raise ValueError("invalid dimensions in the order-2396 data")
    alphabet = np.frombuffer(b"".join(lines), dtype=np.uint8).reshape(2396, 2396)
    if not np.isin(alphabet, (ord("+"), ord("-"))).all():
        raise ValueError("invalid sign characters in the order-2396 data")
    matrix = np.where(alphabet == ord("+"), 1, -1).astype(np.int8)
    report = check_matrix(matrix)
    if report["rows"]["gcd"] or report["columns"]["gcd"]:
        raise ValueError("ordinary Hadamard verification failed for order 2396")
    report["source"] = "https://doi.org/10.5281/zenodo.24761030"
    report["source_uncompressed_sha256"] = digest
    return report


def prescribed_corner(matrix, corner):
    """Use the first t rows and choose columns and switches for a given corner."""
    t = len(corner)
    normalized = matrix * matrix[0]
    first_columns = {}
    for j in range(len(matrix)):
        first_columns.setdefault(tuple(normalized[:t, j]), j)
    target = corner * corner[0]
    for tail in product((1, -1), repeat=t - 1):
        signs = np.array((1, *tail), dtype=np.int8)
        patterns = [tuple(column * signs) for column in target.T]
        if not all(pattern in first_columns for pattern in patterns):
            continue
        columns = [first_columns[pattern] for pattern in patterns]
        selected = set(columns)
        permutation = columns + [j for j in range(len(matrix)) if j not in selected]
        switched = normalized[:, permutation].copy()
        switched[:t] *= signs[:, None]
        switched[:, :t] *= corner[0]
        if not np.array_equal(switched[:t, :t], corner):
            raise ValueError("corner normalization failed")
        return switched, {
            "input_columns_zero_based": columns,
            "leading_row_signs": signs.tolist(),
            "leading_column_signs_after_row0_normalization": corner[0].tolist(),
        }
    raise ValueError("no suitable corner in the selected rows")


def splice(inputs, coupling, modulus=512):
    b, d = coupling["b"], coupling["d"]
    n = sum(len(matrix) - d for matrix in inputs)
    if b != len(inputs) or any(len(matrix) <= d or (len(matrix) - n) % modulus for matrix in inputs):
        raise ValueError("incompatible splice orders")
    corner = np.ones((1, 1), dtype=np.int8) if d == 1 else A2
    if any(not np.array_equal(matrix[:d, :d], corner) for matrix in inputs):
        raise ValueError("an input lacks the specified corner")
    p = np.array(coupling["P"], dtype=np.int8).reshape(b, d, b, d)
    parts = [(h[d:, d:], (h[d:, :d] @ corner) // d, h[:d, d:]) for h in inputs]
    return np.block([
        [di if i == j else ei @ p[i, :, j, :] @ bj for j, (_, _, bj) in enumerate(parts)]
        for i, (di, ei, _) in enumerate(parts)
    ])


def paley_skew_prime(q):
    """Construct Paley I at the prime q, which must be 3 mod 4."""
    chi = np.full(q, -1, dtype=np.int8)
    chi[np.arange(1, q, dtype=np.int64) ** 2 % q] = 1
    chi[0] = 0
    locations = np.arange(q)
    matrix = np.eye(q + 1, dtype=np.int8)
    matrix[0, 1:] = 1
    matrix[1:, 0] = -1
    matrix[1:, 1:] += chi[(locations[None, :] - locations[:, None]) % q]
    return matrix


def gos_array(words, differences, inversion):
    w = [word[differences] for word in words]
    if len(w) == 2:
        a, b = w
        br = b[:, inversion]
        return np.block([[a, -br], [br, a]])
    a, b, c, d = w
    br, cr, dr = b[:, inversion], c[:, inversion], d[:, inversion]
    btr, ctr, dtr = b.T[:, inversion], c.T[:, inversion], d.T[:, inversion]
    return np.block([
        [a, -br, -cr, -dr],
        [br, a, -dtr, ctr],
        [cr, dtr, a, -btr],
        [dr, -ctr, btr, a],
    ])


def inflate(seed, patch, group_order, rank):
    return np.block([
        [patch, np.repeat(seed[:rank, rank:], group_order, axis=0)],
        [np.repeat(seed[rank:, :rank], group_order, axis=1), seed[rank:, rank:]],
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    report = {"method": "integer bitset Hamming distances", "math74_seeds": {}}
    for order in (116, 628, 1652):
        name = f"Hadamard_{order:04d}.png"
        path = Path("data/sources/math74") / name
        source = f"https://www.math74.com/Hadamard/{(order - 1) // 1000:02d}/{name}"
        matrix, result = exact_from_png(path, order, source)
        report["math74_seeds"][order] = result
        if order == 116:
            small, small_normalization = prescribed_corner(matrix, A2)
        if order == 1652:
            large, large_normalization = prescribed_corner(matrix, A2)
    couplings = json.loads(Path("data/sources/yum/couplings.json").read_text(encoding="utf-8"))
    coupling, = [item for item in couplings if (item["b"], item["d"]) == (10, 2)]
    check_coupling(coupling)
    assembled = splice([large] + [small] * 9, coupling)
    packed = matrix_packed(assembled)
    result = verify_packed(packed, 2676)
    if not (result["rows"]["mod512"] and result["columns"]["mod512"]):
        raise ValueError("the 2676 control failed")
    report["splice_2676"] = {
        **result, "b": 10, "d": 2, "input_orders": [1652] + [116] * 9,
        "normalization_116": small_normalization, "normalization_1652": large_normalization,
        "coupling_file": "data/sources/yum/couplings.json",
    }
    (args.output / "H2676.packed").write_bytes(packed)
    yum_path = Path("data/sources/yum/M256_2876.packed")
    yum_result = verify_packed(yum_path.read_bytes(), 2876)
    if (
        yum_result["sha256_packed_rows"] != "afe10d8701dbd8207ffba84c58e63938c7480a79e7fb3c33626bfa1d4e244ba0"
        or (yum_result["rows"]["gcd"], yum_result["columns"]["gcd"]) != (256, 256)
    ):
        raise ValueError("the published 2876 control differs from Yum's record")
    report["published_2876"] = yum_result
    report["hanson_2396"] = exact_from_hanson()
    report_path = args.output / "controls.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    controls = {}
    for item in (*report["math74_seeds"].values(), report["hanson_2396"], result):
        controls[item["order"]] = {
            "status": "verified_mod512_two_sided" if item["rows"]["gcd"] else "verified_exact",
            "source": report_path.as_posix(),
            "rows_gcd": item["rows"]["gcd"],
            "columns_gcd": item["columns"]["gcd"],
            "matrix_sha256": item["sha256_packed_rows"],
        }
    (args.output / "local_witnesses.json").write_text(
        json.dumps(controls, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "2676": [result["rows"]["gcd"], result["columns"]["gcd"]],
        "2396": [report["hanson_2396"]["rows"]["gcd"], report["hanson_2396"]["columns"]["gcd"]],
        "2876": [yum_result["rows"]["gcd"], yum_result["columns"]["gcd"]],
        "report": report_path.as_posix(),
    }))


if __name__ == "__main__":
    main()
