"""Independently evaluate both Grams of a packed sign matrix using int32 products."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np


def stats(matrix):
    order = len(matrix)
    common_divisor = 0
    bad = 0
    for start in range(0, order, 128):
        stop = min(order, start + 128)
        product = matrix[start:stop] @ matrix.T
        rows = np.arange(stop - start)
        diagonal = product[rows, start + rows]
        if np.any(diagonal != order):
            raise ValueError("unexpected diagonal Gram entries")
        product[rows, start + rows] = 0
        common_divisor = int(np.gcd(common_divisor, np.gcd.reduce(product.ravel())))
        bad += int(np.count_nonzero(product % 512))
    if bad % 2:
        raise ValueError("unexpected count of off-diagonal Gram failures")
    return {"gcd": common_divisor, "bad_pairs_mod512": bad // 2, "gram_entries_checked": order * order}


def verify(path, order):
    if not 0 < order < 2**31:
        raise ValueError("matrix order exceeds signed int32 inner-product range")
    data = path.read_bytes()
    bits = np.frombuffer(data, dtype=np.uint8).reshape(order, (order + 7) // 8)
    unpacked = np.unpackbits(bits, axis=1, bitorder="little")
    if np.any(unpacked[:, order:]):
        raise ValueError("unexpected nonzero padding")
    matrix = 1 - 2 * unpacked[:, :order].astype(np.int32)
    return {
        "order": order, "sha256_packed_rows": sha256(data).hexdigest(),
        "rows": stats(matrix), "columns": stats(np.ascontiguousarray(matrix.T)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("order", type=int)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(verify(args.matrix, args.order), indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(result + "\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
