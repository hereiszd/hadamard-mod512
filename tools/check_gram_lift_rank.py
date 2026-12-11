"""Check the binary Gram defects of three published mod-256 matrices."""

import argparse
import json
from hashlib import sha256
from math import gcd
from pathlib import Path

import numpy as np

from build_controls import matrix_packed
from search_3004 import published_matrix


YUM = Path("data/sources/yum")
RECEIPT = Path("results/gram_lift_rank_20261209.json")


def binary_rank(rows, stop):
    pivots = {}
    for i, value in enumerate(rows):
        if i % 64 == 0 and stop():
            raise InterruptedError
        while value:
            top = value.bit_length()
            if top not in pivots:
                pivots[top] = value
                break
            value ^= pivots[top]
    return len(pivots)


def defect_vectors(bits, stop):
    order = len(bits)
    vectors = [int.from_bytes(row, "little") for row in np.packbits(bits, axis=1, bitorder="little")]
    defects = [0] * order
    bad, divisor = 0, 0
    for i, value in enumerate(vectors):
        if i % 64 == 0 and stop():
            raise InterruptedError
        index = 1 << i
        for j, earlier in enumerate(vectors[:i]):
            dot = order - 2 * (value ^ earlier).bit_count()
            divisor = gcd(divisor, dot)
            if dot % 512:
                if dot % 256:
                    raise ValueError("the given matrix is not mod 256")
                defects[i] |= 1 << j
                defects[j] |= index
                bad += 1
    return defects, bad, divisor


def gram_defect(bits, stop):
    order = len(bits)
    defects, bad, divisor = defect_vectors(bits, stop)
    rank = binary_rank(defects, stop)
    rank_plus_identity = binary_rank((row ^ (1 << i) for i, row in enumerate(defects)), stop)
    return {
        "off_diagonal_pairs": order * (order - 1) // 2, "input_gcd": divisor,
        "nonzero_defect_pairs": bad, "defect_rank_mod2": rank,
        "defect_plus_identity_rank_mod2": rank_plus_identity,
        "one_eigenspace_dimension_mod2": order - rank_plus_identity,
        "minimum_rational_rank_of_sign_matrix_change": (rank + 1) // 2,
    }


def check(order, stop):
    width = (order + 7) // 8
    if order == 2876:
        source = YUM / "M256_2876.packed"
        raw = source.read_bytes()
    else:
        source = YUM / "dyadic_verified.json"
        item = json.loads(source.read_bytes())[str(order)]
        matrix, _ = published_matrix(item)
        raw = matrix_packed(matrix)
    bits = np.unpackbits(np.frombuffer(raw, dtype=np.uint8).reshape(order, width),
                         axis=1, bitorder="little")[:, :order]
    return {
        "order": order, "source": source.as_posix(), "sha256_packed_rows": sha256(raw).hexdigest(),
        "rows": gram_defect(bits, stop), "columns": gram_defect(bits.T, stop),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--orders", type=int, nargs="+", choices=(2876, 3004, 5308), default=(2876, 3004, 5308))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    stop = args.stop_file.exists if args.stop_file else lambda: False
    results = []
    try:
        for order in args.orders:
            if stop():
                return
            result = check(order, stop)
            results.append(result)
            print(json.dumps(result), flush=True)
            if args.output:
                temp = args.output.with_suffix(".tmp")
                temp.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
                temp.replace(args.output)
    except InterruptedError:
        return
    if not args.output and results != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the Gram defects did not reproduce")


if __name__ == "__main__":
    main()
