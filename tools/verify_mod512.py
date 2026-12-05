"""Check packed sign matrices using exact Hamming distances and integer gcds."""

import argparse
import json
from hashlib import sha256
from math import gcd
from pathlib import Path


def gram_summary(vectors, order):
    common_divisor = bad_pairs = max_abs = 0
    first_failure = None
    for i, left in enumerate(vectors):
        for j in range(i):
            dot = order - 2 * (left ^ vectors[j]).bit_count()
            common_divisor = gcd(common_divisor, dot)
            max_abs = max(max_abs, abs(dot))
            if dot % 512:
                bad_pairs += 1
                if first_failure is None:
                    first_failure = {"indices_zero_based": [j, i], "dot": dot}
    return {
        "pairs_checked": order * (order - 1) // 2,
        "gcd": common_divisor,
        "max_abs_off_diagonal": max_abs,
        "mod512": bad_pairs == 0,
        "bad_pairs_mod512": bad_pairs,
        "first_failure_mod512": first_failure,
    }


def verify_packed(data, order):
    if order < 1:
        raise ValueError("matrix order must be positive")
    width = (order + 7) // 8
    if len(data) != order * width:
        raise ValueError(f"expected {order * width} bytes for order {order}")
    packed_rows = memoryview(data)
    rows = []
    columns = [bytearray(width) for _ in range(order)]
    for i in range(order):
        row = packed_rows[i * width : (i + 1) * width]
        value = int.from_bytes(row, "little")
        if value >> order:
            raise ValueError(f"nonzero padding bits on row {i}")
        rows.append(value)
        byte_index, bit_index = divmod(i, 8)
        for j in range(order):
            bit = (row[j // 8] >> (j % 8)) & 1
            columns[j][byte_index] |= bit << bit_index
    column_words = [int.from_bytes(column, "little") for column in columns]
    return {
        "order": order,
        "encoding": "row major, 1 for -1, least significant bit first, zero padding per row",
        "sha256_packed_rows": sha256(data).hexdigest(),
        "rows": gram_summary(rows, order),
        "columns": gram_summary(column_words, order),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("order", type=int)
    parser.add_argument("--require", choices=("row", "both", "none"), default="both")
    args = parser.parse_args()
    result = verify_packed(args.matrix.read_bytes(), args.order)
    print(json.dumps(result, indent=2))
    if args.require == "none":
        return 0
    passes = result["rows"]["mod512"] and (
        args.require == "row" or result["columns"]["mod512"]
    )
    return 0 if passes else 1


if __name__ == "__main__":
    raise SystemExit(main())
