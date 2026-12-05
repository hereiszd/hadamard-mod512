"""Replay Yum's cyclic or multigroup Goethals-Seidel certificates modulo 512."""

import argparse
import json
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path

SOURCE = "https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/"


def cyclic_paf(words):
    length = len(words[0])
    mask = (1 << length) - 1
    bits = []
    for word in words:
        packed = bytearray((length + 7) // 8)
        for index, sign in enumerate(word):
            if sign < 0:
                packed[index // 8] |= 1 << (index % 8)
        bits.append(int.from_bytes(packed, "little"))
    extended = [word | (word << length) for word in bits]
    return [
        4 * length - 2 * sum((word ^ ((doubled >> shift) & mask)).bit_count()
                             for word, doubled in zip(bits, extended, strict=True))
        for shift in range(length)
    ]


def replay(path):
    data = path.read_bytes()
    schema = json.loads(data)
    order, groups = schema["order"], schema["W"]
    lengths = [len(words[0]) for words in groups]
    total_length = sum(lengths)
    if order != 4 * total_length or not groups:
        raise ValueError(f"wrong total sequence length for order {order}")
    sums = []
    diagonal_gcds = []
    checks = 0
    for length, words in zip(lengths, groups, strict=True):
        if length < 1 or len(words) != 4 or any(len(word) != length for word in words):
            raise ValueError(f"wrong quadruple size for order {order}")
        if any(type(sign) is not int or sign not in (-1, 1) for word in words for sign in word):
            raise ValueError(f"invalid sign for order {order}")
        correlations = cyclic_paf(words)
        if correlations[0] != 4 * length:
            raise ValueError(f"wrong zero-shift correlation for order {order}")
        diagonal_gcd = gcd(*(value + 4 * (total_length - length) for value in correlations[1:]))
        if diagonal_gcd % 512:
            raise ValueError(f"mod-512 periodic correlation failed for order {order}")
        sums.append([sum(word) for word in words])
        diagonal_gcds.append(diagonal_gcd)
        checks += length - 1
    for a, b in combinations(range(len(groups)), 2):
        differences = {((r - s) % 512) for r, s in zip(sums[a], sums[b], strict=True)}
        cross_gram = sum(sums[a]) + sum(sums[b]) + 4 * (total_length - lengths[a] - lengths[b])
        if len(differences) != 1 or cross_gram % 512:
            raise ValueError(f"mod-512 inter-group equation failed for order {order}, groups {a} and {b}")
    result = {
        "order": order, "status": "verified_mod512_two_sided",
        "source": f"results/yum_gs_replay.json (order {order})",
        "certificate_source": SOURCE + f"lean/data/words/{order}.json",
        "certificate_sha256": sha256(data).hexdigest(),
        "group_lengths": lengths, "word_sums": sums, "within_group_off_diagonal_gcds": diagonal_gcds,
        "nonzero_shifts_checked": checks, "group_pairs_checked": len(groups) * (len(groups) - 1) // 2,
    }
    if len(groups) == 1:
        result.update(rows_gcd=diagonal_gcds[0], columns_gcd=diagonal_gcds[0])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("data/sources/yum/words"))
    parser.add_argument("--output", type=Path, default=Path("results/yum_gs_replay.json"))
    args = parser.parse_args()
    paths = sorted(args.source.glob("*.json"), key=lambda path: int(path.stem))
    results = {}
    for path in paths:
        result = replay(path)
        results[result["order"]] = result
        print(result["order"], result["nonzero_shifts_checked"], "PASS", flush=True)
    if not results:
        raise ValueError("no GS certificates found")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
