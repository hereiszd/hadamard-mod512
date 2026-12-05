"""Find and verify width-two skew couplings from translated exact GS words."""

import argparse
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from build_controls import gos_array
from reduction import check_coupling
from replay_classical_gs import group_paf, replay
from search_2876 import group_tables


def verify_words(words, differences, inversion):
    n = len(inversion)
    b = 2*n
    w = gos_array(words, differences, inversion).astype(np.int32)
    order = np.array([j for k in (0, 2) for i in range(n)
                      for j in (k*n + i, (k+1)*n + inversion[i])])
    g_transpose = np.array([[1, 1], [-1, 1]], dtype=np.int32)
    z = w[np.ix_(order, order)].reshape(2*b, b, 2) @ g_transpose
    if (z % 2).any():
        raise ValueError("the paired array contains half-integers")
    p = z.reshape(2*b, 2*b) // 2 - np.eye(2*b, dtype=np.int32)
    check_coupling({"b": b, "d": 2, "P": p})
    return sha256(p.astype(np.int8).tobytes()).hexdigest()


def find_pair(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    if "words" in data:
        group, strings = data["group"], data["words"]
        url = replay(path, path)["certificate_source"]
    else:
        group, strings, url = data["group_moduli"], data["sequences"], data["source"]
    words = np.array([[1 if c == "+" else -1 for c in word] for word in strings], dtype=np.int8)
    plus, inversion = group_tables(tuple(group))
    n = len(inversion)
    if "words" not in data and (words.shape != (4, n) or data["order"] != 4*n
                                or any(set(word) - {"+", "-"} for word in strings)
                                or group_paf(words, group) != [4*n] + [0]*(n-1)):
        raise ValueError(f"invalid GS words in {path}")
    differences = plus[inversion]
    translated = words[:, differences] * words[:, inversion, None]
    signatures = [{(line[1:] + line[inversion[1:]]).tobytes(): shift
                   for shift, line in enumerate(word)} for word in translated]
    report = {"b": 2*n, "d": 2, "group": group, "source": url, "certificate": path.as_posix(),
              "certificate_sha256": sha256(raw).hexdigest(),
              "translations_per_word": n, "explicit_coupling_checked": False,
              "status": "EXCLUDED"}
    for i, j in combinations(range(4), 2):
        for a in signatures[i].values():
            line = translated[i, a]
            b = signatures[j].get((-line[1:] - line[inversion[1:]]).tobytes())
            if b is None:
                continue
            perm = [i, j] + [k for k in range(4) if k not in (i, j)]
            shift = [a, b, 0, 0]
            digest = verify_words(translated[perm, shift], differences, inversion)
            return {**report, "status": "VERIFIED", "explicit_coupling_checked": True,
                    "word_indices_zero_based": perm, "translations_zero_based": shift,
                    "coupling_sha256": digest}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", required=True)
    parser.add_argument("--skew-inputs", type=Path, nargs="*", default=[])
    parser.add_argument("--output", type=Path, default=Path("results/paired_gs_couplings.json"))
    args = parser.parse_args()
    source = Path("data/sources/yum/classical_gs")
    paths = [source / f"{order}.json" for order in args.orders] + args.skew_inputs
    records = [find_pair(path) for path in paths]
    args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    print([(r["b"], r["status"]) for r in records])


if __name__ == "__main__":
    main()
