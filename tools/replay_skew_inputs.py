"""Verify compact skew Hadamard inputs and emit width-one coupling certificates."""

import argparse
import json
from hashlib import sha256
from math import prod
from pathlib import Path

import numpy as np

from build_controls import gos_array, matrix_packed
from replay_classical_gs import group_paf
from search_2876 import group_tables

UPSTREAM = "https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/"


def replay(path):
    data = path.read_bytes()
    item = json.loads(data)
    n = item["order"]
    moduli = item.get("group_moduli", [n // 4])
    sequences = item["sequences"]
    if n % 8 != 4 or prod(moduli) != n // 4:
        raise ValueError(f"wrong Goethals-Seidel dimensions in {path}")
    if len(sequences) != 4 or any(len(word) != n // 4 or set(word) - {"+", "-"} for word in sequences):
        raise ValueError(f"invalid signs in {path}")
    words = np.array([[1 if c == "+" else -1 for c in word] for word in sequences], dtype=np.int8)
    correlation = group_paf(words, moduli)
    if correlation[0] != n or any(correlation[1:]):
        raise ValueError(f"periodic autocorrelation did not cancel in {path}")
    addition, inversion = group_tables(moduli)
    h = gos_array(words, addition[inversion], inversion)
    eye = np.eye(n, dtype=np.int32)
    if not np.array_equal(h + h.T, 2 * eye):
        raise ValueError(f"goethals-Seidel matrix is not skew in {path}")
    g = h.astype(np.int32)
    if not np.array_equal(g @ g.T, n * eye):
        raise ValueError(f"integer Gram failed in {path}")
    p = g - eye
    if not np.array_equal(p @ p.T, (n - 1) * eye):
        raise ValueError(f"coupling Gram failed in {path}")
    return {
        "b": n, "d": 1, "q": item.get("q"), "group_moduli": moduli,
        "certificate": path.as_posix(), "certificate_sha256": sha256(data).hexdigest(),
        "matrix_sha256": sha256(matrix_packed(h)).hexdigest(),
        "explicit_coupling_checked": True, "nonzero_shifts_checked": n // 4 - 1,
        "source": item.get("source", UPSTREAM + (
            f"skew/{n}/certificate.json" if path.name.startswith("skew_") else "skew/PALEY_SKEW.md"
        )),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/skew_couplings.json"))
    args = parser.parse_args()
    report = [replay(path) for path in sorted(Path("data/sources/skew").glob("*.json"))]
    if not report:
        raise ValueError("no skew certificates")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("verified skew coupling orders:", sorted(r["b"] for r in report))


if __name__ == "__main__":
    main()
