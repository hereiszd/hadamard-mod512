"""Replay weight-three marked enlargements and a full two-sided control."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from build_controls import F4, check_matrix, gos_array, paley_skew_prime
from reduction import MODULUS, PALEY_URL, YUM, YUM_URL, check_coupling, prime_power
from search_2876 import group_tables, square_f27


MARK = F4 - np.eye(4, dtype=np.int8)


def regular_core(size):
    power = prime_power(size)
    if power == (size, 1):
        return np.asarray(paley_skew_prime(size)[1:, 1:] - np.eye(size, dtype=np.int8)), PALEY_URL
    if size == 27:
        sums, inversion = group_tables((3, 3, 3))
        chi = -np.ones(size, dtype=np.int8)
        chi[0] = 0
        chi[list({square_f27(y) for y in range(1, size)})] = 1
        return chi[sums[inversion]], PALEY_URL
    for item in json.loads((YUM / "couplings.json").read_text(encoding="utf-8")):
        if item["b"] == size + 1 and item["d"] == 1:
            check_coupling(item)
            p = np.array(item["P"], dtype=np.int8)
            signs = p[0, 1:]
            return p[1:, 1:] * signs[:, None] * signs, YUM_URL + "m256/reports/couplings.json"
    for path in Path("data/sources/skew").glob("*.json"):
        item = json.loads(path.read_text(encoding="utf-8"))
        if item["order"] == size + 1:
            moduli = item.get("group_moduli", [item["order"] // 4])
            sums, inverse = group_tables(moduli)
            words = np.array([[1 if x == "+" else -1 for x in word] for word in item["sequences"]])
            matrix = gos_array(words, sums[inverse], inverse)
            signs = matrix[0, 1:]
            core = matrix[1:, 1:] - np.eye(size, dtype=np.int8)
            return (core * signs[:, None] * signs).astype(np.int8), item.get("source", path.as_posix())
    raise ValueError(f"no implemented replay for skew core of order {size}")


def checked_core(size):
    c, source = regular_core(size)
    g = c.astype(np.int32)
    eye = np.eye(size, dtype=np.int32)
    if (not np.array_equal(np.abs(g), 1-eye) or not np.array_equal(g, -g.T)
            or np.any(g.sum(axis=1)) or not np.array_equal(g @ g.T, size*eye-1)):
        raise ValueError(f"the skew core of order {size} fails its integer identities")
    return c, {"order": size, "source": source, "sha256_int8": sha256(c.tobytes()).hexdigest()}


def install_mark(h):
    positions, orientations = [], []
    for column in MARK.T:
        rows = np.flatnonzero(column)
        signed = h[rows].T * column[rows]
        choices = np.flatnonzero(np.all(signed == signed[:, :1], axis=1))
        if not len(choices):
            raise ValueError("no column for an occupied mark pattern")
        selected = int(choices[0])
        positions.append(selected)
        orientations.append(signed[selected, 0])
    if len(set(positions)) != 4:
        raise ValueError("seed could not use distinct marked columns")
    perm = positions + [i for i in range(len(h)) if i not in positions]
    seed = h[:, perm].copy()
    seed[:, :4] *= orientations
    return seed, positions


def lexicographic_patch(outer, inner):
    c, _ = checked_core(outer)
    d, _ = checked_core(inner)
    p = outer * inner
    patch = (np.eye(p, dtype=np.int8) + np.kron(c, np.ones((inner, inner), dtype=np.int8))
             + np.kron(np.eye(outer, dtype=np.int8), d))
    if (np.any(patch.sum(axis=0) != 1) or np.any(patch.sum(axis=1) != 1)
            or np.any(np.diag(patch) != 1)):
        raise ValueError("lexicographic patch failed its line-sum identities")
    return patch


def verify_example(order, outer, inner):
    seed, columns = install_mark(paley_skew_prime(order - 1))
    p = outer * inner
    patch = lexicographic_patch(outer, inner)
    repeats = np.r_[np.full(4, p), np.ones(order - 4, dtype=np.int32)]
    h = np.repeat(np.repeat(seed, repeats, axis=0), repeats, axis=1)
    for i, j in zip(*np.nonzero(MARK), strict=True):
        h[i*p:(i+1)*p, j*p:(j+1)*p] = MARK[i, j] * patch
    report = check_matrix(h)
    if (report["order"] != order+4*(p-1) or not report["rows"]["mod512"]
            or not report["columns"]["mod512"]):
        raise ValueError("the full weight-three control fails its two-sided Gram")
    return {"seed_order": order, "marked_columns_zero_based": columns, "full_matrix": report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path, default=Path("results/mod512_research_ledger.json"))
    parser.add_argument("--output", type=Path, default=Path("results/weight_three_enlargement.json"))
    args = parser.parse_args()
    if not np.array_equal(MARK @ MARK.T, 3*np.eye(4, dtype=np.int8)):
        raise ValueError("the weighing mark fails the integer Gram")
    ledger = json.loads(args.ledger.read_text(encoding="utf-8"))
    records = []
    for row in ledger["rows"]:
        c = row.get("selected", {})
        if c.get("method") != "weight_three_enlargement":
            continue
        a, outer, inner = row["residue"], c["outer_core"], c["inner_core"]
        p = outer * inner
        if p % MODULUS != 1 or (3*(inner+1)-a) % MODULUS or c["step"] != 4*(p-1):
            raise ValueError(f"incompatible weighted step for residue {a}")
        records.append({
            "residue": a, "step": c["step"], "mark_weight": 3, "mark_size": 4,
            "cores": [checked_core(outer)[1], checked_core(inner)[1]],
        })
    control = verify_example(60, 27, 19)
    args.output.write_text(json.dumps({"cases": records, "control": control}, indent=2) + "\n",
                           encoding="utf-8")
    print("weight-three steps", [(r["residue"], r["step"]) for r in records])
    print("full control", control["full_matrix"]["order"], "rows and columns verified")


if __name__ == "__main__":
    main()
