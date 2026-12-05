"""Verify ordinary Hadamard matrices from compact group-developed GS words."""

import argparse
import json
from hashlib import sha256
from math import lcm, prod
from pathlib import Path

import numpy as np

from replay_gs import SOURCE, cyclic_paf


def group_paf(words, moduli):
    """Compute the exact sum of four periodic autocorrelations on a product."""
    size = prod(moduli)
    dims = np.array(moduli, dtype=np.int64)
    if lcm(*moduli) == size:
        # The CRT map j -> (j mod m_i)_i identifies this product with Z/size.
        coords = np.arange(size, dtype=np.int64)[None, :] % dims[:, None]
        indices = np.ravel_multi_index(coords, moduli)
        return cyclic_paf(words[:, indices].tolist())
    points = np.indices(moduli, dtype=np.int64).reshape(len(moduli), -1).T
    result = []
    for first in range(0, size, 64):
        shifts = points[first : first + 64]
        summed = (points[None, :, :] + shifts[:, None, :]) % dims
        shifted = np.ravel_multi_index(summed.transpose(2, 0, 1), moduli)
        result.extend((words[:, None, :] * words[:, shifted]).sum(axis=(0, 2)).tolist())
    return result


def replay(path, report):
    raw = path.read_bytes()
    cert = json.loads(raw)
    n, moduli, words = (cert[key] for key in ("order", "group", "words"))
    if not moduli or any(type(m) is not int or m < 1 for m in moduli):
        raise ValueError(f"invalid group in {path}")
    size = prod(moduli)
    if cert["m"] != size or n != 4 * size or len(words) != 4:
        raise ValueError(f"invalid size in {path}")
    if any(len(word) != size or set(word) - {"+", "-"} for word in words):
        raise ValueError(f"invalid signs in {path}")
    values = np.array([[1 if c == "+" else -1 for c in word] for word in words], dtype=np.int8)
    paf = group_paf(values, moduli)
    if paf[0] != n or any(paf[1:]):
        raise ValueError(f"nonzero off-peak correlation in {path}")
    return {
        "order": n, "status": "verified_exact",
        "source": f"{report.as_posix()} (order {n})", "construction": "group-developed Goethals-Seidel",
        "certificate_source": SOURCE + f"m256/classical/gs_words/{path.name}",
        "certificate_sha256": sha256(raw).hexdigest(), "group_moduli": moduli,
        "nonzero_shifts_checked": size - 1, "rows_gcd": 0, "columns_gcd": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("data/sources/yum/classical_gs"))
    parser.add_argument("--output", type=Path, default=Path("results/classical_gs_replay.json"))
    args = parser.parse_args()
    records, failures = {}, {}
    for path in sorted(args.source.glob("*.json"), key=lambda p: int(p.stem)):
        try:
            record = replay(path, args.output)
            records[record["order"]] = record
        except (ValueError, KeyError, TypeError) as error:
            failures[path.stem] = str(error)
    if not records:
        raise ValueError("no classical GS certificates passed")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({"verified": len(records), "failed": failures}))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
