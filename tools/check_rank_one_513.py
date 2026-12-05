"""Rebuild all four admissible residue cases for a 513-cell rank-one patch."""

import argparse
import json
from pathlib import Path

import numpy as np

from build_controls import check_matrix, inflate
from replay_weight_three import checked_core, lexicographic_patch


def verify_control(a):
    outer, inner = 513//(a-1), a-1
    core, _ = checked_core(inner)
    seed = np.eye(a, dtype=np.int8)
    seed[0, 1:], seed[1:, 0] = 1, -1
    seed[1:, 1:] += core
    patch = lexicographic_patch(outer, inner)
    report = check_matrix(inflate(seed, patch, 513, 1))
    if report["order"] != a + 512 or not report["rows"]["mod512"] or not report["columns"]["mod512"]:
        raise ValueError(f"rank-one control failed at residue {a}")
    return {"residue": a, "outer_core": outer, "inner_core": inner, "full_matrix": report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/rank_one_513.json"))
    output = parser.parse_args().output
    low = [a for a in range(4, 317, 8) if 513 % (a-1) == 0]
    # The second eigenvalue of P4 is strictly larger than 316/512.
    assert 5 * 512**2 > (2*316 + 512)**2
    # Three negative-edge distances exceed 2*513 at the first higher residue.
    assert 3*(512+324) > 4*513 and 513 % 2 and 513 % 5
    checks = {
        "patch_order": 513, "hypothesis": "two-sided rank-one inflation of a two-sided seed",
        "admissible_residues": low, "excluded_residues": [a for a in range(4, 512, 8) if a not in low],
        "proof": "OVERNIGHT_2026-12-06.md", "positive_controls": [verify_control(a) for a in low],
    }
    output.write_text(json.dumps(checks, indent=2) + "\n", encoding="utf-8")
    print("rank-one controls", [(r["residue"], r["full_matrix"]["order"]) for r in checks["positive_controls"]])


if __name__ == "__main__":
    main()
