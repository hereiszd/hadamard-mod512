"""Reconstruct the two periodic T inputs in Kolpakov's Appendix A.1.

The signed values in CASES transcribe Alexander Kolpakov's Appendix A.1 tables
in Butson towers and high-rank Hadamard matrices, v4 (CC BY-SA 4.0).
"""

import argparse
import json
from pathlib import Path

from ortools.sat.python import cp_model

from search_equivariant_t_cpsat import alphabet_index, build_model, orbits, powers, replay

RECEIPT = Path("results/kolpakov_equivariant_t_controls_20261210.json")
SOURCE = "https://hexagonmath.org/pdf/2611.01070v4#page=11"

# Signed coordinate values at the published representatives, in Appendix A.1.
CASES = {
    127: (22, 14, 1, {
        0: 1, 1: 1, 2: 3, 3: 1, 4: -1, 5: 4, 8: 2, 10: -2, 11: 4, 13: -1, 16: 1,
        20: -2, 23: -3, 33: 3, 39: -2,
    }),
    631: (458, 30, 3, {
        0: 1, 1: 1, 2: -3, 3: 3, 4: 3, 5: 1, 6: -4, 7: 1, 8: -4, 9: 2, 10: -2,
        12: 1, 13: -1, 14: 2, 17: 4, 18: -1, 20: 3, 23: 2, 24: 1, 25: -1, 26: -1,
        27: 3, 28: -2, 35: 3, 36: -4, 46: -2, 50: -2, 52: -3, 56: 4, 70: 2, 140: -4,
    }),
}


def study():
    images = powers("cycle")
    reports = []
    for p, (generator, index, width, data) in CASES.items():
        labels, phases, reps, shifts, size = orbits(p, index, generator, len(images))
        if data.keys() != set(reps):
            raise ValueError("the source table and reconstructed orbits differ")
        assignment = [alphabet_index(data[r]) for r in reps]
        model, symbols, norm_modulus = build_model(p, labels, phases, shifts, size, images)
        for symbol, value in zip(symbols, assignment, strict=True):
            model.add(symbol == value)
        solver = cp_model.CpSolver()
        solver.parameters.num_workers = 1
        status = solver.solve(model)
        if status != cp_model.OPTIMAL:
            raise ValueError("the fixed source assignment did not satisfy the model")
        certificate = {
            "source": SOURCE, "order": 4*p*width, "group": [p, width], "modulus": 512,
            "t_prime": p, "index": index, "williamson_order": width, "twist": "cycle",
            "generator": generator, "line_norm_modulus": norm_modulus,
            "orbit_representatives": reps, "shift_representatives": shifts, "symbols": assignment,
        }
        report = replay(certificate)
        if any(report["full_matrix"][side]["max_abs_off_diagonal"] for side in ("rows", "columns")):
            raise ValueError("the exact control failed strict orthogonality")
        reports.append({**certificate, **report})
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    reports = study()
    if args.write:
        RECEIPT.write_text(json.dumps(reports, indent=2) + "\n", encoding="utf-8")
    elif reports != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the exact equivariant T controls did not reproduce")
    print(json.dumps([{"order": r["order"], "row_pairs": r["full_matrix"]["rows"]["pairs_checked"],
                       "column_pairs": r["full_matrix"]["columns"]["pairs_checked"]} for r in reports]))
