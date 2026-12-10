"""Replay the full three-pair exclusion for normalized cyclic cores at order 3004."""

import argparse
from collections import Counter
import json
from pathlib import Path

import check_cyclic_nonunit_triples as nonunit
import check_cyclic_unit_triples as unit
from check_near_skew_3004_projection import project_signed

RECEIPT = Path("results/cyclic_three_pair_projections_3004_hour_20261210.json")
EXPECTED_RESIDUAL = (33, 297, 330)


def summary(module):
    report = module.replay(module.EVIDENCE)
    if report["normalised_scopes"] != report["expected_orbits"]:
        raise ValueError("the unit-multiplication orbit search is incomplete")
    counts = Counter()
    residual = []
    for line in module.EVIDENCE.read_bytes().splitlines():
        entry = json.loads(line)
        counts.update(entry["counts"])
        residual.extend(entry["remaining"])
    if sum(counts.values()) != report["expected_orbits"]:
        raise ValueError("the recorded outcomes do not cover all orbits")
    return {**report, "counts": dict(counts), "evidence": module.EVIDENCE.as_posix()}, residual


def study():
    units, unit_residual = summary(unit)
    nonunits, residual = summary(nonunit)
    if (unit_residual or len(residual) != 1 or residual[0]["status"] != "NOT_ENUMERATED"
            or tuple(residual[0]["equal_opposite_pairs"]) != EXPECTED_RESIDUAL):
        raise ValueError("the residual scopes differ from the recorded search")
    sign_cases = []
    for positive in EXPECTED_RESIDUAL:
        # The normalized border forces sum(f) = -1 mod 512, so f(0) = +1
        # and exactly one of the three equal opposite pairs is positive.
        points = [(0, 1)]
        for point in EXPECTED_RESIDUAL:
            sign = 1 if point == positive else -1
            points.extend(((point, sign), (-point, sign)))
        projections = [project_signed(d, unit.ORDER, points, limit=4096) for d in (33, 39)]
        if projections[-1]["bounded_roots"]:
            raise ValueError(f"the projected case with positive pair {positive} remains undecided")
        sign_cases.append({"positive_pair": positive, "projections": projections})
    return {
        "order": unit.ORDER, "group": [unit.SIZE], "modulus": 512,
        "scope": "normalized cyclic cores with exactly three equal opposite pairs",
        "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED",
        "row_column_equivalence": "DAY_2026-12-09.md#奇四分之一阶的行列等价",
        "orbits": units["expected_orbits"] + nonunits["expected_orbits"],
        "unit_pair_scope": units, "nonunit_pair_scope": nonunits,
        "reused_doubling_evidence": [
            "results/cyclic_near_skew_three_20261210.jsonl",
            "results/cyclic_near_skew_three_doubling_20261210.jsonl",
            "results/cyclic_near_skew_resumed_projections_20261210.json",
        ],
        "last_equal_opposite_pairs": list(EXPECTED_RESIDUAL), "sign_cases": sign_cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = study()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    elif report != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the three-pair exclusion failed replay")
    print(json.dumps({key: report[key] for key in ("order", "orbits", "rows", "columns")}))


if __name__ == "__main__":
    main()
