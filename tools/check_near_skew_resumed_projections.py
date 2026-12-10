"""Replay the quotient projections for the undecided near-skew scopes."""

import argparse
import json
from pathlib import Path

from check_near_skew_3004_projection import project, project_signed

RESULTS = Path("results")
TWO_PAIRS = RESULTS / "cyclic_near_skew_two_resumed_20261210.jsonl"
THREE_PAIRS = RESULTS / "cyclic_near_skew_three_doubling_20261210.jsonl"
RECEIPT = RESULTS / "cyclic_near_skew_resumed_projections_20261210.json"


def residual(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        entry = json.loads(line)
        if entry["status"] == "NOT_ENUMERATED":
            yield entry["order"], tuple(entry["equal_opposite_pairs"])


def study():
    two = list(residual(TWO_PAIRS))
    three = list(residual(THREE_PAIRS))
    if two != [(4348, (9, 2160)), (4348, (27, 1431))] or three != [(3004, (33, 66, 330))]:
        raise ValueError("the residual scopes differ from the recorded search")
    reports = []
    for order, exceptions in two:
        tests = [project(63, sign, order=order, exceptions=exceptions, limit=1024) for sign in (1, -1)]
        if any(test["bounded_roots"] for test in tests):
            raise ValueError(f"the two-pair scope remains undecided: {exceptions}")
        reports.append({"order": order, "group": [order - 1], "modulus": 512, "equal_opposite_pairs": list(exceptions),
                        "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED", "projections": tests})
    for order, exceptions in three:
        tests = []
        for positive in exceptions:
            points = [(0, 1)]
            for point in exceptions:
                sign = 1 if point == positive else -1
                points.extend(((point, sign), (-point, sign)))
            projections = [project_signed(divisor, order, points, limit=1024) for divisor in (33, 39)]
            if projections[-1]["bounded_roots"]:
                raise ValueError(f"the three-pair scope remains undecided for +{positive}")
            tests.append({"positive_pair": positive, "projections": projections})
        reports.append({"order": order, "group": [order - 1], "modulus": 512, "equal_opposite_pairs": list(exceptions),
                        "status": "EXCLUDED", "rows": "EXCLUDED", "columns": "EXCLUDED", "sign_cases": tests})
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    reports = study()
    if args.write:
        RECEIPT.write_text(json.dumps(reports, indent=2) + "\n", encoding="utf-8")
    elif reports != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the residual quotient projections did not reproduce")
    print(json.dumps({"excluded_scopes": len(reports)}))


if __name__ == "__main__":
    main()
