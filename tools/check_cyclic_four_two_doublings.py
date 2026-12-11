"""Check four equal opposite pairs that contain two distinct doubling edges."""

import argparse
from collections import Counter
from itertools import combinations
from math import gcd
import json
from pathlib import Path

from check_cyclic_nonunit_triples import normalizers
from check_cyclic_unit_triples import doubles, pair
from check_near_skew_doubling_triples import quotient_obstruction
from check_near_skew_3004_projection import project_signed
from replay_cyclic_2876_three_pairs import fast_search
from search_cyclic_asymmetry import full_check

ORDERS = (2876, 3004)
EVIDENCE = Path("results/cyclic_four_two_doublings_hour_20261210.jsonl")
PROJECTIONS = Path("results/cyclic_four_two_doublings_projections_20261210.json")


def anchors():
    return [(order, a) for order in ORDERS for a in range(1, (order - 1) // 2 + 1)
            if (order - 1) % a == 0 and doubles(order - 1)[a] != a]


def canonical_anchor(positions, size, table):
    starts = [p for p in positions if p != table[p] and table[p] in positions]
    anchor = min(gcd(p, size) for p in starts)
    normalized = min(tuple(sorted(pair(u*p, size) for p in positions))
                     for start in starts for u in normalizers(anchor, start, size))
    return anchor, normalized


def candidates(size, anchor):
    table = doubles(size)
    fixed = frozenset((anchor, table[anchor]))
    seen = set()
    for point in range(1, size // 2 + 1):
        if point == table[point]:
            continue
        other = frozenset((point, table[point]))
        if other == fixed:
            continue
        union = fixed | other
        if len(union) == 4:
            seen.add(tuple(sorted(union)))
        else:
            seen.update(tuple(sorted((*union, t))) for t in range(1, size // 2 + 1) if t not in union)
    for positions in sorted(seen):
        if canonical_anchor(positions, size, table) == (anchor, positions):
            yield positions


def screen_scopes(order, scopes, stop):
    counts, quotients, pending = Counter(), Counter(), []
    masks, weights = 0, 0
    for positions in scopes:
        if stop():
            raise InterruptedError
        if obstruction := quotient_obstruction(order - 1, positions):
            counts["EXCLUDED_BY_QUOTIENT_PARITY"] += 1
            quotients[str(obstruction[0])] += 1
            continue
        receipt, _ = fast_search(order, positions, stop)
        if receipt["status"] == "CHECKPOINT":
            raise InterruptedError
        counts[receipt["status"]] += 1
        masks += receipt.get("examined", 0)
        weights += receipt.get("weight_compatible", 0)
        if receipt["status"] == "PROVED":
            receipt["full_matrix"] = full_check(
                order - 1, None, int(receipt["positive_support_hex"], 16), skew_exceptions=positions
            )
        if receipt["status"] in {"NOT_ENUMERATED", "PROVED"}:
            pending.append({"equal_opposite_pairs": list(positions), **receipt})
    return {
        "order": order, "group": [order - 1], "modulus": 512,
        "counts": dict(counts), "quotient_counts": dict(quotients),
        "parity_masks_examined": masks, "weight_compatible_masks": weights,
        "witnesses_or_undecided": pending,
    }


def screen(order, anchor, stop=lambda: False):
    return {"doubling_anchor": anchor, **screen_scopes(order, candidates(order - 1, anchor), stop)}


def replay(path):
    expected = anchors()
    completed, totals = 0, {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            evidence = json.loads(line)
            if completed >= len(expected) or evidence != screen(*expected[completed]):
                raise ValueError(f"four-pair search differs at record {completed}")
            by_order = totals.setdefault(evidence["order"], Counter())
            by_order.update(evidence["counts"])
            completed += 1
    return {"completed_anchors": completed, "expected_anchors": len(expected), "outcomes": totals}


def projection_study(path):
    residual = []
    for line in path.read_bytes().splitlines():
        record = json.loads(line)
        for case in record["witnesses_or_undecided"]:
            if case["status"] != "NOT_ENUMERATED" or record["order"] != 3004:
                raise ValueError("an unexpected case remains in the four-pair search")
            residual.append(tuple(case["equal_opposite_pairs"]))
    if residual != [(33, 66, 132, 594), (33, 66, 132, 1056), (33, 66, 231, 462)]:
        raise ValueError("the residual four-pair scopes differ from the recorded search")
    cases = []
    for positions in residual:
        sign_cases = []
        for positive in combinations(positions, 2):
            # A word sum of -1 forces f(0)=-1 and two positive pairs.
            points = [(0, -1)]
            for a in positions:
                sign = 1 if a in positive else -1
                points.extend(((a, sign), (-a, sign)))
            test = project_signed(39, 3004, points, limit=4096)
            if test["bounded_roots"]:
                raise ValueError(f"a quotient root survives at {positions} and positive pairs {positive}")
            sign_cases.append({"positive_pairs": list(positive), **test})
        cases.append({"equal_opposite_pairs": list(positions), "sign_cases": sign_cases,
                      "rows": "EXCLUDED", "columns": "EXCLUDED"})
    return {"order": 3004, "group": [3003], "modulus": 512, "evidence": path.as_posix(), "cases": cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=EVIDENCE)
    parser.add_argument("--write-projections", action="store_true")
    args = parser.parse_args()
    report = replay(args.replay)
    if args.write_projections or PROJECTIONS.exists():
        projections = projection_study(args.replay)
        if args.write_projections:
            PROJECTIONS.write_text(json.dumps(projections, indent=2) + "\n", encoding="utf-8")
        elif projections != json.loads(PROJECTIONS.read_bytes()):
            raise ValueError("the four-pair projections did not reproduce")
        report["excluded_by_final_projection"] = len(projections["cases"])
    print(json.dumps(report))


if __name__ == "__main__":
    main()
