"""Screen four-pair cyclic cores containing a doubling pair that starts at a unit."""

from collections import Counter
from math import comb
import json
from pathlib import Path

from check_cyclic_four_two_doublings import screen_scopes

ORDERS = (2876, 3004)
EVIDENCE = Path("results/cyclic_four_unit_doubling_20261210.jsonl")


def anchors():
    return [(order, a) for order in ORDERS for a in range(3, (order - 1) // 2)]


def scope_count(order):
    return comb((order - 1) // 2 - 2, 2)


def screen(order, third, stop=lambda: False):
    positions = ((1, 2, third, d) for d in range(third + 1, (order - 1) // 2 + 1))
    return {"third_pair": third, **screen_scopes(order, positions, stop)}


def replay():
    expected = anchors()
    completed, by_order = 0, {}
    with EVIDENCE.open(encoding="utf-8") as stream:
        for line in stream:
            stored = json.loads(line)
            if completed >= len(expected) or stored != screen(*expected[completed]):
                raise ValueError(f"the unit-doubling scope differs at record {completed}")
            outcomes = by_order.setdefault(stored["order"], Counter())
            outcomes.update(stored["counts"])
            completed += 1
    if completed == len(expected) and any(sum(by_order[n].values()) != scope_count(n) for n in ORDERS):
        raise ValueError("the completed search did not cover every fourth-pair location")
    return {"completed_anchors": completed, "expected_anchors": len(expected), "outcomes": by_order}


if __name__ == "__main__":
    print(json.dumps(replay()))
