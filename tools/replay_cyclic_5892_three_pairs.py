"""Replay the three-pair cyclic search at order 5892."""

import json
from pathlib import Path

from check_cyclic_2876_three_pairs import replay as replay_quotients
from replay_cyclic_2876_three_pairs import replay as replay_full

ORDER = 5892
QUOTIENTS = Path("results/cyclic_three_pair_quotients_5892_20261210.jsonl")
EVIDENCE = Path("results/cyclic_three_pair_full_5892_20261210.jsonl")


def replay():
    quotients = replay_quotients(QUOTIENTS, order=ORDER, reuse_doubling=False)
    full = replay_full(EVIDENCE, quotients=QUOTIENTS, order=ORDER) if EVIDENCE.exists() else None
    excluded = quotients["excluded_by_quotient"]
    if full:
        outcomes = full["outcomes"]
        excluded += outcomes.get("EXCLUDED", 0) + outcomes.get("EXCLUDED_BY_PARITY", 0)
        if sum(outcomes.values()) > quotients["unresolved"]:
            raise ValueError("the full search exceeds the quotient residual")
    return {"order": ORDER, "quotients": quotients, "full": full, "excluded": excluded}


if __name__ == "__main__":
    print(json.dumps(replay()))
