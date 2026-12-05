"""Exact moment obstructions when each inner fibre has quadratic-class signs."""

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path


def signatures(outer, q):
    """Return the possible inner moments, off-zero outer norms and sum parities."""
    result = set()
    profiles = 0
    for constant in range(outer + 1):
        for spike in range(outer - constant + 1):
            character = outer - constant - spike
            inner = q * constant + (q - 4) * spike - character
            zero_outer_norm = outer * q - inner
            for const_sign in range(-constant, constant + 1, 2):
                for spike_sign in range(-spike, spike + 1, 2):
                    for origin_sign in range(-character, character + 1, 2):
                        word_sum = q * const_sign + (q - 2) * spike_sign + origin_sign
                        if word_sum % 256 != 1:
                            continue
                        d = origin_sign - 2 * spike_sign
                        parity = ((word_sum - 1) // 256) % 2
                        for v in range(-character, character + 1, 2):
                            # Nonzero outer shifts pair under u -> -u. Each
                            # outer norm is 0 mod 512, so their sum is 0 mod 1024.
                            off_zero_outer_norm = d * d + q * v * v - zero_outer_norm
                            result.add((inner % 512, off_zero_outer_norm % 1024, parity))
                            profiles += 1
    return result, profiles


def add(a, b):
    return (a[0] + b[0]) % 512, (a[1] + b[1]) % 1024, a[2] ^ b[2]


def complementary_count(values, target):
    return sum(((target[0] - x) % 512, (target[1] - y) % 1024, target[2] ^ parity) in values
               for x, y, parity in values)


def evaluate():
    records = []
    for a, q, rank in ((19, 27, 2), (19, 27, 4), (27, 19, 2),
                       (27, 19, 4), (25, 41, 2), (41, 25, 2), (21, 61, 2)):
        if 2 * a * rank >= 256:
            raise ValueError("the odd part of the correlation would need a larger bound")
        seen, profiles = signatures(a, q)
        values = seen if rank == 2 else {add(x, y) for x, y in combinations_with_replacement(seen, 2)}
        for order in (2876, 2956, 3004):
            seed = order - rank * (a * q - 1)
            if seed < 4:
                continue
            target = ((rank - seed) % 512, 0, 0)
            count = complementary_count(values, target)
            records.append({
                "order": order, "seed_order": seed, "rank": rank, "outer_size": a,
                "quadratic_fibre_field_size": q, "moment_target": target,
                "moment_moduli": [512, 1024, 2],
                "one_word_profiles": profiles, "one_word_signatures": len(seen),
                "half_rank_signatures": len(values), "complementary_half_rank_signatures": count,
                "status": "EXCLUDED" if count == 0 else "UNDECIDED_BY_PROJECTION",
            })
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/fibre_projection.json"))
    args = parser.parse_args()
    result = evaluate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print([(r["order"], r["rank"], r["outer_size"], r["quadratic_fibre_field_size"])
           for r in result if r["status"] == "EXCLUDED"])


if __name__ == "__main__":
    main()
