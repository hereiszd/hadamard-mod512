"""Exact moment obstructions when each inner fibre has quadratic-class signs."""

import argparse
import json
from itertools import combinations_with_replacement, product
from pathlib import Path

from search_2876 import group_tables, square_f27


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


def constant_partner_obstruction(group_size, support_size, target, modulus):
    """Use triangle inequalities between a sign word and its first two translates."""
    overlaps = list(range(target, support_size + 1, modulus))
    distances = [2*(support_size - overlap) for overlap in overlaps]
    # In an odd group, 2u is nonzero when u is. Going via the negative of
    # the first translate bounds its distance to the second translate.
    survivors = [overlap for overlap, distance in zip(overlaps, distances, strict=True)
                 if 2*(group_size - distance) >= min(distances)]
    expected_sum = support_size * (support_size - 1)
    if survivors and (group_size-1)*min(survivors) <= expected_sum <= (group_size-1)*max(survivors):
        return None
    return {"support_size": support_size, "overlap_options": overlaps,
            "overlaps_after_triangle_bound": survivors, "nonzero_overlap_sum": expected_sum}


def inner_quotient_records(classes, distinguished, evidence, balance=None):
    """Check rank-two marginals in three additive directions of GF(27)."""
    outer, inner, rank, modulus = 19, len(classes), 2, 128
    sizes = tuple(classes.count(i) for i in range(max(classes) + 1))
    shifts = (1, 3, 9)
    plus, _ = group_tables((3, 3, 3))
    translated = [list(map(int, plus[u])) for u in shifts]
    signatures = {}
    profiles = 0
    for tail in product(range(outer + 1), repeat=len(sizes)-1):
        nonzero_size = sum(a*b for a, b in zip(tail, sizes[1:], strict=True))
        for k in range(outer * inner // modulus + 1):
            origin = modulus * k - nonzero_size
            if not 0 <= origin <= outer:
                continue
            counts = (origin, *tail)
            if balance and not 0 <= sum(a*b for a, b in zip(counts, balance, strict=True)) <= outer:
                continue
            fibres = [counts[label] for label in classes]
            diffs = [sum(fibres[i] * (fibres[j] - fibres[i]) for i, j in enumerate(shift)) % modulus
                     for shift in translated]
            signatures.setdefault((k % 2, *diffs), set()).add(modulus * k)
            profiles += 1

    for order in (2876, 2956, 3004, 4348, 5892):
        target = (-order // 4) % modulus
        complements = 0
        size_pairs = set()
        for (parity, *diffs), sizes_a in signatures.items():
            other = (parity, *((target - d) % modulus for d in diffs))
            if other in signatures:
                complements += 1
                size_pairs.update(tuple(sorted((a, b))) for a, b in product(sizes_a, signatures[other]))
        remaining = [pair for pair in sorted(size_pairs) if pair[0] > 0]
        obstructions = []
        for a, b in sorted(size_pairs):
            if a == 0:
                proof = constant_partner_obstruction(outer * inner, b, target, modulus)
                if proof is None:
                    remaining.append((a, b))
                else:
                    obstructions.append(proof)
        status = "EXCLUDED" if not remaining else "UNDECIDED_BY_PROJECTION"
        yield {"order": order, "seed_order": order - rank * (outer * inner - 1),
               "rank": rank, "outer_size": outer, "quadratic_fibre_field_size": inner,
               "distinguished_inner_points": distinguished,
               "inner_shift_indices": list(shifts), "autocorrelation_difference_mod128": target,
               "marginal_class_sizes": list(sizes), "one_word_marginals": profiles,
               "one_word_signatures": len(signatures), "complementary_signatures": complements,
               "compatible_support_size_pairs": sorted(size_pairs),
               "constant_partner_obstructions": obstructions,
               "total_support_quotient_mod2": 0, "status": status,
               "row_gram": status, "column_gram": status, **evidence}


def split_inner_quotients():
    squares = {square_f27(i) for i in range(1, 27)}
    single = [0] + [3 if i == 1 else 1 if i in squares else 2 for i in range(1, 27)]
    yield from inner_quotient_records(single, [1], {})

    plus, inverse = group_tables((3, 3, 3))
    opposite = int(inverse[1])
    double = single.copy()
    double[opposite] = 4
    gaps = []
    allowed_balances = []
    balance = (1, -1, -1, 1, 1)
    for bits in product((0, 1), repeat=5):
        word = [bits[i] for i in double]
        at_one, at_z, at_other = (
            sum(word[i] * word[int(j)] for i, j in enumerate(plus[u]))
            for u in (1, 3, 11)
        )
        differences = (at_one - at_z, at_one - at_other)
        gaps.extend(differences)
        if differences == (0, 0):
            allowed_balances.append(sum(a*b for a, b in zip(bits, balance, strict=True)))
    if min(gaps) < 0 or max(gaps) * (2*19) >= 128 or set(allowed_balances) != {0, 1}:
        raise ValueError("the local overlap differences do not force the marginal balance")
    evidence = {"forcing_shift_indices": [1, 3, 11], "max_local_overlap_gap": max(gaps),
                "allowed_local_types": len(allowed_balances), "marginal_balance": list(balance),
                "marginal_balance_range": [0, 19]}
    yield from inner_quotient_records(double, [1, opposite], evidence, balance)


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
    records.extend(split_inner_quotients())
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
