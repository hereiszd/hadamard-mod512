"""Instantiate the arithmetic in Kline v0.2.0, Appendix A, with M=512."""

import argparse
import json
from math import gcd
from pathlib import Path

import numpy as np

from build_controls import check_matrix, inflate, paley_skew_prime
from reduction import prime_power

Q = 512
PERIOD = 4 * Q


def first_prime(residue, modulus, minimum=2, admissible=lambda _: True):
    residue %= modulus
    if gcd(residue, modulus) != 1:
        raise ValueError("expected a reduced prime progression")
    value = minimum + (residue - minimum) % modulus
    while prime_power(value) != (value, 1) or not admissible(value):
        value += modulus
    return value


def threshold_for(n):
    # At an odd quarter-order and with no odd divisors of Q, t=1, e=2,
    # the mark has side one, and q=3 meets all restrictions on q.
    q = 3
    p = first_prime(2 * (n // 4) * pow(q * q, -1, 8 * Q) - 1, 8 * Q, minimum=12)
    d = (p + 1) // 2
    initial = 4 * d * q * q
    a = first_prime(pow(n * pow(q, -1, Q) - 1, -1, Q), Q)
    odd_divisor = (a + 1) * (q + 1)
    while odd_divisor % 2 == 0:
        odd_divisor //= 2
    b = first_prime(
        (1 + Q) * pow(a, -1, 2 * Q), 2 * Q,
        admissible=lambda value: (value - 1) % odd_divisor == 0,
    )
    x = (q + 1) * (a * b - 1) // PERIOD
    d_prime = (b + 1) // 4
    b_prime = first_prime(n * pow(b, -1, Q) - 1, Q)
    outer_residue = pow(b_prime, -1, Q)
    a_prime_1 = first_prime(outer_residue, Q)
    y1 = (a_prime_1 * b_prime - 1) // Q
    a_prime_2 = first_prime(
        outer_residue, Q, minimum=a_prime_1 + 1,
        admissible=lambda value: gcd(y1, (value * b_prime - 1) // Q) == 1,
    )
    y2 = (a_prime_2 * b_prime - 1) // Q
    if (
        initial % PERIOD != n or (a * b - 1) % (2 * Q) != Q
        or any(value % 8 != 3 for value in (a, b, b_prime, a_prime_1, a_prime_2))
        or (a_prime_1 * b_prime - 1) % Q or (a_prime_2 * b_prime - 1) % Q
        or gcd(x, d_prime) != 1 or gcd(y1, y2) != 1
    ):
        raise ValueError(f"failed Appendix A checks for residue {n}")
    start = initial + PERIOD * x
    threshold = start + PERIOD * ((d_prime - 1) * x + d_prime * (y1 - 1) * y2)
    return {
        "residue_mod2048": n, "q": q, "P": p, "seed_order": initial, "a": a, "b": b,
        "b_prime": b_prime, "a_prime": [a_prime_1, a_prime_2],
        "x": x, "d_prime": d_prime, "y": [y1, y2],
        "increment_orders": [PERIOD * step for step in (x, d_prime * y1, d_prime * y2)],
        "start": start, "threshold": threshold,
    }


def one_cell_threshold(residue):
    """Use a Paley seed and two coprime increments from the one-cell enlargement."""
    candidates = []
    p = 2
    for _ in range(5):
        p = first_prime(residue - 1, Q, minimum=p + 1)
        inverse = pow(p, -1, Q)
        q1 = first_prime(inverse, Q)
        x = (p * q1 - 1) // Q
        q2 = first_prime(
            inverse, Q, minimum=q1 + 1,
            admissible=lambda q: gcd(x, (p * q - 1) // Q) == 1,
        )
        y = (p * q2 - 1) // Q
        if p % 4 != 3 or any(q % 4 != 3 or (p * q - 1) % Q for q in (q1, q2)) or gcd(x, y) != 1:
            raise ValueError(f"one-cell conditions failed for residue {residue}")
        candidates.append({
            "residue_mod512": residue, "p": p, "q": [q1, q2], "seed_order": p + 1,
            "increment_orders": [Q * x, Q * y],
            "threshold": p + 1 + Q * (x - 1) * (y - 1),
        })
    return min(candidates, key=lambda row: row["threshold"])


def one_cell_control():
    p, q = 3, 683
    p_seed = paley_skew_prime(p)
    cp = p_seed[1:, 1:] - np.eye(p, dtype=np.int8)
    cq = paley_skew_prime(q)[1:, 1:] - np.eye(q, dtype=np.int8)
    patch = (
        np.eye(p * q, dtype=np.int8)
        + np.kron(cq, np.ones((p, p), dtype=np.int8))
        + np.kron(np.eye(q, dtype=np.int8), cp)
    )
    verification = check_matrix(inflate(p_seed, patch, p * q, 1))
    if not verification["rows"]["mod512"] or not verification["columns"]["mod512"]:
        raise ValueError("one-cell control failed")
    return {"p": p, "q": q, "seed_order": p + 1, **verification}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results/kline_mod512_thresholds.json"))
    args = parser.parse_args()
    rows = [threshold_for(n) for n in range(4, PERIOD, 8)]
    one_cell = [one_cell_threshold(n) for n in range(12, Q, 8)]
    report = {
        "source": "https://doi.org/10.5281/zenodo.24787793",
        "proof_scope": "arithmetic instantiation of Appendix A, conditional on the cited mark constructions",
        "period": PERIOD,
        "odd_quarter_order_residues": len(rows),
        "min_threshold": min(row["threshold"] for row in rows),
        "max_threshold": max(row["threshold"] for row in rows),
        "all_multiples_of_four_with_yum_doubling_threshold": max(row["threshold"] for row in rows),
        "one_cell_max_threshold": max(row["threshold"] for row in one_cell),
        "one_cell_rows": [{"residue_mod512": 4, "direct": "J - 2I", "threshold": 4}, *one_cell],
        "rows": rows,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    args.output.with_name("one_cell_2052.json").write_text(
        json.dumps(one_cell_control(), indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({key: value for key, value in report.items() if key not in ("rows", "one_cell_rows")}))


if __name__ == "__main__":
    main()
