"""Replay necessary integer Gram inequalities for five-word conference inflation."""

import argparse
import json
from collections import Counter
from itertools import combinations, islice
from math import gcd
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model


def form_coefficients(size, amplitude):
    """Each row gives the coefficients of z-transpose C z for an integer z."""
    points = np.arange(size, dtype=np.int64)
    translated = (points[:, None] + points[None, :]) % size
    return np.asarray([
        (vector[:, None] * vector[translated]).sum(axis=0)
        for frequency in range(1, size//2 + 1)
        for vector in (np.rint(amplitude*np.cos(2*np.pi*frequency*points/size)).astype(np.int64),)
    ])


def check_quotient(amplitude):
    """Exhaust the high shifts for the quotient by the subgroup of size three."""
    coefficients = form_coefficients(43, amplitude)
    paired = coefficients[:, 1:22] + coefficients[:, 22:][:, ::-1]
    baseline = 291*coefficients.sum(axis=1) + 415*coefficients[:, 0]
    remaining = 0
    failures = Counter()
    choices = combinations(range(21), 9)
    while subset := list(islice(choices, 4096)):
        indicators = np.zeros((len(subset), 21), dtype=np.int64)
        indicators[np.arange(len(subset))[:, None], np.array(subset)] = 1
        forms = baseline[:, None] + 192*paired @ indicators.T
        witness = np.argmin(forms, axis=0)
        minima = forms[witness, np.arange(len(subset))]
        remaining += int(np.count_nonzero(minima >= 0))
        failures.update((witness[minima < 0] + 1).tolist())
    return {"quotient_order": 43, "full_negative_words": 0, "near_subgroup_order": 3,
            "diagonal_overlap": 706, "off_diagonal_overlaps": [291, 483],
            "high_unordered_shifts": 9, "tested": sum(failures.values()) + remaining,
            "survivors": remaining, "negative_forms_by_frequency": dict(failures)}


def check_trivial_subgroup(full_words, amplitude, seconds, seed):
    """Search all circular overlap vectors subject to integer quadratic forms."""
    coefficients = form_coefficients(129, amplitude)
    baseline = (97+full_words)*coefficients.sum(axis=1) + (159-full_words)*coefficients[:, 0]
    paired = coefficients[:, 1:65] + coefficients[:, 65:][:, ::-1]
    model = cp_model.CpModel()
    high = [model.new_bool_var(f"high_shift_{i}") for i in range(1, 65)]
    model.add(sum(high) == 29-full_words)
    # There are only 44 nonzero shifts that do not generate the group.
    # Some high shift generates it, so multiplication can make shift 1 high.
    model.add(high[0] == 1)
    for constant, row in zip(baseline, paired.tolist(), strict=True):
        divisor = gcd(*row)
        if divisor:
            minimum = -(int(constant)//(64*divisor))
            model.add(sum((value//divisor)*bit for value,bit in zip(row,high,strict=True)) >= minimum)
        elif constant < 0:
            model.add_bool_or([])
    solver = cp_model.CpSolver()
    solver.parameters.num_workers = 2
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.random_seed = seed
    status = solver.solve(model)
    result = {"group_order": 129, "full_negative_words": full_words, "near_subgroup_order": 1,
              "diagonal_overlap": 256, "off_diagonal_overlaps": [97+full_words, 161+full_words],
              "high_unordered_shifts": 29-full_words, "integer_form_count": len(coefficients),
              "status": solver.status_name(status), "seconds_limit": seconds,
              "elapsed_seconds": solver.wall_time, "random_seed": seed, "branches": solver.num_branches}
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        result["high_shift_indices"] = [i for i,bit in enumerate(high,1) if solver.value(bit)]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amplitude", type=int, default=1000)
    parser.add_argument("--seconds", type=float, default=350)
    parser.add_argument("--random-seed", type=int, default=20261207)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.amplitude <= 10000:
        parser.error("amplitude must be between 1 and 10000")
    quotient = check_quotient(args.amplitude)
    cases = [check_trivial_subgroup(f, args.amplitude, args.seconds, args.random_seed+f) for f in (0,1)]
    excluded = quotient["survivors"] == 0 and all(row["status"] == "INFEASIBLE" for row in cases)
    result = {"order": 4348, "seed_conference_order": 126, "inflation_points": 129, "repeated_vertices": 16,
              "coefficient_amplitude": args.amplitude, "quotient": quotient, "trivial_subgroup": cases,
              "status": "EXCLUDED" if excluded else "UNDECIDED_BY_PROJECTION"}
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"orders_checked": [43,129], "quotient_patterns": quotient["tested"],
                      "trivial_subgroup": [row["status"] for row in cases], "status": result["status"]}))


if __name__ == "__main__":
    main()
