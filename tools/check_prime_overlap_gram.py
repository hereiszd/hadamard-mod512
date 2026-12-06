"""Check necessary integer Gram inequalities for cyclotomic sign sequences."""

import argparse
import json
from math import isqrt
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from reduction import prime_power
from search_prime_cosets import coset_labels, match_prime_profiles, primitive_root, search_case, single_shift_bounds
from search_split_fibre import watch


def gram_probe(prime, index, labels):
    """Choose a zero-sum integer vector and compute its exact correlations."""
    effective_index = index if (prime - 1) // index % 2 == 0 else index // 2
    scale = min(10_000, isqrt(((1 << 60) - 1) // (2 * prime**3)))
    if not scale:
        raise ValueError("prime too large for the integer probe bounds")
    angles = (2 * np.pi / prime) * np.arange(1, (prime + 1) // 2)
    first = np.rint(scale * np.sin(angles)).astype(np.int64)
    vector = np.r_[0, first, -first[::-1]]
    correlations = np.fromiter((vector @ np.roll(vector, u) for u in range(prime)),
                               count=prime, dtype=np.int64)
    groups = (labels[1:] - 1) % effective_index
    sums = [int(correlations[1:][groups == j].sum()) for j in range(effective_index)]
    norm = int(correlations[0])
    if sum(sums) != -norm:
        raise ValueError("the integral probe is not zero-sum")
    return norm, sums


def gram_status(norm, coefficients, diagonal, width, mass, seconds, stop_file, nonconstant=False):
    model = cp_model.CpModel()
    index = len(coefficients)
    levels = [model.new_int_var(0, width, f"overlap_{j}") for j in range(index)]
    model.add(sum(levels) == mass)
    model.add_min_equality(levels[0], levels)
    if nonconstant:
        model.add(levels[0] < mass // index)
    # An orbit of valid levels contains one with a lexicographically least prefix.
    prefix = min(7, index, max(1, 36 // (width + 1).bit_length()))
    weights = [(width + 1)**i for i in range(prefix - 1, -1, -1)]
    key = sum(w * level for w, level in zip(weights, levels))
    for shift in range(index):
        form = sum(128 * coefficients[(j + shift) % index] * level for j, level in enumerate(levels))
        model.add(diagonal * norm + form >= 0)
        if shift:
            model.add(key <= sum(w * levels[(j + shift) % index] for j, w in enumerate(weights)))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = seconds
    solver.parameters.num_search_workers = 1
    done = Event()
    if stop_file is not None:
        Thread(target=watch, args=(stop_file, solver, done), daemon=True).start()
    try:
        found = solver.solve(model)
    finally:
        done.set()
    if found == cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    return solver.status_name(found)


def check_case(prime, index, minority, seconds, stop_file=None, match_survivors=False):
    stop = stop_file.exists if stop_file is not None else lambda: False
    result = search_case(prime, index, stop, minority, profiles_only=True)
    result["method"] = "integer_overlap_gram"
    profiles = result.get("profiles_after_pruning", ())
    if not profiles:
        return result

    labels = coset_labels(prime, primitive_root(prime), index)
    bounds = single_shift_bounds(labels, {level for profile in profiles for level in profile}, stop)
    if bounds is None:
        return {**result, "interrupted": True}

    norm, coefficients = gram_probe(prime, index, labels)
    orbit_size = (prime - 1) // index
    shift_orbit = (prime - 1) // len(coefficients)
    cases = []
    solved = {}
    nonconstant = {}
    for profile in profiles:
        if stop():
            break
        sizes = [min(orbit_size * level, prime - orbit_size * level) for level in profile]
        size = sum(sizes)
        residue = (size - prime) % 128
        total = sum(value * (value - 1) for value in sizes)
        lower = (sum(bounds[level][0] for level in profile) - residue + 127) // 128
        upper = (sum(bounds[level][1] for level in profile) - residue) // 128
        base = residue + 128 * lower
        width = upper - lower
        mass_numerator = total - (prime - 1) * base
        mass_divisor = 128 * shift_orbit
        mass, remainder = divmod(mass_numerator, mass_divisor)
        diagonal = size - base
        signature = (diagonal, width, mass)
        record = {"profile": profile, "minimum_overlap": base, "width": width, "diagonal": diagonal}
        if remainder:
            record.update(status="INFEASIBLE", mass_numerator=mass_numerator, mass_divisor=mass_divisor)
        else:
            if signature not in solved:
                solved[signature] = gram_status(norm, coefficients, *signature, seconds, stop_file)
            record.update(status=solved[signature], mass=mass)
            if solved[signature] in ("OPTIMAL", "FEASIBLE") and mass % len(coefficients) == 0:
                if signature not in nonconstant:
                    nonconstant[signature] = gram_status(norm, coefficients, *signature, seconds,
                                                         stop_file, nonconstant=True)
                record["nonconstant_status"] = nonconstant[signature]
                if nonconstant[signature] == "INFEASIBLE":
                    record["constant_correlation"] = 4 * (prime - diagonal + 128 * (mass // len(coefficients)))
        cases.append(record)

    result["probe_norm_squared"] = norm
    result["probe_coefficients"] = coefficients
    result["gram_cases"] = cases
    remaining = [case["profile"] for case in cases if case["status"] != "INFEASIBLE"]
    if len(cases) != len(profiles) or stop():
        result["interrupted"] = True
    elif not remaining:
        result["status"] = "EXCLUDED"
    elif match_survivors:
        return match_prime_profiles(prime, index, labels, remaining, result, stop)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--coset-index", type=int, required=True)
    parser.add_argument("--max-minority-cosets", type=int, required=True)
    parser.add_argument("--seconds-per-model", type=float, default=30)
    parser.add_argument("--match-survivors", action="store_true", help="search the surviving support profiles")
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    prime, remainder = divmod(args.order, 4)
    index = args.coset_index
    if (remainder or prime % 2 != 1 or prime_power(prime) != (prime, 1) or index < 1
            or (prime - 1) % index or not 0 <= args.max_minority_cosets <= index // 2
            or args.seconds_per_model <= 0):
        parser.error("require four times an odd prime, a valid coset index, and a nonnegative minority limit")
    if args.match_survivors and index >= 62:
        parser.error("matching requires masks with at most 61 cosets")
    report = check_case(prime, index, args.max_minority_cosets, args.seconds_per_model,
                        args.stop_file, args.match_survivors)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    temporary.replace(args.output)
    cases = report.get("gram_cases", ())
    print(json.dumps({"order": report["order"], "index": index, "status": report["status"],
                      "profiles_checked": len(cases),
                      "infeasible_profiles": sum(case["status"] == "INFEASIBLE" for case in cases)}))


if __name__ == "__main__":
    main()
