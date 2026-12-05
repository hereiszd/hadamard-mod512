"""Generate the residue ledger and classify its finite base orders."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from math import isqrt
from pathlib import Path

import numpy as np

MODULUS = 512
RESIDUES = range(4, MODULUS, 8)
YUM = Path("data/sources/yum")
YUM_URL = "https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/"
PALEY_URL = "https://arxiv.org/html/2610.27175v2#S2"


def prime_power(n):
    """Return the prime and exponent when n is a positive power of a prime."""
    if n < 2:
        return None
    for factor in range(2, isqrt(n) + 1):
        if n % factor:
            continue
        exponent = 0
        while n % factor == 0:
            n //= factor
            exponent += 1
        return (factor, exponent) if n == 1 else None
    return (n, 1)


def check_coupling(coupling):
    b, d = coupling["b"], coupling["d"]
    matrix = np.array(coupling["P"])
    if b < 2 or d not in (1, 2) or matrix.shape != (b * d, b * d):
        raise ValueError(f"invalid coupling dimensions for b={b}, d={d}")
    if not np.issubdtype(matrix.dtype, np.integer) or not np.isin(matrix, (-1, 0, 1)).all():
        raise ValueError(f"invalid coupling alphabet for b={b}, d={d}")
    blocks = matrix.reshape(b, d, b, d).transpose(0, 2, 1, 3)
    off_diagonal = (~np.eye(b, dtype=bool))[:, :, None]
    matrix = matrix.astype(np.int32)
    if (
        not np.all(np.count_nonzero(blocks, axis=2) == off_diagonal)
        or not np.all(np.count_nonzero(blocks, axis=3) == off_diagonal)
        or not np.array_equal(matrix.T, -matrix)
        or not np.array_equal(matrix @ matrix.T, (b - 1) * np.eye(b * d, dtype=np.int32))
    ):
        raise ValueError(f"coupling identity failed for b={b}, d={d}")


def splice_candidate(a, b, d, certificate, **details):
    threshold = b * (a - d)
    step = threshold - a
    if d not in (1, 2) or b < 2 or step <= 0 or step % MODULUS:
        raise ValueError(f"invalid splice for residue {a} with b={b}, d={d}")
    return {
        "b": b,
        "d": d,
        "T": threshold,
        "step": step,
        "base_count": step // MODULUS,
        "largest_base": threshold - MODULUS,
        "repeated_input": a,
        "method": "splice",
        "coupling": {"certificate": certificate, **details},
    }


def weight_three_candidate(a, limit, known_skew):
    """Use a W(4,3) mark and two regular skew cores in lexicographic order."""
    inner_residue = (a * pow(3, -1, MODULUS) - 1) % MODULUS
    outer_residue = pow(inner_residue, -1, MODULUS)

    def has_core(order):
        return order in known_skew or (order % 4 == 3 and prime_power(order))

    best = None
    max_product = (limit - 1) // 4 + 1
    for inner in range(inner_residue, max_product // outer_residue + 1, MODULUS):
        if not has_core(inner):
            continue
        for outer in range(outer_residue, max_product // inner + 1, MODULUS):
            if has_core(outer):
                step = 4 * (outer * inner - 1)
                if step <= 0 or step % MODULUS:
                    raise ValueError("invalid weight-three expansion")
                if best is None or step < best["step"]:
                    best = {
                        "method": "weight_three_enlargement", "step": step,
                        "T": a + step, "base_count": step // MODULUS,
                        "largest_base": a + step - MODULUS, "mark_size": 4,
                        "mark_weight": 3, "outer_core": outer, "inner_core": inner,
                        "source": "https://doi.org/10.5281/zenodo.24787793",
                        "replay": "results/weight_three_enlargement.json",
                    }
                break
    return best


def paley_candidates(a, d):
    multiplier = a // d
    progression = MODULUS // d
    b = multiplier * pow(multiplier - 1, -1, progression) % progression
    found = 0
    while found < 5:
        q = b - 1
        power = prime_power(q)
        if power and q % 4 == (3 if d == 1 else 1) and b * (a - d) > a:
            yield splice_candidate(
                a, b, d, "paley_skew" if d == 1 else "paley_conference",
                q=q, prime=power[0], exponent=power[1], source=PALEY_URL,
            )
            found += 1
        b += progression


def verified_yum_candidates():
    couplings = json.loads((YUM / "couplings.json").read_text(encoding="utf-8"))
    result = defaultdict(list)
    for item in couplings:
        check_coupling(item)
        b, d = item["b"], item["d"]
        a = b * d * pow(b - 1, -1, MODULUS) % MODULUS
        if a not in RESIDUES or a % 256 != item["residue"]:
            raise ValueError(f"Yum coupling has unexpected residue for b={b}, d={d}")
        if b * (a - d) > a:
            result[a].append(splice_candidate(
                a, b, d, "integer_matrix_replayed",
                source=YUM_URL + "m256/reports/couplings.json",
                source_residue=item["residue"],
            ))
    return result, len(couplings)


def base_catalog(controls):
    with (YUM / "base_orders_status.csv").open(encoding="utf-8", newline="") as source:
        initial = list(csv.DictReader(source))
    with (YUM / "results.jsonl").open(encoding="utf-8") as source:
        published = {item["order"]: item for line in source if (item := json.loads(line))}
    classical = {int(row["order"]) for row in initial if row["classification"] == "classical existence"}
    if len(initial) != 1003 or len(classical) != 852 or len(published) != 151:
        raise ValueError("upstream base-order inventory has unexpected counts")
    if classical & published.keys() or classical | published.keys() != {
        int(row["order"]) for row in initial
    }:
        raise ValueError("upstream classical and modular inventories do not partition the bases")
    if any(
        item["status"] != "PASS" or not item["engines_agree"]
        or item["rows_gcd"] % 256 or item["columns_gcd"] % 256
        for item in published.values()
    ):
        raise ValueError("unexpected upstream mod-256 verification result")
    catalog = json.loads((YUM / "math74_recipes.json").read_text(encoding="utf-8"))
    return classical, published, catalog, controls


def classify(order, catalog):
    classical, published, recipes, local = catalog
    if order in local:
        item = local[order]
        fields = ("status", "source", "construction", "rows_gcd", "columns_gcd", "matrix_sha256")
        return {key: item[key] for key in fields if key in item}
    for kind, q in (("paley_I", order - 1), ("paley_II", order // 2 - 1)):
        power = prime_power(q)
        if power:
            return {
                "status": "proved_exact", "source": PALEY_URL,
                "construction": kind, "prime_power_q": q,
            }
    if order in classical:
        return {"status": "reported_exact", "source": YUM_URL + "m256/reports/base_orders_status.csv"}
    if str(order) in recipes:
        return {
            "status": "catalog_exact", "source": YUM_URL + "m256/classical/math74_recipes.json",
            "construction": recipes[str(order)],
        }
    if order in published:
        item = published[order]
        if item["rows_gcd"] % 512:
            status = "witness_mod256"
        elif item["columns_gcd"] % 512:
            status = "reported_mod512_row"
        else:
            status = "reported_mod512_two_sided"
        return {
            "status": status, "source": YUM_URL + "m256/reports/witnesses/results.jsonl",
            "rows_gcd": item["rows_gcd"], "columns_gcd": item["columns_gcd"],
            "matrix_sha256": item["sha256_packed_rows"],
        }
    return {"status": "unresolved", "source": ""}


def base_orders(a, candidate):
    return range(a, candidate["T"], MODULUS)


def write_ledger(output, controls):
    evidence = base_catalog(controls)
    imported, coupling_count = verified_yum_candidates()
    skew_report = output / "skew_couplings.json"
    skew_count = 0
    if skew_report.exists():
        for item in json.loads(skew_report.read_text(encoding="utf-8")):
            b = item["b"]
            if b < 4 or b % 8 != 4 or item["d"] != 1 or not item["explicit_coupling_checked"]:
                raise ValueError(f"invalid skew coupling report for b={b}")
            a = b * pow(b - 1, -1, MODULUS) % MODULUS
            if b * (a - 1) > a:
                imported[a].append(splice_candidate(
                    a, b, 1, "skew_matrix_replayed", source=item["source"],
                    data=item["certificate"], replay=skew_report.as_posix(),
                ))
                skew_count += 1
    conference_report = output / "conference_couplings.json"
    conference_count = 0
    if conference_report.exists():
        for item in json.loads(conference_report.read_text(encoding="utf-8")):
            b = item["b"]
            if b < 2 or b % 4 != 2 or item["d"] != 2 or not item["explicit_coupling_checked"]:
                raise ValueError(f"invalid conference coupling report for b={b}")
            a = 2 * b * pow(b - 1, -1, MODULUS) % MODULUS
            if a in RESIDUES and b * (a - 2) > a:
                imported[a].append(splice_candidate(
                    a, b, 2, "conference_matrix_replayed", source=item["source"],
                    data=item["certificate"], replay=conference_report.as_posix(),
                ))
                conference_count += 1
    paired_report = output / "paired_gs_couplings.json"
    paired_count = 0
    if paired_report.exists():
        for item in json.loads(paired_report.read_text(encoding="utf-8")):
            if item["status"] == "EXCLUDED":
                continue
            b, d = item["b"], item["d"]
            if (item["status"] != "VERIFIED" or b < 2 or b % 4 != 2
                    or d != 2 or not item["explicit_coupling_checked"]):
                raise ValueError(f"invalid paired GS coupling report for b={b}")
            a = 2 * b * pow(b - 1, -1, MODULUS) % MODULUS
            if a in RESIDUES and b * (a - d) > a:
                imported[a].append(splice_candidate(
                    a, b, d, "gos_pair_replayed", source=item["source"],
                    data=item["certificate"], replay=paired_report.as_posix(),
                ))
                paired_count += 1
    rows = []
    bases = []
    weight_three_count = 0
    known_skew = {item["b"] - 1 for items in imported.values() for item in items if item["d"] == 1}
    missing = {"unresolved", "witness_mod256"}
    replay_needed = {"reported_exact", "catalog_exact", "reported_mod512_row", "reported_mod512_two_sided"}
    for a in RESIDUES:
        if a == 4:
            rows.append({"residue": a, "direct": "J - 2I", "base_count": 0, "candidates": []})
            continue
        candidates = {(item["b"], item["d"]): item for d in (1, 2) for item in paley_candidates(a, d)}
        candidates.update({(item["b"], item["d"]): item for item in imported[a]})
        shortest_splice = min(item["step"] for item in candidates.values())
        weighted = weight_three_candidate(a, shortest_splice, known_skew)
        ordered = sorted(
            candidates.values(), key=lambda item: (item["base_count"], item["b"] * item["d"])
        )
        if weighted is not None:
            ordered.insert(0, weighted)
            weight_three_count += 1
        ordered = ordered[:5]
        # Each candidate needs a prefix of the same progression. A longer
        # prefix cannot have fewer missing bases.
        for item in ordered:
            counts = Counter(classify(n, evidence)["status"] for n in base_orders(a, item))
            item["base_status_counts"] = dict(counts)
            item["without_mod512_witness"] = sum(counts[key] for key in missing)
            item["pending_independent_replay"] = sum(counts[key] for key in replay_needed)
        selected = ordered[0]
        class_bases = [{"order": n, "residue": a, **classify(n, evidence)} for n in base_orders(a, selected)]
        bases.extend(class_bases)
        rows.append({
            "residue": a,
            "base_count": selected["base_count"],
            "smallest_without_mod512_witness": next(
                (base["order"] for base in class_bases if base["status"] in missing), None
            ),
            "selected": selected,
            "candidates": ordered,
        })
    counts = Counter(base["status"] for base in bases)
    absent = sorted(base["order"] for base in bases if base["status"] in missing)
    ledger = {
        "modulus": MODULUS,
        "even_quarter_orders": "Sylvester doubling from Yum's two-sided mod-256 theorem",
        "class_count": len(rows),
        "explicit_yum_couplings_replayed": coupling_count,
        "additional_skew_couplings_replayed": skew_count,
        "additional_conference_couplings_replayed": conference_count,
        "additional_paired_gs_couplings_replayed": paired_count,
        "residues_shortened_by_weight_three_mark": weight_three_count,
        "candidate_domain": "published or replayed couplings, admissible Paley prime powers, and weight-three marked enlargements shorter than the first splice",
        "upstream_mod512_two_sided": sum(
            item["rows_gcd"] % 512 == item["columns_gcd"] % 512 == 0
            for item in evidence[1].values()
        ),
        "base_count": len(bases),
        "largest_base": max(base["order"] for base in bases),
        "status_counts": dict(counts),
        "classes_with_all_bases_locally_proved": [
            row["residue"] for row in rows if row["residue"] == 4
            or not row["selected"]["without_mod512_witness"]
            and not row["selected"]["pending_independent_replay"]
        ],
        "without_mod512_witness_count": len(absent),
        "smallest_without_mod512_witness": absent[:20],
        "rows": rows,
    }
    kline_file = output / "kline_mod512_thresholds.json"
    if kline_file.exists():
        kline = json.loads(kline_file.read_text(encoding="utf-8"))
        ledger["kline_tail"] = {
            "evidence": kline_file.as_posix(), "period": kline["period"],
            "max_threshold": kline["max_threshold"], "proof_scope": kline["proof_scope"],
            "one_cell_max_threshold": kline.get("one_cell_max_threshold"),
        }
    for order in (2876, 2956):
        search_file = output / f"search_{order}.json"
        if search_file.exists():
            search = json.loads(search_file.read_text(encoding="utf-8"))
            ledger[f"order_{order}"] = {
                "evidence": search_file.as_posix(),
                "case_status_counts": dict(Counter(case["status"] for case in search)),
            }
    for name in ("fibre_projection", "alternative_groups_2876", "octonion_correlation_search",
                 "quaternary_conference_search"):
        search_file = output / f"{name}.json"
        if search_file.exists():
            search = json.loads(search_file.read_text(encoding="utf-8"))
            ledger[name] = {
                "evidence": search_file.as_posix(),
                "case_status_counts": dict(Counter(case["status"] for case in search)),
            }
    dyadic_file = output / "search_3004.json"
    if dyadic_file.exists():
        dyadic = json.loads(dyadic_file.read_text(encoding="utf-8"))
        ledger["order_3004"] = {
            "evidence": dyadic_file.as_posix(),
            "ordered_triples_in_scope": dyadic["ordered_triples_in_scope"],
            "passing_mod512_patch_paf": dyadic["passing_mod512_patch_paf"],
        }
    output.mkdir(parents=True, exist_ok=True)
    (output / "mod512_research_ledger.json").write_text(
        json.dumps(ledger, indent=2) + "\n", encoding="utf-8"
    )
    fields = ("order", "residue", "status", "source", "construction", "prime_power_q",
              "rows_gcd", "columns_gcd", "matrix_sha256")
    with (output / "gap_report.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(sorted(bases, key=lambda item: item["order"]))
    return {key: value for key, value in ledger.items() if key != "rows"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    controls = {}
    for name in (
        "yum_gs_replay.json", "yum_inflation_replay.json", "classical_gs_replay.json",
        "small_exact_replay.json", "local_witnesses.json",
    ):
        verified = args.output / name
        if verified.exists():
            controls.update({int(order): item for order, item in json.loads(verified.read_text(encoding="utf-8")).items()})
    print(json.dumps(write_ledger(args.output, controls), indent=2))


if __name__ == "__main__":
    main()
