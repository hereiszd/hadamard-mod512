"""Generate the residue ledger and classify its finite base orders."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from functools import cache
from io import StringIO
from math import isqrt
from pathlib import Path

import numpy as np

from collect_local_searches import write_atomic
from fibre_correlations import amicable, check_split_template, check_unsplit_template

MODULUS = 512
RESIDUES = range(4, MODULUS, 8)
PROVED_STATUSES = {"verified_exact", "proved_exact", "verified_mod512_two_sided", "proved_mod512_two_sided"}
YUM = Path("data/sources/yum")
YUM_URL = "https://github.com/syumdev/hadamard-mod256/blob/76f228771f04fbf4e9e55e0a1e58b6225d49d74f/"
PALEY_URL = "https://arxiv.org/html/2610.27175v2#S2"
MIYAMOTO_URL = "https://doi.org/10.1016/0097-3165(91)90008-5"
YAMADA_URL = "https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/some-new-series-of-hadamard-matrices/2CF4B3D949273D45717E6F5FED183827"
SCARPIS_URL = "https://arxiv.org/abs/1601.00635"
PALEY_BLOCKS_URL = "https://arxiv.org/html/2610.27175v2#S4"
COOPER_WALLIS_URL = "https://doi.org/10.1017/S0004972700045019"
TURYN_URL = "https://doi.org/10.1016/0097-3165(72)90095-7"
SMALL_T_URL = "https://arxiv.org/pdf/1008.2043#page=4"
WT_NEAR_URL = "https://arxiv.org/html/2605.08661v2#S2.SS3"
T_SURVEY_URL = "https://arxiv.org/html/2610.27175v2#S4.T3"
T_TOWERS_URL = "https://hexagonmath.org/pdf/2611.01070v3#page=13"
T_JONES_URL = "https://github.com/JD-Jones-ASES/Hadamard-T/tree/4213419f9adb1aabf54934183cb2d8d87b8a07f8"
MIYAMOTO_BLOCKS_URL = "https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/hadamard/MIYAMOTO_BLOCKS.md"
NEGAPERIODIC_GOLAY_URL = "https://arxiv.org/abs/1508.00640"
SYMMETRIC_WT_PRODUCT_URL = "https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf"
NEAR_WILLIAMSON_ORDERS = {*range(1,70,2),73,79,91,93,95,97,103,109,127,133,181}


@cache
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


def yang_t_matrices(limit):
    """T sequences from Golay pairs, base sequences, and Yang multiplication."""
    source = "https://arxiv.org/pdf/0912.5091#page=3"
    golay = {1}
    for factor in (2,10,26):
        products = {n*factor for n in golay if n*factor<=limit}
        while products:
            golay.update(products)
            products = {n*factor for n in products if n*factor<=limit}
    base_lengths = {2*n+1:(n+1,n) for n in sorted(golay|set(range(1,41)))}
    base_lengths.update({n+1:(n,1) for n in sorted(golay) if n%2 == 0})
    yang_numbers = {2*n+1:n for n in sorted(golay|set(range(2,41,2)))}
    matrices = {}
    for length,pair in sorted(base_lengths.items()):
        if length <= limit:
            matrices[length] = {"source":source,"base_sequence_lengths":pair}
        for multiplier,seed in sorted(yang_numbers.items()):
            if length*multiplier > limit:
                break
            matrices.setdefault(length*multiplier,{
                "source":source,"base_sequence_lengths":pair,"yang_number":multiplier,
                "golay_seed_length" if seed in golay else "near_normal_seed_length":seed,
            })
    return matrices


def ordinary_proofs(controls, skew_sources, conference_sources, t_inputs, williamson_inputs, miyamoto_blocks):
    """Resolve ordinary existence by descending to exact witnesses or smaller orders."""
    def skew_evidence(n):
        seed = n
        while seed % 4 == 0:
            if seed in skew_sources:
                return seed, skew_sources[seed]
            if prime_power(seed-1):
                return seed, PALEY_URL
            seed //= 2
        return None, None

    @cache
    def symmetric_wt(w):
        if w in NEAR_WILLIAMSON_ORDERS:
            return {"order":w, "source":WT_NEAR_URL}
        q = 2*w-1
        if q%4 == 1 and prime_power(q):
            return {"order":w, "source":TURYN_URL, "prime_power_q":q}
        if w <= 0 or w%2:
            return None
        half = w//2
        for u in range(1,isqrt(half)+1):
            if half%u == 0 and (left:=symmetric_wt(u)) and (right:=symmetric_wt(half//u)):
                return {"order":w, "source":SYMMETRIC_WT_PRODUCT_URL, "corollary":25,
                        "symmetric_wt_inputs":[left,right]}
        return None

    @cache
    def miyamoto_block_seed(q):
        if q in miyamoto_blocks:
            return {"source":miyamoto_blocks[q]}
        if q%4 != 1 or prime_power(q)!=(q,1):
            return None
        length = (q-1)//2
        for proposition, p in ((6, length-1), (8, 2*length-1)):
            if prime_power(p):
                return {"source":NEGAPERIODIC_GOLAY_URL,"proposition":proposition,
                        "prime_power":p,"pair_length":length}
        wt = symmetric_wt(length//2)
        if wt is not None:
            return {"symmetric_williamson_type":wt}
        return None

    @cache
    def williamson_type(w):
        source = williamson_inputs.get(w)
        if source is not None:
            return {"order":w,"source":source}, []
        q = 2*w-1
        if q%4 == 1 and prime_power(q):
            return {"order":w,"source":TURYN_URL,"prime_power_q":q}, []
        if w%4 != 1 or not prime_power(w):
            return None
        theorem = "https://arxiv.org/pdf/1008.2043#page=3"
        w_small = (w-1)//4
        smaller = williamson_type(w_small)
        if smaller is not None:
            evidence, ordinary_inputs = smaller
            return {"order":w,"source":theorem,"theorem":"Miyamoto, Theorem 2.5",
                    "williamson_input":evidence}, ordinary_inputs
        h = (w-1)//2
        if proof(h):
            return {"order":w,"source":theorem,"theorem":"Miyamoto, Theorem 2.5",
                    "ordinary_input_order":h}, [h]
        return None

    @cache
    def proof(n):
        if n in (1, 2):
            return {"construction": "sylvester", "source": PALEY_URL}
        if n <= 0 or n % 4:
            return None
        local = controls.get(n)
        if local is not None and local["status"] == "verified_exact":
            return {"construction": "independent_exact_replay", "source": local["source"]}
        for kind, q, residue in (("paley_I", n - 1, 3), ("paley_II", n//2 - 1, 1)):
            if q % 4 == residue and prime_power(q):
                return {"construction": kind, "source": PALEY_URL, "prime_power_q": q}
        if n % 8 == 0 and proof(n//2):
            return {"construction": "sylvester_doubling", "source": PALEY_URL,
                    "ordinary_inputs": [n//2]}
        if n % 16 == 0:
            for left in range(4, isqrt(n) + 1, 4):
                if n % (4*left) == 0 and proof(left) and proof(n//left):
                    return {"construction": "kronecker", "source": PALEY_URL,
                            "ordinary_inputs": [left, n//left]}
        q = n//4
        if q % 4 == 1 and prime_power(q) and proof(q-1):
            return {"construction": "miyamoto", "source": MIYAMOTO_URL, "prime_power_q": q,
                    "ordinary_inputs": [q-1]}
        q -= 2
        input_order = (q+3)//2
        if q % 8 in (1, 5) and prime_power(q):
            if q % 8 == 5:
                kind = "yamada_skew"
                seed, evidence = skew_evidence(input_order)
            else:
                kind = "yamada_conference"
                seed = input_order
                evidence = conference_sources.get(seed)
                if evidence is None and prime_power(seed-1):
                    evidence = PALEY_URL
            if evidence is not None:
                return {"construction": kind, "source": YAMADA_URL, "prime_power_q": q,
                        "structured_input_order": input_order, "input_seed_order": seed,
                        "input_evidence": evidence}
        q = (isqrt(4*n + 1) - 1)//2
        if n == q*(q+1) and q % 4 == 3 and prime_power(q):
            return {"construction": "scarpis", "source": SCARPIS_URL, "prime_power_q": q,
                    "ordinary_inputs": [q+1]}
        if n % 8 == 4:
            for t, t_source in t_inputs.items():
                if n % (4*t):
                    continue
                w = n//(4*t)
                if prime_power(4*w-1):
                    return {"construction":"paley_block_product","source":PALEY_BLOCKS_URL,
                            "prime_power_q":4*w-1, "t_matrix_order":t, "t_matrix_evidence":t_source}
                block_seed = miyamoto_block_seed(w)
                if block_seed is not None:
                    return {"construction":"miyamoto_block_product", "source":MIYAMOTO_BLOCKS_URL,
                            "seed_order":4*w, "seed_evidence":block_seed,
                            "t_matrix_order":t, "t_matrix_evidence":t_source}
                wt = williamson_type(w)
                if wt is not None:
                    wt_evidence, ordinary_inputs = wt
                    result = {"construction":"cooper_wallis_product", "source":COOPER_WALLIS_URL,
                              "t_matrix_order":t, "t_matrix_evidence":t_source,
                              "williamson_type_order":w, "williamson_type_evidence":wt_evidence}
                    if ordinary_inputs:
                        result["ordinary_inputs"] = ordinary_inputs
                    return result
        return None

    return proof


def classify(order, catalog, exact_proof, progressions, progression_file, modular_product):
    classical, published, recipes, local = catalog
    if order in local:
        item = local[order]
        fields = ("status", "source", "construction", "prime_power_q", "proof_seed_order", "proof_step",
                  "rows_gcd", "columns_gcd", "matrix_sha256")
        return {key: item[key] for key in fields if key in item}
    proof = exact_proof(order)
    if proof is not None:
        fields = ("source", "construction", "prime_power_q")
        return {"status": "proved_exact", **{k: proof[k] for k in fields if k in proof}}
    for item in progressions.get(order % MODULUS, ()):
        h, step = item["seed_order"], item["step"]
        if order > h and (order-h) % step == 0:
            record = {
                "status": "proved_mod512_two_sided",
                "source": progression_file.as_posix(),
                "construction": f"weight-{item['weight']} marked progression",
                "proof_seed_order": h, "proof_step": step,
            }
            full = item.get("first_matrix")
            if full is not None and full["order"] == order:
                if not full["rows"]["mod512"] or not full["columns"]["mod512"]:
                    raise ValueError(f"invalid first matrix in marked progression from {h}")
                record.update(
                    status="verified_mod512_two_sided",
                    rows_gcd=full["rows"]["gcd"], columns_gcd=full["columns"]["gcd"],
                    matrix_sha256=full["sha256_packed_rows"],
                )
            return record
    product = modular_product(order)
    if product is not None:
        return {"status":"proved_mod512_two_sided",**{
            k:product[k] for k in ("source","construction","prime_power_q","proof_seed_order") if k in product
        }}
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


def marked_cover(a, records, file):
    phases = defaultdict(dict)
    for item in records:
        step,seed = item["step"],item["seed_order"]
        part = phases[step]
        residue = seed % step
        part[residue] = min(seed,part.get(residue,seed))
    candidates = []
    for step,values in phases.items():
        if len(values) == step//MODULUS:
            threshold = max(a,max(values.values())-step+MODULUS)
            candidates.append({
                "method": "marked_progression_cover", "T": threshold,
                "base_count": (threshold-a)//MODULUS, "largest_base": threshold-MODULUS,
                "period": step, "phase_seeds": dict(sorted(values.items())), "replay": file.as_posix(),
            })
    return min(candidates,key=lambda item:item["T"],default=None)


def timed_search_results(output, controls):
    patterns = {
        "split_fibre": "split_fibre_*.json",
        "paley_paired_cosets": "paley_two_coset_*.json",
        "dyadic_inflation": "dyadic_p257_*.json",
        "prime_coset": "prime_coset_witness_*.json",
        "octonion_257": "octonion_257_[0-9]*.json",
        "octonion_257_pairs": "check_octonion_257_pairs_*.json",
        "bordered_goethals_seidel": "bordered_cosets_*.json",
        "bordered_goethals_seidel_pairs": "exact_bordered_cosets_*.json",
        "hanson_border": "hanson_border_[0-9]*.json",
        "quotient_border": "quotient_border_[0-9]*_dec07_attempt[0-9]*.json",
        "native_skew": "native_skew_core_[0-9]*.json",
        "modular_t_matrix_product": "modular_t_core_[0-9]*.json",
        "equivariant_t_matrix_product": "equivariant_t_cp_[0-9]*_dec07_attempt[0-9]*.json",
        "coupled_multiplier_inflation": "coupled_inflation_[0-9]*.json",
        "translated_quadratic_gs_cpsat": "quadratic_translate_gs_cp_[0-9]*.json",
        "aligned_golay_bases_cpsat": "aligned_golay_cp_[0-9]*_dec07_attempt[0-9]*.json",
        "cyclic_core_asymmetry": "cyclic_asymmetry_cp_[0-9]*.json",
        "dyadic_257_idempotents": "dyadic_257_idempotents_[0-9]*.json",
    }
    reports = {}
    for name, pattern in patterns.items():
        rows = []
        for path in sorted(output.glob(pattern)):
            item = json.loads(path.read_text(encoding="utf-8"))
            order, status = item["order"], item["status"]
            modulus = item.get("modulus", MODULUS)
            rows.append({"order":order, "status":status, "evidence":path.as_posix(),
                         "modulus":modulus, "seconds":item.get("elapsed_seconds")})
            if modulus != MODULUS or not (status in ("OPTIMAL","FEASIBLE")
                                         or name in {"native_skew", "cyclic_core_asymmetry",
                                                     "dyadic_257_idempotents"} and status == "PROVED"):
                continue
            matrix = item["full_matrix"]
            if matrix["order"] != order or not all(matrix[side]["mod512"] for side in ("rows","columns")):
                raise ValueError(f"search witness failed its recorded Gram checks: {path}")
            controls.setdefault(order, {
                "status":"verified_mod512_two_sided", "source":path.as_posix(), "construction":name,
                "rows_gcd":matrix["rows"]["gcd"], "columns_gcd":matrix["columns"]["gcd"],
                "matrix_sha256":matrix["sha256_packed_rows"],
            })
        if rows:
            reports[name] = rows
    return reports


def verified_product_templates(output):
    templates, amicable_templates = defaultdict(dict),defaultdict(dict)
    for table in sorted(output.glob("product_fibre_templates*.json")):
        for case in json.loads(table.read_bytes()):
            if case["status"] != "PROVED":
                continue
            p,q = case["outer"],case["inner_mod512"]
            split = case.get("split_inner",False)
            check = check_split_template if split else check_unsplit_template
            if not check(p,q,case["types"],MODULUS):
                raise ValueError(f"invalid finite product template for {p} x {q}")
            source = f"{table.as_posix()} (outer {p}, inner {q} mod 512)"
            templates[p].setdefault(q,source)
            if amicable(p,q,case["types"],split,MODULUS):
                amicable_templates[p].setdefault(q,source)
    for path in sorted(output.glob("split_fibre_*.json")):
        case = json.loads(path.read_bytes())
        if (case["status"] not in ("OPTIMAL","FEASIBLE","PROVED") or case.get("modulus")!=MODULUS
                or case.get("point") is not None or len(case["group"])!=2 or "seed_order" in case
                or case.get("inner_orbit_index") is not None):
            continue
        p,inner = case["group"]
        if case["order"]!=4*p*inner or not check_unsplit_template(p,inner,case["types"],MODULUS):
            raise ValueError(f"invalid direct unsplit search certificate: {path}")
        for q in range(inner%4,MODULUS,4):
            if q not in templates[p] and check_unsplit_template(p,q,case["types"],MODULUS):
                templates[p][q] = path.as_posix()
    return templates,amicable_templates


def verified_prime_cosets(output):
    from search_2876 import coset_labels, words_for
    from search_paley_two_rank4 import primitive_root

    proofs = {}
    for path in (output/"prime_coset_exhaustive.json",output/"prime_coset_sparse.json"):
        if not path.exists():
            continue
        for case in json.loads(path.read_bytes()):
            if case["status"] != "PROVED":
                continue
            order,q,index = (case[key] for key in ("order","prime","index"))
            masks = case["masks"]
            if (order!=4*q or prime_power(q)!=(q,1) or index<1 or (q-1)%index
                    or case["modulus"]!=MODULUS or len(masks)!=4
                    or any(mask<0 or mask%2 or mask>=1<<(index+1) for mask in masks)):
                raise ValueError(f"invalid prime coset certificate at order {order}")
            labels = coset_labels(q,primitive_root(q),index)
            words = words_for(masks,labels)
            reps = [int(np.flatnonzero(labels==k)[0]) for k in range(1,index+1)]
            correlations = {int(np.sum(words*np.roll(words,s,axis=1))) for s in reps}
            if sorted(correlations)!=case["off_zero_autocorrelations"] or any(c%MODULUS for c in correlations):
                raise ValueError(f"prime coset correlation replay failed at order {order}")
            proofs.setdefault(order,{"source":path.as_posix(),"prime_power_q":q,
                                     "construction":f"Goethals-Seidel over GF({q}), coset index {index}"})
    return proofs


def modular_sequence_proofs(templates, amicable_templates, t_inputs, prime_cosets):
    @cache
    def proof(n):
        if n in prime_cosets:
            return prime_cosets[n]
        for outer,phases in templates.items():
            q,r = divmod(n,4*outer)
            source = phases.get(q%MODULUS)
            if r==0 and source and prime_power(q):
                return {"source":source,"construction":f"quadratic fibres over Z/{outer} x GF({q})",
                        "prime_power_q":q}
        for t,t_source in t_inputs.items():
            if n%(4*t):
                continue
            for outer,phases in amicable_templates.items():
                q,r = divmod(n,4*t*outer)
                source = phases.get(q%MODULUS)
                if r==0 and source and prime_power(q):
                    return {"source":COOPER_WALLIS_URL,"construction":"modular Cooper-Wallis product",
                            "proof_seed_order":4*outer*q,"t_matrix_order":t,"t_matrix_evidence":t_source,
                            "amicable_fibre_evidence":source,"prime_power_q":q}
        return None
    return proof


def progression_covers(path, method):
    if not path.exists():
        return {}
    covers = {}
    for case in json.loads(path.read_bytes()):
        a, period, certificate = case["residue"], case["period"], case["certificate"]
        threshold = certificate["T"]
        covers[a] = {"method": method, "T": threshold, "base_count": (threshold-a)//MODULUS,
                     "largest_base": threshold-MODULUS, "period": period, "phase_seeds": certificate["phase_seeds"],
                     "replay": path.as_posix()}
    return covers


def corner_templates(output):
    from replay_conference_patches import patch_specification

    templates = defaultdict(dict)
    progressions = output / "direct_inflation_progressions.json"
    witnesses = output / "direct_inflation_witnesses.json"
    for source in (progressions, witnesses, output / "extend_2876_15164_20261218.json"):
        if not source.exists():
            continue
        content = json.loads(source.read_bytes())
        for case in ([content] if isinstance(content,dict) else content):
            residue = case["residue"] if "templates" in case else case["order"] % MODULUS
            for word_spec in case.get("templates", [case]):
                rank = len(word_spec.get("masks", ()))
                p = word_spec.get("p", 0)
                if rank in (2, 4) and p > 1 and p % 256 == 1:
                    step = rank * (p - 1)
                    templates[residue].setdefault(step, (source, json.loads(patch_specification(word_spec))))
    return templates


def corner_cover(residue, original_threshold, templates, classify_base):
    from replay_direct_inflations import direct_patch_checks

    candidates = []
    for period, (source, template) in sorted(templates.items()):
        seeds = {}
        for n in range(residue, original_threshold, MODULUS):
            phase = str(n % period)
            if phase in seeds:
                continue
            proof = classify_base(n)
            if proof["status"] in PROVED_STATUSES:
                seeds[phase] = {"order": n, **proof}
        if len(seeds) != period // MODULUS:
            continue
        starts = {phase: seed["order"] for phase, seed in seeds.items()}
        threshold = max(residue, max(starts.values()) - period + MODULUS)
        if threshold < original_threshold:
            candidates.append((threshold, period, source, template, starts, seeds))
    if not candidates:
        return None
    threshold, period, source, template, starts, seeds = min(candidates, key=lambda item: item[:2])
    _, checks = direct_patch_checks(template, residue)
    return {"residue": residue, "period": period, "template_source": source.as_posix(),
            "template": template, "seeds": seeds,
            "certificate": {"T": threshold, "phase_seeds": starts, **checks}}


def write_ledger(output, controls, check_corner_covers=False):
    timed_reports = timed_search_results(output, controls)
    product_templates, amicable_templates = verified_product_templates(output)
    conference_patches = output / "conference_patches.json"
    if conference_patches.exists():
        for case in json.loads(conference_patches.read_bytes()):
            order = case["order"]
            gram = case["structured_gram"]
            if gram["modulus"] != MODULUS or not all(gram[side]["mod512"] for side in ("rows", "columns")):
                raise ValueError(f"invalid replicated conference Gram for order {order}")
            proof = {"status": "proved_mod512_two_sided", "source": conference_patches.as_posix(),
                     "construction": "replicated Paley conference", "prime_power_q": case["q"],
                     "proof_seed_order": 2 * (case["q"] + 1)}
            if full := case.get("full_matrix"):
                if full["order"] != order or not all(full[side]["mod512"] for side in ("rows", "columns")):
                    raise ValueError(f"invalid full replicated conference Gram for order {order}")
                proof.update(status="verified_mod512_two_sided", rows_gcd=full["rows"]["gcd"],
                             columns_gcd=full["columns"]["gcd"], matrix_sha256=full["sha256_packed_rows"])
            controls.setdefault(order, proof)
    for filename in ("direct_inflation_witnesses.json", "realified_inflation_witnesses.json",
                     "extend_2876_15164_20261218.json"):
        direct_inflations = output / filename
        if not direct_inflations.exists():
            continue
        content = json.loads(direct_inflations.read_bytes())
        for case in ([content] if isinstance(content,dict) else content):
            order, gram = case["order"], case["structured_gram"]
            if gram["modulus"] != MODULUS or not all(gram[k]["mod512"] for k in ("rows", "columns")):
                raise ValueError(f"invalid direct inflation Gram for order {order}")
            if case.get("impulse_pair"):
                construction = "Goethals–Seidel patch with paired signed impulses"
            elif "patch" in case:
                construction = "realified conference patch on a Hadamard seed"
            elif len(case["masks"]) == 8:
                construction = "direct octonion inflation"
            else:
                construction = "factored Goethals–Seidel inflation" if "coset_indices" in case else "Goethals–Seidel inflation"
            proof = {"status": "proved_mod512_two_sided", "source": direct_inflations.as_posix(),
                     "construction": construction, "proof_seed_order": case["seed_order"]}
            if full := case.get("full_matrix"):
                if full["order"] != order or not all(full[k]["mod512"] for k in ("rows", "columns")):
                    raise ValueError(f"invalid full direct inflation Gram for order {order}")
                proof.update(status="verified_mod512_two_sided", rows_gcd=full["rows"]["gcd"],
                             columns_gcd=full["columns"]["gcd"], matrix_sha256=full["sha256_packed_rows"])
            controls.setdefault(order, proof)
    rank_four_extensions = output / "rank_four_extensions.json"
    if rank_four_extensions.exists():
        from replay_rank_four_extensions import replay as replay_rank_four_extensions

        extensions = json.loads(rank_four_extensions.read_bytes())
        if extensions != replay_rank_four_extensions():
            raise ValueError("a rank-four extension does not reproduce")
        for entry in extensions:
            controls.setdefault(entry["order"], {
                "status": "proved_mod512_two_sided", "source": rank_four_extensions.as_posix(),
                "construction": "rank-four inflation with a guaranteed seed corner",
                "proof_seed_order": entry["seed_order"], "proof_step": entry["step"],
            })
    native_difference = output / "native_difference_cores_20261208.json"
    if native_difference.exists():
        for entry in json.loads(native_difference.read_bytes()):
            if entry["status"] != "PROVED":
                continue
            from search_native_difference_cores import replay as replay_native_difference

            evidence = replay_native_difference(entry)
            if any(entry[key] != value for key, value in evidence.items()):
                raise ValueError("a normalized difference core does not reproduce")
            record = {"status": "proved_mod512_two_sided", "source": native_difference.as_posix(),
                      "construction": "normalized group-developed difference core"}
            if full := evidence.get("full_matrix"):
                record.update(status="verified_mod512_two_sided", rows_gcd=full["rows"]["gcd"],
                              columns_gcd=full["columns"]["gcd"], matrix_sha256=full["sha256_packed_rows"])
            controls.setdefault(entry["order"], record)
    semidirect = output / "semidirect_difference_cores_20261208.json"
    if semidirect.exists():
        for entry in json.loads(semidirect.read_bytes()):
            if entry["status"] != "PROVED":
                continue
            from search_semidirect_difference_cores import SemidirectCore

            scope = SemidirectCore(entry["complement"], entry["primes"], entry["multipliers"], entry["indices"],
                                   entry["conjugation_invariant"])
            full = scope.replay(entry["mask"])
            if full != entry["full_matrix"]:
                raise ValueError("a semidirect difference core does not reproduce")
            controls.setdefault(entry["order"], {
                "status": "verified_mod512_two_sided", "source": semidirect.as_posix(),
                "construction": "normalized semidirect difference core",
                "rows_gcd": full["rows"]["gcd"], "columns_gcd": full["columns"]["gcd"],
                "matrix_sha256": full["sha256_packed_rows"],
            })
    conference_covers = progression_covers(output / "conference_progressions.json", "conference_progression_cover")
    direct_covers = progression_covers(output / "direct_inflation_progressions.json", "direct_inflation_cover")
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
    progression_file = output / "marked_progressions.json"
    progressions = defaultdict(list)
    if progression_file.exists():
        for item in json.loads(progression_file.read_text(encoding="utf-8")):
            h,w,s,a,u,v,step = (item[k] for k in (
                "seed_order","weight","mark_size","residue","outer_core","inner_core","step"))
            if (a not in RESIDUES or h < s or h % MODULUS != a or w+1 != s
                    or u*v % MODULUS != 1 or step != s*(u*v-1) or step <= 0
                    or (w*(v+1)-h) % MODULUS or len(item["cores"]) != 2):
                raise ValueError(f"invalid marked progression from {h} with step {step}")
            progressions[a].append(item)
    weight_three_count = 0
    marked_cover_count = 0
    known_skew = {item["b"] - 1 for items in imported.values() for item in items if item["d"] == 1}
    skew_sources = {
        item["b"]: item["coupling"]["source"] for items in imported.values() for item in items
        if item["d"] == 1
    }
    conference_sources = {
        item["b"]: item["coupling"]["source"] for items in imported.values() for item in items
        if item["coupling"]["certificate"] == "conference_matrix_replayed"
    }
    t_inputs, williamson_inputs, miyamoto_blocks = {}, {}, {}
    exact_file = output/"gsi_exact_replay.json"
    if exact_file.exists():
        reports = json.loads(exact_file.read_text(encoding="utf-8"))
        for _,case in sorted(reports.items(),key=lambda item:int(item[0])):
            if case["status"] != "verified_exact":
                continue
            if "t_matrix_order" in case:
                t_inputs.setdefault(case["t_matrix_order"],case["certificate_source"])
            if "williamson_type_order" in case:
                williamson_inputs.setdefault(case["williamson_type_order"],case["certificate_source"])
            if case["construction"] == "miyamoto-blocks":
                miyamoto_blocks.setdefault(case["field"],case["certificate_source"])
    ingredient_file = output/"gsi_ingredients_replay.json"
    if ingredient_file.exists():
        ingredients = json.loads(ingredient_file.read_text(encoding="utf-8"))
        for t, item in ingredients["t_matrices"].items():
            t_inputs.setdefault(int(t),item["source"])
        for n, item in ingredients["skew"].items():
            skew_sources.setdefault(int(n),item["source"])
    math74_file = output/"math74_ingredients_replay.json"
    if math74_file.exists():
        ingredients = json.loads(math74_file.read_bytes())
        for key,destination in (("t_matrices",t_inputs),("williamson_type",williamson_inputs)):
            for order,item in ingredients[key].items():
                destination.setdefault(int(order),f"{item['source']} ({item['entry']})")
    # Published existence theorems supply ingredients even when we have no local sequence copy.
    for t in range(3,100,2):
        if t != 97:
            t_inputs.setdefault(t,SMALL_T_URL)
    for n in range(2,47,2):
        t_inputs.setdefault(3*n-1,T_SURVEY_URL)
    for t in (97,109,197):
        t_inputs.setdefault(t,T_SURVEY_URL)
    for t in (101,113,131,181):
        t_inputs.setdefault(t,T_JONES_URL)
    for t in (127,631):
        t_inputs.setdefault(t,T_TOWERS_URL)
    for w in sorted(NEAR_WILLIAMSON_ORDERS):
        williamson_inputs.setdefault(w,WT_NEAR_URL)
    splice_options = {}
    for a in RESIDUES:
        if a == 4:
            continue
        candidates = {(item["b"],item["d"]):item for d in (1,2) for item in paley_candidates(a,d)}
        candidates.update({(item["b"],item["d"]):item for item in imported[a]})
        splice_options[a] = candidates
    ingredient_limit = max(min(item["largest_base"] for item in candidates.values())
                           for candidates in splice_options.values())//4
    for order,item in yang_t_matrices(ingredient_limit).items():
        t_inputs.setdefault(order,item)
    exact_proof = ordinary_proofs(controls,skew_sources,conference_sources,
                                 dict(sorted(t_inputs.items())),williamson_inputs,miyamoto_blocks)
    prime_cosets = verified_prime_cosets(output)
    sequence_product = modular_sequence_proofs(product_templates,amicable_templates,t_inputs,prime_cosets)

    def modular_product(n):
        for group, name in ((conference_covers, "reusable Paley conference corners"),
                            (direct_covers, "reusable Goethals–Seidel corners")):
            cover = group.get(n % MODULUS)
            if cover and n >= cover["phase_seeds"][str(n % cover["period"])]:
                return {"source": cover["replay"], "construction": name}
        return sequence_product(n)

    # Phase seeds use the earlier proof families, so no corner cover can cite
    # itself or depend on a seed established by another new corner cover.
    def classify_base(n):
        return classify(n, evidence, exact_proof, progressions, progression_file, modular_product)

    universal_templates = corner_templates(output)
    corner_records = []
    corner_file = output / "corner_progressions.json"
    missing = {"unresolved", "witness_mod256"}
    replay_needed = {"reported_exact", "catalog_exact", "reported_mod512_row", "reported_mod512_two_sided"}
    for a in RESIDUES:
        if a == 4:
            rows.append({"residue": a, "direct": "J - 2I", "base_count": 0, "candidates": []})
            continue
        candidates = splice_options[a]
        shortest_splice = min(item["step"] for item in candidates.values())
        weighted = weight_three_candidate(a, shortest_splice, known_skew)
        ordered = sorted(
            candidates.values(), key=lambda item: (item["base_count"], item["b"] * item["d"])
        )
        if weighted is not None:
            ordered.insert(0, weighted)
            weight_three_count += 1
        cover = marked_cover(a, progressions[a], progression_file)
        if cover is not None and cover["T"] < ordered[0]["T"]:
            ordered.insert(0,cover)
        for group in (conference_covers, direct_covers):
            cover = group.get(a)
            if cover is not None and cover["T"] < ordered[0]["T"]:
                ordered.insert(0,cover)
        if a in universal_templates:
            cover = corner_cover(a, ordered[0]["T"], universal_templates[a], classify_base)
            if cover is not None:
                corner_records.append(cover)
                threshold = cover["certificate"]["T"]
                ordered.insert(0, {"method": "corner_progression_cover", "T": threshold,
                                   "base_count": (threshold-a)//MODULUS, "largest_base": threshold-MODULUS,
                                   "period": cover["period"], "phase_seeds": cover["certificate"]["phase_seeds"],
                                   "replay": corner_file.as_posix()})
        ordered = ordered[:5]
        # Each candidate needs a prefix of the same progression. A longer
        # prefix cannot have fewer missing bases.
        for item in ordered:
            counts = Counter(classify_base(n)["status"] for n in base_orders(a, item))
            item["base_status_counts"] = dict(counts)
            item["without_mod512_witness"] = sum(counts[key] for key in missing)
            item["pending_independent_replay"] = sum(counts[key] for key in replay_needed)
        selected = ordered[0]
        if selected["method"] == "marked_progression_cover":
            marked_cover_count += 1
        class_bases = [{"order": n, "residue": a, **classify_base(n)}
                       for n in base_orders(a, selected)]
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
    if check_corner_covers:
        stored = json.loads(corner_file.read_bytes())
        if stored != corner_records:
            raise ValueError("the phase seeds or a row or column patch proof do not reproduce")
        return {case["residue"]: case for case in stored}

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
        "verified_marked_progressions": sum(map(len, progressions.values())),
        "residues_shortened_by_complete_marked_progressions": marked_cover_count,
        "residues_shortened_by_conference_progressions": sum(
            row.get("selected", {}).get("method") == "conference_progression_cover" for row in rows
        ),
        "residues_shortened_by_direct_progressions": sum(
            row.get("selected", {}).get("method") == "direct_inflation_cover" for row in rows
        ),
        "residues_shortened_by_corner_progressions": len(corner_records),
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
                 "quaternary_conference_search", "native_conference_doubling_20261208",
                 "native_conference_doubling18_20261208", "octonion_257_psd_20261208",
                 "octonion_257_psd_index64_20261208", "octonion_257_psd_index64_refined_20261208",
                 "factored_rank4_20261208",
                 "native_legendre_pairs_20261208", "native_quaternary_20261208",
                 "native_skew_doubling_20261208", "native_skew_projection_20261208",
                 "native_difference_cores_20261208", "coupled_513_projection_20261208",
                 "semidirect_difference_cores_20261208", "sparse_quadratic_t_20261208",
                 "t_orbit_norm_20261208", "t_double_point_20261208", "t_pair_ratios_20261208",
                 "t_opposite_points_20261209", "quadratic_t_radius_20261209",
                 "quadratic_translate_gs_20261209", "cyclic_near_symmetric_3004_projection_20261210",
                 "cyclic_near_skew_resumed_projections_20261210"):
        search_file = output / f"{name}.json"
        if search_file.exists():
            search = json.loads(search_file.read_text(encoding="utf-8"))
            ledger[name] = {
                "evidence": search_file.as_posix(),
                "case_status_counts": dict(Counter(case["status"] for case in search)),
            }
    for name in ("cyclic_asymmetry_20261209", "cyclic_near_skew_one_20261209", "cyclic_near_skew_two_20261209",
                 "cyclic_near_skew_two_week_20261209", "cyclic_near_symmetric_two_week_20261209",
                 "cyclic_near_skew_two_more_week_20261209", "cyclic_near_skew_three_20261210",
                 "cyclic_near_symmetric_two_3004_20261210", "cyclic_near_skew_two_resumed_20261210",
                 "cyclic_near_skew_three_doubling_20261210"):
        search_file = output / f"{name}.jsonl"
        if search_file.exists():
            with search_file.open(encoding="utf-8") as stream:
                counts = Counter(json.loads(line)["status"] for line in stream)
            ledger[name] = {"evidence": search_file.as_posix(), "case_status_counts": dict(counts)}
    for name in ("aligned_golay_bases_20261210", "aligned_golay_bases_extended_20261210"):
        search_file = output / f"{name}.json"
        if search_file.exists():
            scopes = json.loads(search_file.read_bytes())["finished"]
            ledger[name] = {
                "evidence": search_file.as_posix(),
                "case_status_counts": dict(Counter(scope["status"] for scope in scopes)),
            }
    near_skew_file = output / "cyclic_near_skew_3004_projection_20261209.json"
    if near_skew_file.exists():
        scope = json.loads(near_skew_file.read_bytes())
        ledger["cyclic_near_skew_3004_projection_20261209"] = {
            "evidence": near_skew_file.as_posix(), "order": scope["order"],
            "equal_opposite_pairs": scope["equal_opposite_pairs"], "status": scope["status"],
        }
    dyadic_file = output / "search_3004.json"
    if dyadic_file.exists():
        dyadic = json.loads(dyadic_file.read_text(encoding="utf-8"))
        ledger["order_3004"] = {
            "evidence": dyadic_file.as_posix(),
            "ordered_triples_in_scope": dyadic["ordered_triples_in_scope"],
            "passing_mod512_patch_paf": dyadic["passing_mod512_patch_paf"],
        }
    theorem_bases = {base["order"] for base in bases if base["status"] == "proved_exact"
                     and base["construction"] not in ("paley_I", "paley_II")}
    phase_theorem_seeds = {seed["order"] for case in corner_records for seed in case["seeds"].values()
                           if seed["status"] == "proved_exact"}
    if timed_reports:
        ledger["timed_searches"] = timed_reports
    if product_templates:
        ledger["product_fibre_templates"] = {
            "verified_inner_classes_by_outer":{p:len(cases) for p,cases in sorted(product_templates.items())},
            "amicable_inner_classes_by_outer":{p:len(cases) for p,cases in sorted(amicable_templates.items())},
            "evidence":[p.as_posix() for p in sorted(output.glob("product_fibre_templates*.json"))],
        }
    cw_proofs = {base["order"]:modular_product(base["order"]) for base in bases
                 if base.get("construction")=="modular Cooper-Wallis product"}
    if cw_proofs:
        cw_file = output/"modular_cw_proofs.json"
        cw_file.write_text(json.dumps(cw_proofs,indent=2,sort_keys=True)+"\n",encoding="utf-8")
        ledger["modular_cw_proofs"] = {"base_count":len(cw_proofs),"evidence":cw_file.as_posix()}
    proof_nodes = {}
    remaining = theorem_bases | phase_theorem_seeds
    while remaining:
        n = remaining.pop()
        if n not in proof_nodes:
            node = exact_proof(n)
            if node is None:
                raise ValueError(f"missing ordinary proof at order {n}")
            proof_nodes[n] = node
            remaining.update(node.get("ordinary_inputs", ()))
    proof_file = output / "ordinary_theorem_proofs.json"
    if 5308 in controls and "independent_modular_witness" in controls[5308]:
        item = controls[5308]
        ledger["alternative_witnesses"] = {"5308": {
            "external_exact": {k: item[k] for k in ("source", "doi", "matrix_sha256", "status")},
            "project_modular": item["independent_modular_witness"],
        }}
    ledger["ordinary_theorem_proofs"] = {
        "evidence": proof_file.as_posix(),
        "base_count": len(theorem_bases),
        "base_constructions": dict(Counter(proof_nodes[n]["construction"] for n in theorem_bases)),
    }
    output.mkdir(parents=True, exist_ok=True)
    fields = ("order", "residue", "status", "source", "construction", "prime_power_q",
              "proof_seed_order", "proof_step", "rows_gcd", "columns_gcd", "matrix_sha256")
    stream = StringIO()
    writer = csv.DictWriter(stream, fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(sorted(bases, key=lambda item: item["order"]))
    csv_text = stream.getvalue()
    gap_report = output / "gap_report.csv"
    if not gap_report.exists() or gap_report.read_text(encoding="utf-8") != csv_text:
        write_atomic(gap_report, csv_text.encode("utf-8"))
    corner_file.write_text(json.dumps(corner_records, indent=2) + "\n", encoding="utf-8")
    proof_file.write_text(json.dumps({"base_orders": sorted(theorem_bases),
                                      "corner_phase_seed_orders": sorted(phase_theorem_seeds), "orders": proof_nodes},
                                      indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (output / "mod512_research_ledger.json").write_text(
        json.dumps(ledger, indent=2) + "\n", encoding="utf-8", newline="\r\n"
    )
    return {key: value for key, value in ledger.items() if key != "rows"}


def read_controls(output):
    from certified_cyclotomic import records as cyclic_records
    controls = {}
    for name in (
        "yum_gs_replay.json", "yum_inflation_replay.json", "classical_gs_replay.json", "gsi_exact_replay.json",
        "small_exact_replay.json", "lavi_6876_exact_20261210.json", "local_witnesses.json",
        "verma_nine_exact_20261213.json",
    ):
        verified = output / name
        if verified.exists():
            controls.update({int(order): item for order, item in json.loads(verified.read_text(encoding="utf-8")).items()})
    hanson = output / "hanson_exact_20261214.json"
    if hanson.exists():
        records = json.loads(hanson.read_bytes())
        for n in (3884, 3004):
            item = records[str(n)]
            if (item["order"] != n or item["status"] != "verified_exact"
                    or not item["structure"]["matches_ascii"]
                    or any(item[side] != dict(pairs_checked=n*(n-1)//2, diagonal=n,
                                              max_abs_off_diagonal=0, bad_pairs_mod512=0, mod512=True)
                           or item[side + "_gcd"] != 0 for side in ("rows", "columns"))):
                raise ValueError(f"invalid Hanson Gram receipt at {n}")
            # Keep the original Verma witness for the 3004 corner phase.
            controls.setdefault(n, item)
    matveev = output / "matveev_5036_exact_20261217.json"
    if matveev.exists():
        item = json.loads(matveev.read_bytes())
        n = 5036
        if (item["order"] != n or item["status"] != "verified_exact"
                or item["matrix_sha256"] != "416995c490a3d99a7eb452e880c08e07981eeb7be5814d0d6506fa8095d0520d"
                or any(item[side] != dict(pairs_checked=n*(n-1)//2, diagonal=n,
                                          max_abs_off_diagonal=0, bad_pairs_mod512=0, mod512=True)
                       or item[side + "_gcd"] != 0 for side in ("rows", "columns"))):
            raise ValueError("invalid Matveev Gram receipt at 5036")
        controls[n] = item
    controls.update(cyclic_records(output))
    extra = output / "matveev_5308_exact_20261218.json"
    if extra.exists():
        item = json.loads(extra.read_bytes())
        n = 5308
        if (item["order"] != n or item["status"] != "verified_exact"
                or item["matrix_sha256"] != "db37d89bc5d11bf90da2f75dc7e838f58d1e55183491d5aabb8a2f496906d1fb"
                or any(item[side] != dict(pairs_checked=n*(n-1)//2, diagonal=n,
                                          max_abs_off_diagonal=0, bad_pairs_mod512=0, mod512=True)
                       or item[side + "_gcd"] != 0 for side in ("rows", "columns"))):
            raise ValueError("invalid Matveev Gram receipt at 5308")
        # The ordinary certificate takes precedence in the table. The
        # cyclotomic proof remains a standalone, independently audited input.
        item["independent_modular_witness"] = controls[n]
        controls[n] = item
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    print(json.dumps(write_ledger(args.output, read_controls(args.output)), indent=2))


if __name__ == "__main__":
    main()
