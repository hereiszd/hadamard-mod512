"""Construct and verify modular progressions from marked ordinary Paley seeds."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from functools import cache, lru_cache
from hashlib import sha256
from math import isqrt
from pathlib import Path

import numpy as np

from build_controls import check_matrix, matrix_packed, read_math74_matrix
from reduction import MODULUS, prime_power
from replay_small_exact import fetch
from replay_weight_three import checked_core, lexicographic_patch
from search_2876 import group_tables


OUTFILE = Path("results/marked_progressions.json")
WEIGHTS = (5, 7, 9, 11, 13)


@cache
def prime_character(p):
    signs = np.full(p, -1, dtype=np.int8)
    signs[0] = 0
    signs[np.arange(1, p, dtype=np.int64)**2 % p] = 1
    return signs


def conference_rows(q, rows):
    cols = np.arange(q+1)
    char = prime_character(q)
    a = char[(cols[None, :] - rows[:, None]) % q]
    a[:, 0] = 1
    a[rows == 0, :] = 1
    a[rows == 0, 0] = 0
    if q % 4 == 3:
        a[rows != 0, 0] = -1
    return a


def paley_parameters(n):
    if n % 4:
        return None
    if prime_power(n-1) == (n-1, 1):
        return "I", n-1
    q = n//2-1
    if q % 4 == 1 and prime_power(q) == (q, 1):
        return "II", q
    return None


def paley_rows(parameters, rows):
    kind, q = parameters
    rows = np.asarray(rows)
    eye = rows[:, None] % (q+1) == np.arange(q+1)
    conference = conference_rows(q, rows % (q+1))
    plus, minus = conference + eye, conference - eye
    if kind == "I":
        return plus
    high = (rows > q)[:, None]
    return np.hstack((np.where(high, minus, plus), np.where(high, -plus, minus)))


@cache
def raster_receipts():
    p = Path("results/small_exact_replay.json")
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def seed_descriptor(n):
    p = paley_parameters(n)
    if p is not None:
        return {"paley_seed": list(p)}
    if n == 2396:
        return {"matrix_seed": {"kind": "hanson", "source": "https://doi.org/10.5281/zenodo.24761030",
                                "matrix_sha256": "d095e0205c5ea7b456aae2dff14dd141178a16f5f4f252d6b3fca2537717372f"}}
    r = raster_receipts().get(str(n))
    if r is not None:
        return {"matrix_seed": {"kind": "math74", "source": r["source_url"],
                                "matrix_sha256": r["matrix_sha256"]}}
    return None


@lru_cache(maxsize=3)
def read_seed(n, kind, digest):
    if kind == "hanson" and n == 2396:
        raw = gzip.decompress(Path("data/sources/hanson/H_2396.txt.gz").read_bytes())
        if sha256(raw).hexdigest() != "5541488d9d8542767e99d419aa0bb9677a2fe9a1aa647604a506883570bc45b1":
            raise ValueError("the Hanson sign matrix differs from the verified source")
        chars = np.frombuffer(b"".join(raw.splitlines()), dtype=np.uint8).reshape(n,n)
        matrix = np.where(chars == ord("+"), 1, -1).astype(np.int8)
    elif kind == "math74":
        r = raster_receipts()[str(n)]
        path, url = fetch(n, Path("data/sources/math74"))
        if url != r["source_url"] or sha256(path.read_bytes()).hexdigest() != r["source_png_sha256"]:
            raise ValueError("the PNG differs from the prior integer verification")
        matrix,_ = read_math74_matrix(path,n)
    else:
        raise ValueError("unknown ordinary seed format")
    if sha256(matrix_packed(matrix)).hexdigest() != digest:
        raise ValueError("the sign matrix differs from the exact replay")
    return matrix


def seed_rows(n, info, rows):
    if "paley_seed" in info:
        return paley_rows(info["paley_seed"], rows)
    source = info["matrix_seed"]
    return read_seed(n,source["kind"],source["matrix_sha256"])[rows]


@cache
def weighing_mark(w):
    if w in (9, 25):
        # Encode a+b*i in F_p[i]. The nonsquare is -1 for p=3 and 2 for p=5.
        p, delta = (3, -1) if w == 9 else (5, 2)
        plus, neg = group_tables((p, p))
        char = np.full(w, -1, dtype=np.int8)
        char[0] = 0
        for x in range(1, w):
            a, b = x % p, x // p
            char[(a*a+delta*b*b) % p + p*((2*a*b) % p)] = 1
        mark = np.ones((w+1,w+1), dtype=np.int8)
        mark[0, 0] = 0
        mark[1:, 1:] = char[plus[neg]]
    else:
        mark = conference_rows(w, np.arange(w+1))
    eye = np.eye(w+1, dtype=np.int32)
    h = mark.astype(np.int32)
    if not np.array_equal(np.abs(h), 1-eye) or not np.array_equal(h@h.T, w*eye):
        raise ValueError(f"bad weighing mark of weight {w}")
    return mark


def find_mark(root, info, weight, attempts):
    mark = weighing_mark(weight)
    size = weight+1
    bits = 2**np.arange(size, dtype=np.int32)
    supports = (mark != 0).T @ bits
    patterns = (mark < 0).T @ bits
    rng = np.random.default_rng(root*256+weight)
    for attempt in range(attempts):
        rows = rng.choice(root, size, replace=False)
        row_signs = rng.choice((-1,1), size)
        selected_rows = seed_rows(root,info,rows) * row_signs[:, None]
        codes = (selected_rows < 0).T @ bits
        cols, col_signs = [], []
        for mask, pattern in zip(supports, patterns, strict=True):
            matched = (codes & mask)
            choices = np.flatnonzero((matched == pattern) | (matched == (pattern ^ mask)))
            if not len(choices):
                break
            j = int(choices[0])
            cols.append(j)
            col_signs.append(1 if matched[j] == pattern else -1)
        if len(cols) == size:
            if len(set(cols)) != size:
                raise ValueError("orthogonal conference columns matched one seed column twice")
            return {"rows": rows.tolist(), "columns": cols, "row_signs": row_signs.tolist(),
                    "column_signs": col_signs, "attempts_used": attempt+1}
    return None


@cache
def core_evidence(size):
    return checked_core(size)[1]


def verify(case):
    n, w, u, v, step = [case[key] for key in ("seed_order", "weight", "outer_core", "inner_core", "step")]
    mark = weighing_mark(w)
    expected = seed_descriptor(n)
    if expected is None or any(case.get(k) != v for k,v in expected.items()):
        raise ValueError("incorrect exact seed parameters or hash")
    if (u*v % MODULUS != 1 or (w*(v+1)-n) % MODULUS or step != (w+1)*(u*v-1)
            or n % MODULUS != case["residue"]):
        raise ValueError("marked progression failed its arithmetic")
    markings = case["mark"]
    rows, cols = markings["rows"], markings["columns"]
    if (len(set(rows)) != w+1 or len(set(cols)) != w+1
            or min(rows+cols) < 0 or max(rows+cols) >= n):
        raise ValueError("invalid mark positions")
    row_signs, col_signs = map(np.asarray, (markings["row_signs"], markings["column_signs"]))
    if not np.isin(row_signs, (-1,1)).all() or not np.isin(col_signs, (-1,1)).all():
        raise ValueError("invalid signs for the selected rows or columns")
    block = seed_rows(n, case, rows)[:, cols]*row_signs[:, None]*col_signs
    keep = mark != 0
    if not np.array_equal(block[keep], mark[keep]):
        raise ValueError("the claimed mark does not embed")
    return [core_evidence(u),core_evidence(v)]


def paley_seed_grams(kind, q):
    """Verify the character identities used by the two Paley Gram products."""
    expected_residue = 3 if kind == "I" else 1
    if kind not in ("I", "II") or q % 4 != expected_residue or prime_power(q) != (q, 1):
        raise ValueError("invalid prime-field Paley seed")
    chi = prime_character(q).astype(np.int32)
    if chi[0] or np.any(np.abs(chi[1:]) != 1) or chi.sum():
        raise ValueError("invalid quadratic character values")
    orientation = -1 if kind == "I" else 1
    if not np.array_equal(chi[-np.arange(q) % q], orientation * chi):
        raise ValueError("incorrect Paley conference symmetry")
    result = {}
    for side, shift in (("rows", 1), ("columns", -1)):
        # Multiplication by a nonzero field element reduces all nonzero
        # differences to one of these translates, with squared character 1.
        if chi @ chi != q-1 or chi @ np.roll(chi, shift) != -1:
            raise ValueError(f"the Paley character did not give the {side} Gram")
        result[side] = {"seed_paley_type": kind, "seed_field": q,
                        "seed_character_correlation": -1, "seed_gram_exact": True}
    return result


def verify_structured_gram(case, orders):
    """Check both Gram identities for a progression with a replayed exact seed."""
    h, w, u, v, step = [case[key] for key in ("seed_order", "weight", "outer_core", "inner_core", "step")]
    orders = sorted(set(orders))
    if not orders or step <= 0 or any(n <= h or (n-h) % step for n in orders):
        raise ValueError("requested orders are not in the marked progression")
    if verify(case) != case["cores"]:
        raise ValueError("the stored skew cores or seed mark did not replay")
    if "paley_seed" in case:
        exact = paley_seed_grams(*case["paley_seed"])
    elif h == 2396 and case.get("matrix_seed", {}).get("kind") == "hanson":
        # This seed is stored as signed text, outside the raster catalogue.
        matrix = read_seed(h, "hanson", case["matrix_seed"]["matrix_sha256"])
        exact = {}
        for side, data in (("rows", matrix), ("columns", matrix.T)):
            packed = np.packbits(data < 0, axis=1, bitorder="little")
            words = [int.from_bytes(row, "little") for row in packed]
            for i, x in enumerate(words):
                if any(2 * (x ^ words[j]).bit_count() != h for j in range(i)):
                    raise ValueError(f"Hanson seed failed on {side}")
            exact[side] = {"seed_pairs_checked": h*(h-1)//2}
    else:
        seed = raster_receipts().get(str(h), {})
        if (case.get("matrix_seed", {}).get("kind") != "math74"
                or seed.get("status") != "verified_exact" or seed.get("pairs_checked") != h*(h-1)//2
                or any(seed[f"{side}_gcd"] for side in ("rows", "columns"))):
            raise ValueError("the seed lacks a verified pair-by-pair Gram receipt")
        exact = {side: {"seed_pairs_checked": seed["pairs_checked"]} for side in ("rows", "columns")}
    mark = weighing_mark(w).astype(np.int32)
    p = u*v
    if p % MODULUS != 1:
        raise ValueError("the expansion cannot retain the mark and seed congruence")
    mark_identity = np.eye(len(mark), dtype=np.int32)
    result = {"method": "integer block Gram replay", "orders": orders, "seed_order": h}
    patch = lexicographic_patch(u, v).astype(np.int32) if p <= 513 else None
    if patch is not None:
        if np.any(patch.diagonal() != 1):
            raise ValueError("the sign patch does not retain the mark")
        identity = np.eye(p, dtype=np.int64)
    else:
        cores = (checked_core(u)[0], checked_core(v)[0])
    for side, weight, axis in (("rows", mark, 1), ("columns", mark.T, 0)):
        if not np.array_equal(weight @ weight.T, w * mark_identity):
            raise ValueError(f"the distinct marked {side} groups do not cancel")
        # The unchanged repeated entries contribute hJ inside a marked group.
        # Each marked cell replaces pJ with the Gram of its sign patch.
        details = {"mod512": True, **exact[side], "patch_line_sum": 1, "mark_gram_diagonal": w,
                   "within_group_gram_entries_checked": p*p}
        if patch is not None:
            block = patch if axis == 1 else patch.T
            if np.any((block.sum(axis=1) - p) % MODULUS):
                raise ValueError(f"the {side} block border failed")
            inside = h + w * (block @ block.T - p)
            if np.any((inside - h * identity) % MODULUS):
                raise ValueError(f"the {side} Gram failed inside a marked group")
        else:
            if any(np.any(core.sum(axis=axis)) for core in cores):
                raise ValueError(f"the {side} core sums do not give line sum one")
            # For both sides, the checked skew cores give the Gram
            # (v+1)I + (p-1)(I_u tensor J_v) - vJ. Check the two off-diagonal classes.
            if any((h + w*(entry - p)) % MODULUS for entry in (p-1-v, -v)):
                raise ValueError(f"the {side} Gram failed in an off-diagonal class")
            details["patch_gram_entry_classes"] = {"diagonal": p, "same_outer": p-1-v, "distinct_outer": -v}
        result[side] = details
    return result


def full_first_matrix(case):
    h, w, u, v = [case[key] for key in ("seed_order", "weight", "outer_core", "inner_core")]
    b = w+1
    p = u*v
    selected = case["mark"]
    rows, cols = selected["rows"], selected["columns"]
    rows = rows + [i for i in range(h) if i not in rows]
    cols = cols + [i for i in range(h) if i not in cols]
    seed = seed_rows(h, case, rows)[:, cols].copy()
    seed[:b] *= np.asarray(selected["row_signs"], dtype=np.int8)[:, None]
    seed[:, :b] *= np.asarray(selected["column_signs"], dtype=np.int8)
    counts = np.r_[np.full(b,p), np.ones(h-b,dtype=np.int32)]
    target = np.repeat(np.repeat(seed, counts, axis=0), counts, axis=1)
    patch = lexicographic_patch(u,v)
    mark = weighing_mark(w)
    for i,j in zip(*np.nonzero(mark), strict=True):
        target[i*p:(i+1)*p,j*p:(j+1)*p] = mark[i,j]*patch
    result = check_matrix(target)
    if not result["rows"]["mod512"] or not result["columns"]["mod512"]:
        raise ValueError("full expansion failed the two-sided Gram")
    return result


def proposals(targets):
    with Path("results/gap_report.csv").open(encoding="utf-8", newline="") as stream:
        bases = list(csv.DictReader(stream))
    gaps = defaultdict(set)
    roots = defaultdict(list)
    for row in bases:
        n,a = int(row["order"]),int(row["residue"])
        if row["status"] in ("unresolved", "witness_mod256") and (not targets or n in targets):
            gaps[a].add(n)
        if n <= 12000 and seed_descriptor(n):
            roots[a].append(n)
    skew = {x["b"]-1 for f in ("data/sources/yum/couplings.json", "results/skew_couplings.json")
            for x in json.loads(Path(f).read_text(encoding="utf-8")) if x["d"]==1}
    def has_core(x):
        return x in skew or x==27 or prime_power(x)==(x,1)
    options = []
    for a,missing in gaps.items():
        largest = max(missing)
        for w in WEIGHTS:
            v0 = (a*pow(w,-1,MODULUS)-1) % MODULUS
            u0 = pow(v0,-1,MODULUS)
            max_p = (largest-a)//(w+1)+1
            for v in range(v0,max_p//u0+1,MODULUS):
                if not has_core(v):
                    continue
                for u in range(u0,max_p//v+1,MODULUS):
                    if not has_core(u):
                        continue
                    step = (w+1)*(u*v-1)
                    for h in roots[a]:
                        covered = {n for n in missing if n>h and (n-h)%step==0}
                        if covered and h>=w+1:
                            options.append((a,w,h,u,v,step,covered))
    return options


def coverage_key(case):
    return tuple(case[k] for k in ("residue","weight","seed_order","outer_core","inner_core","step"))


def save(path, records):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(records, indent=2)+"\n", encoding="utf-8")
    temporary.replace(path)


def phase_options(residues, max_steps):
    if max_steps == 1:
        return [(w*(v+1)%MODULUS,w,513//v,v,(w+1)*512) for w in WEIGHTS
                for v in (3,19,27,171) if w*(v+1)%MODULUS in residues]
    offsets = {}
    ledger = json.loads(Path("results/mod512_research_ledger.json").read_text(encoding="utf-8"))
    for row in ledger["rows"]:
        if row.get("selected"):
            offsets[row["residue"]] = row["selected"]["T"]-row["residue"]
    verified = {x["b"]-1 for f in ("data/sources/yum/couplings.json","results/skew_couplings.json")
                for x in json.loads(Path(f).read_text(encoding="utf-8")) if x["d"]==1}
    def available(q):
        return q in (27,*verified) or (q<=1800 and prime_power(q)==(q,1))
    options = []
    for unit in range(1,max_steps+1):
        p=512*unit+1
        for u in range(3,isqrt(p)+1,8):
            v=p//u
            if p%u or not available(u) or not available(v):
                continue
            for left,right in ((u,v),(v,u)):
                for w in WEIGHTS:
                    a=w*(right+1)%MODULUS
                    step=(w+1)*(p-1)
                    if a in residues and step < offsets.get(a,0):
                        options.append((a,w,left,right,step))
    return sorted(options,key=lambda item:(item[-1],item[1],item[0]))


def cover_phases(records, path, residues, seed_limit, trials, max_steps):
    by_phase = {}
    for case in records:
        a,w,h,u,v,step = coverage_key(case)
        phase = (a,w,u,v,h % step)
        by_phase[phase] = min(h, by_phase.get(phase,h))
    for a,w,u,v,step in phase_options(residues,max_steps):
        completed = 0
        for start in range(a,a+step,512):
            phase = (a,w,u,v,start % step)
            last = by_phase.get(phase,seed_limit+1)
            for h in range(start,min(last,seed_limit+1),step):
                seed = seed_descriptor(h)
                if seed is None or h < w+1:
                    continue
                attempts = min(trials,100) if w>=11 and h<3000 else trials
                mark = find_mark(h,seed,w,attempts)
                if mark is None:
                    continue
                case={"residue":a,"weight":w,"mark_size":w+1,"seed_order":h,"step":step,
                      "outer_core":u,"inner_core":v,"mark":mark, **seed}
                case["cores"]=verify(case)
                records.append(case)
                save(path,records)
                by_phase[phase] = h
                print(f"phase {start}: seed {h}, residue {a}, weight {w}, increment {step}",flush=True)
                break
            if phase in by_phase:
                completed += 1
        print(f"residue {a}, weight {w}, increment {step}: {completed}/{step//512} verified phases",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=int, nargs="+")
    parser.add_argument("--max-cases", type=int, default=50)
    parser.add_argument("--trials", type=int, default=1000)
    parser.add_argument("--full", action="store_true", help="Verify the entire first matrix for each new mark")
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--cover-phases", type=int, nargs="+")
    parser.add_argument("--seed-limit", type=int, default=50000)
    parser.add_argument("--core-products", type=int, default=1)
    parser.add_argument("--output", type=Path, default=OUTFILE)
    args=parser.parse_args()
    records=json.loads(args.output.read_text(encoding="utf-8")) if args.output.exists() else []
    if args.replay:
        for case in records:
            if verify(case) != case["cores"]:
                raise ValueError("regular core hashes changed")
            if saved := case.get("structured_gram"):
                if verify_structured_gram(case, saved["orders"]) != saved:
                    raise ValueError("the recorded structured Gram checks changed")
            if args.full and "first_matrix" in case and full_first_matrix(case) != case["first_matrix"]:
                raise ValueError("full expansion hash changed")
        print("verified progressions:",len(records))
        return
    if args.cover_phases:
        cover_phases(records,args.output,set(args.cover_phases),args.seed_limit,args.trials,args.core_products)
        return
    known={coverage_key(case) for case in records}
    options=[o for o in proposals(args.targets) if o[:6] not in known]
    covered=set()
    for _ in range(args.max_cases):
        if not options:
            break
        index=max(range(len(options)),key=lambda i: (
            len(options[i][-1]-covered), -options[i][1], options[i][2]
        ))
        a,w,h,u,v,step,gaps=options.pop(index)
        if not gaps-covered:
            break
        seed=seed_descriptor(h)
        mark=find_mark(h,seed,w,args.trials)
        if mark is None:
            continue
        case={"residue":a,"weight":w,"mark_size":w+1,"seed_order":h,"step":step,
              "outer_core":u,"inner_core":v,"mark":mark, **seed}
        case["cores"]=verify(case)
        if args.full:
            case["first_matrix"]=full_first_matrix(case)
        records.append(case)
        covered.update(gaps)
        save(args.output,records)
        print(f"verified residue {a}, seed {h}, weight {w}, increment {step}: {sorted(gaps)}",flush=True)
    print("new covered gaps:",len(covered),flush=True)


if __name__=="__main__":
    main()
