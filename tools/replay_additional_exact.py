"""Check compact ordinary Hadamard certificates from the GSI archive."""

import argparse
import base64
import json
import re
from hashlib import sha256
from math import prod
from pathlib import Path

import numpy as np

from reduction import MIYAMOTO_URL, YAMADA_URL, prime_power
from replay_classical_gs import group_paf
from replay_marked_progressions import prime_character


URL = "https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/"


def words(text, alphabet="+-"):
    if len(text) != 4 or len({len(w) for w in text}) != 1 or not text[0]:
        raise ValueError("expected four nonempty words of the same length")
    if any(set(w) - set(alphabet) for w in text):
        raise ValueError("unexpected sequence symbol")
    signs = {"+": 1, "-": -1, "0": 0}
    return np.asarray([[signs[c] for c in w] for w in text], dtype=np.int8)


def group_sizes(tag, default):
    if tag is None:
        return [default]
    if not re.fullmatch(r"Z_?\d+(?:\s*x\s*Z_?\d+)*", tag):
        raise ValueError(f"unrecognized group {tag}")
    group = [int(n) for n in re.findall(r"\d+", tag)]
    if prod(group) != default:
        raise ValueError(f"group order in {tag} does not match the sequences")
    return group


def developed(item):
    w = words(item["sequences"])
    length = w.shape[1]
    group = group_sizes(item.get("group"), length)
    p = group_paf(w, group)
    if item["order"] != 4*length or p[0] != 4*length or any(p[1:]):
        raise ValueError("integer Goethals-Seidel correlation failed")
    return {"sequence_group": group, "nonzero_shifts_checked": length-1}


def cyclic_array(w):
    x = np.arange(len(w))
    return w[(x[None, :] - x[:, None]) % len(w)].astype(np.int32)


def t_matrices(text):
    t = words(text, "+-0").astype(np.int64)
    size = t.shape[1]
    if not np.all(np.count_nonzero(t, axis=0) == 1):
        raise ValueError("T-matrix supports must partition the group")
    if any(np.sum(t * np.roll(t, shift, axis=1)) for shift in range(1, size)):
        raise ValueError("the T-matrix autocorrelation does not vanish")
    return size


def williamson_inputs(item):
    kind = item["construction"]
    if kind == "cooper-wallis":
        w = words(item["williamson"])
        return [cyclic_array(x) for x in w]
    if kind == "cooper-wallis-near-williamson":
        w = words(item["near_williamson"])
        matrices = [cyclic_array(x) for x in w]
        matrices[0] = matrices[0][:, ::-1]
        return matrices
    w = words(item["bordered_williamson"])
    m = w.shape[1]
    group = group_sizes(item["bordered_williamson_group"], m)
    if len(group) != 1:
        raise ValueError("bordered Williamson replay uses a cyclic input")
    sums = w.sum(axis=1)
    support = np.flatnonzero(sums)
    if len(support) != 1 or abs(int(sums[support[0]])) != 2:
        raise ValueError("the bordered Williamson row sums are invalid")
    j = support[0]
    s = int(sums[j])//2
    out = []
    for i in range(4):
        b = np.ones((m+1,m+1), dtype=np.int32)
        c = -1 if i == j else 1
        b[0, 1:] = c*s
        b[1:, 0] = c
        b[1:, 1:] = cyclic_array(w[i])
        if i == 0:
            b[1:, 1:] = b[1:, 1:][:, ::-1]
        out.append(b)
    return out


def cooper_wallis(item):
    t = t_matrices(item["t_matrices"])
    inputs = williamson_inputs(item)
    w = len(inputs[0])
    if not all(np.array_equal(a @ b.T, b @ a.T)
               for i, a in enumerate(inputs) for b in inputs[i+1:]):
        raise ValueError("Williamson-type amicability failed")
    if not np.array_equal(sum(a @ a.T for a in inputs), 4*w*np.eye(w, dtype=np.int32)):
        raise ValueError("the Williamson-type integer Gram failed")
    if item["t"] != t or item["w"] != w or item["order"] != 4*t*w:
        raise ValueError("inconsistent Cooper-Wallis dimensions")
    return {"t": t, "w": w, "theorem": "https://arxiv.org/html/2610.27175v2#S2"}


def skew_seed(item):
    n = item["order"]
    if item["construction"] == "skew-doubling":
        if n != 2*skew_seed(item["S"]):
            raise ValueError("skew doubling size mismatch")
        return n
    if item["construction"] not in ("goethals-seidel", "goethals-seidel-group"):
        raise ValueError("unsupported skew seed certificate")
    if "sequences" in item:
        rows = words(item["sequences"])
        m = rows.shape[1]
        group = item.get("group")
        if not isinstance(group, list):
            group = group_sizes(group, m)
        if prod(group) != m or n != 4*m or group_paf(rows,group) != [n]+[0]*(m-1):
            raise ValueError("the skew autocorrelation failed")
        first = rows[0]
        points = np.indices(group, dtype=np.int64).reshape(len(group), -1)
        inverse = np.ravel_multi_index(-points % np.asarray(group)[:, None],group)
    else:
        m, order, generator = item["v"], item["subgroup_order"], item["multiplier"]
        if item["order"] != 4*m or group_sizes(item.get("group"), m) != [m]:
            raise ValueError("unexpected skew difference-family group")
        multipliers = {pow(generator, k, m) for k in range(order)}
        if len(multipliers) != order or pow(generator, order, m) != 1:
            raise ValueError("incorrect multiplicative subgroup")
        rows = np.ones((4, m), dtype=np.int8)
        for row, representatives in zip(rows, item["blocks"], strict=True):
            row[list({a*b % m for a in multipliers for b in representatives})] = -1
        if rows.sum(axis=1).tolist() != item["rowsums"]:
            raise ValueError("incorrect skew difference-family row sums")
        p = group_paf(rows, [m])
        if p[0] != 4*m or any(p[1:]):
            raise ValueError("the skew difference-family autocorrelation failed")
        first = rows[0]
        inverse = -np.arange(m) % m
    if first[0] != 1 or np.any(first[1:] + first[inverse[1:]]):
        raise ValueError("the first GS word is not skew")
    return n


def wt_inputs(item, w):
    if "nw" in item:
        first, *rest = [cyclic_array(x) for x in words(item["nw"])]
        x = [first[:, ::-1], *rest]
    else:
        x = []
        n = w*(w+1)//2
        for column in item["wt"]:
            bits = np.unpackbits(np.frombuffer(base64.b64decode(column,validate=True),dtype=np.uint8))
            if len(bits) != 8*((n+7)//8) or np.any(bits[n:]):
                raise ValueError("packed Williamson data have the wrong length")
            a = np.zeros((w,w),dtype=np.int32)
            a[np.triu_indices(w)] = 2*bits[:n].astype(np.int32)-1
            x.append(a+np.triu(a,1).T)
    if len(x)!=4 or any(h.shape!=(w,w) or not np.array_equal(h,h.T) for h in x):
        raise ValueError("Williamson-type inputs are not four symmetric matrices")
    # Every product and partial sum is an integer with magnitude at most 4*w.
    # Double precision permits the same exact comparisons, using BLAS.
    x=[a.astype(np.float64) for a in x]
    if any(not np.array_equal(a@b,b@a) for i,a in enumerate(x) for b in x[i+1:]):
        raise ValueError("Williamson-type inputs do not commute")
    if not np.array_equal(sum(a@a for a in x),4*w*np.eye(w)):
        raise ValueError("Williamson-type squared norms are incorrect")


def negacyclic_inputs(item,m):
    a,b,_,_ = words(item["ng"]*2).astype(np.int64)
    if len(a)!=m:
        raise ValueError("wrong negaperiodic pair size")
    for u in range(1,m):
        norm=sum(x[:-u]@x[u:]-x[-u:]@x[:u] for x in (a,b))
        if norm:
            raise ValueError("the negaperiodic pair does not cancel")
    coords=np.arange(m)
    difference=coords[None,:]-coords[:,None]
    reflection=(-coords)%m
    signs=np.where(coords==0,1,-1)
    for x in (a,b):
        matrix=np.where(difference>=0,1,-1)*x[difference % m]
        reversed_matrix=matrix[np.ix_(reflection,reflection)]*signs[:,None]*signs
        if not np.array_equal(reversed_matrix,matrix.T):
            raise ValueError("the signed negacyclic reversal does not transpose the input")


def miyamoto_blocks(item):
    """Check the commutative block algebra instead of the final dense Gram."""
    q,g = item["q"],item["g"]
    t=t_matrices(item["T"])
    if q%4!=1 or prime_power(q)!=(q,1) or item["order"]!=4*q*t or item["t"]!=t:
        raise ValueError("invalid Miyamoto block parameters")
    m=(q-1)//2
    square=np.array([pow(g,2*j,q) for j in range(m)],dtype=np.int64)
    nonsquare=g*square % q
    if len(set(square)|set(nonsquare))!=q-1 or pow(g,q-1,q)!=1:
        raise ValueError("the designated generator is not primitive")
    chi=prime_character(q)
    x=np.arange(m)
    shift=(x[None,:]-x[:,None]) % m
    for left,right,sign,row_sum in ((square,square,-1,1),(square,nonsquare,1,0),
                                    (nonsquare,nonsquare,1,1)):
        a=sign*chi[(right[None,:]-left[:,None])%q]
        if int(a[0].sum())!=row_sum or not np.array_equal(a,a[0][shift]):
            raise ValueError("the conference blocks are not circulant with the required row sums")
    if "ng" in item:
        negacyclic_inputs(item,m)
        source="negaperiodic Golay pair"
    else:
        wt_inputs(item,m//2)
        source="symmetric commuting Williamson-type inputs"
    return {"seed_order":4*q,"field":q,"t":t,"seed_input":source,
            "theorem":URL+"hadamard/MIYAMOTO_BLOCKS.md"}


def exact_proof(item):
    kind = item["construction"]
    if kind == "paley-blocks":
        return developed(item)
    if kind == "miyamoto-blocks":
        return miyamoto_blocks(item)
    if kind in ("cooper-wallis", "cooper-wallis-near-williamson", "cooper-wallis-bordered"):
        return cooper_wallis(item)
    if kind == "miyamoto":
        q = item["q"]
        seed = item["K"]
        if q % 4 != 1 or not prime_power(q) or seed["order"] != q-1 or item["order"] != 4*q:
            raise ValueError("Miyamoto failed the prime-power or seed hypothesis")
        return {"theorem": MIYAMOTO_URL, "field": q, "seed": exact_proof(seed)}
    if kind == "yamada":
        q = item["q"]
        seed = skew_seed(item["Q"])
        if q % 8 != 5 or not prime_power(q) or seed != (q+3)//2 or item["order"] != 4*(q+2):
            raise ValueError("Yamada failed the prime-power or skew hypothesis")
        return {"theorem": YAMADA_URL, "field": q, "skew_seed_order": seed}
    raise ValueError(f"unsupported certificate construction {kind}")


def replay(path, output):
    raw = path.read_bytes()
    item = json.loads(raw)
    n = item["order"]
    stage = exact_proof(item)
    t_input = item.get("T",item.get("t_matrices"))
    if t_input is not None:
        stage["t_matrix_order"] = t_matrices(t_input)
    if item["construction"].startswith("cooper-wallis"):
        stage["williamson_type_order"] = item["w"]
    if item["construction"]=="miyamoto-blocks" and ("nw" in item or "wt" in item):
        stage["williamson_type_order"] = (item["q"]-1)//4
    return {
        "order": n, "status": "verified_exact", "source": f"{output.as_posix()} (order {n})",
        "construction": item["construction"], "rows_gcd": 0, "columns_gcd": 0,
        "certificate_source": URL + f"hadamard/{n}/certificate.json",
        "certificate_sha256": sha256(raw).hexdigest(), **stage,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("data/sources/gsi"))
    parser.add_argument("--output", type=Path, default=Path("results/gsi_exact_replay.json"))
    args = parser.parse_args()
    records, failures = {}, {}
    for path in sorted(args.source.glob("*.json")):
        try:
            report = replay(path, args.output)
            records[report["order"]] = report
        except (ValueError, KeyError, TypeError) as error:
            failures[path.name] = str(error)
    if not records:
        raise ValueError("no compact certificates passed")
    args.output.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    ingredients = {"t_matrices": {}, "skew": {}}
    for path in sorted((args.source/"t-matrices").glob("T*.txt")):
        try:
            raw = path.read_bytes()
            t = t_matrices(raw.decode("ascii").splitlines())
            if path.stem != f"T{t}":
                raise ValueError("mismatched T-matrix length")
            ingredients["t_matrices"][t] = {
                "source": URL+f"t-matrices/{path.name}", "sha256":sha256(raw).hexdigest(),
            }
        except ValueError as error:
            failures[path.as_posix()] = str(error)
    for path in sorted((args.source/"skew").glob("*.json")):
        try:
            raw = path.read_bytes()
            n = skew_seed(json.loads(raw))
            if path.stem != str(n):
                raise ValueError("mismatched skew order")
            ingredients["skew"][n] = {
                "source": URL+f"skew/{n}/certificate.json", "sha256":sha256(raw).hexdigest(),
            }
        except (ValueError, KeyError, TypeError) as error:
            failures[path.as_posix()] = str(error)
    ingredients_file = args.output.with_name("gsi_ingredients_replay.json")
    ingredients_file.write_text(json.dumps(ingredients, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"verified": len(records), "t_matrices":len(ingredients["t_matrices"]),
                      "skew":len(ingredients["skew"]), "failed": failures}), flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
