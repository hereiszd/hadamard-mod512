"""Regenerate selected exact skew certificates from pinned Sage data and Spence's construction."""

import argparse
import ast
import json
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from urllib.request import urlopen

from replay_gs import cyclic_paf

COMMIT = "8c9249af83a5625d04deba682e7771ba2937b55c"
BASE = f"https://github.com/sagemath/sage/blob/{COMMIT}/src/sage/combinat/"
RAW = f"https://raw.githubusercontent.com/sagemath/sage/{COMMIT}/src/sage/combinat/"
DIFFERENCES = "designs/difference_family.py"
HADAMARD = "matrices/hadamard_matrix.py"


def load_source(relative, supplied):
    if supplied:
        return supplied.read_bytes()
    with urlopen(RAW + relative, timeout=20) as response:
        return response.read()


def read_tables(raw, function, names):
    tree = ast.parse(raw)
    definitions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == function]
    definition, = definitions
    values = {}
    for node in definition.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target, = node.targets
        if isinstance(target, ast.Name) and target.id in names:
            values[target.id] = ast.literal_eval(node.value)
    if set(values) != set(names):
        raise ValueError(f"the source for {function} lacks expected data tables")
    return values


def words_from_difference_tables(m, tables):
    bins = []
    subgroup = tables["H_db"][m]
    for representative in tables["cosets_gens"][m]:
        orbit = ({representative * x % m for x in subgroup}
                 if isinstance(representative, int) else {x % m for x in representative})
        bins.extend((orbit, {-x % m for x in orbit}))
    words = []
    for indices in tables["indices"][m]:
        block = set()
        for index in indices:
            block.update({0} if index == -1 else bins[index])
        words.append("".join("-" if x in block else "+" for x in range(m)))
    return words


def distinct_divisors(n):
    result = []
    for d in range(2, isqrt(n) + 1):
        if n % d:
            continue
        result.append(d)
        while not n % d:
            n //= d
    if n > 1:
        result.append(n)
    return result


def spence_words(q):
    if q % 8 != 5 or distinct_divisors(q) != [q]:
        raise ValueError("this implementation requires a prime q congruent to 5 modulo 8")
    nonsquare = next(k for k in range(2, q) if pow(k, (q - 1) // 2, q) == q - 1)

    def multiply(a, b):
        x, y = a
        r, s = b
        return ((x * r + nonsquare * y * s) % q, (x * s + y * r) % q)

    def power(a, e):
        b = (1, 0)
        while e:
            if e & 1:
                b = multiply(b, a)
            a = multiply(a, a)
            e //= 2
        return b

    factors = distinct_divisors(q*q - 1)
    primitive = next(a for a in product(range(q), repeat=2) if a != (0, 0)
                     and all(power(a, (q*q - 1) // d) != (1, 0) for d in factors))
    # Trace 2 includes the multiplicative identity and is Frobenius invariant.
    # Collapse the logarithms from order q^2-1 to 4(q+1).
    reduced_order = 4 * (q + 1)
    trace_logs = set()
    a = (1, 0)
    for i in range(q*q - 1):
        if a[0] == 1:
            trace_logs.add(i % reduced_order)
        a = multiply(a, primitive)
    if len(trace_logs) != q or {q*x % reduced_order for x in trace_logs} != trace_logs:
        raise ValueError("the trace logarithms did not give the expected fixed relative set")
    doubled = trace_logs | {(x + q + 1) % reduced_order for x in trace_logs}
    m = (q + 1) // 2
    offsets = [(-index * pow(m, -1, 8)) % 8 for index in range(4)]
    blocks = [{((x + offsets[j] * m) // 8) % m for x in doubled if x % 8 == j}
              for j in range(4)]
    words = ["".join("+" if x in group else "-" for x in range(m)) for group in blocks]
    switch = str.maketrans("+-", "-+")
    return [words[1].translate(switch), words[0], words[2], words[3]], nonsquare, primitive


def save(directory, n, words, source, raw, **method):
    m = n // 4
    if len(words) != 4 or any(len(word) != m or set(word) - {"-", "+"} for word in words):
        raise ValueError(f"invalid word dimensions at order {n}")
    if words[0][0] != "+" or any(words[0][i] == words[0][-i] for i in range(1, m)):
        raise ValueError(f"the leading word was not skew at order {n}")
    data = [[1 if c == "+" else -1 for c in word] for word in words]
    if cyclic_paf(data) != [n] + [0] * (m - 1):
        raise ValueError(f"off-peak correlations did not cancel at order {n}")
    item = {"order": n, "group_moduli": [m], "sequences": words,
            "source": BASE + source, "pinned_source_sha256": sha256(raw).hexdigest(), **method}
    (directory / f"sage_{n}.json").write_text(json.dumps(item, indent=2) + "\n", encoding="utf-8")
    print(n, item["method"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--difference-source", type=Path)
    parser.add_argument("--hadamard-source", type=Path)
    parser.add_argument("--output", type=Path, default=Path("data/sources/skew"))
    args = parser.parse_args()
    difference_data = load_source(DIFFERENCES, args.difference_source)
    hadamard_data = load_source(HADAMARD, args.hadamard_source)
    tables = read_tables(difference_data, "skew_supplementary_difference_set", ("indices", "cosets_gens", "H_db"))
    small = read_tables(hadamard_data, "GS_skew_hadamard_smallcases", ("db",))["db"]
    args.output.mkdir(parents=True, exist_ok=True)
    for n in (268, 292, 372, 388, 412, 452, 484):
        words = words_from_difference_tables(n // 4, tables)
        save(args.output, n, words, DIFFERENCES + "#L2493", difference_data, method="skew SDS")
    save(args.output, 276, small[276], HADAMARD + "#L3297", hadamard_data, method="published Goethals-Seidel words")
    for n in (220, 300):
        q = n // 2 - 1
        words, delta, primitive = spence_words(q)
        save(args.output, n, words, HADAMARD + "#L3086", hadamard_data, method="Spence",
             q=q, quadratic_nonsquare=delta, primitive_element=primitive)


if __name__ == "__main__":
    main()
