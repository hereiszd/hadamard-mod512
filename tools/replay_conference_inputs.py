"""Rebuild symmetric conference data and check the resulting width-two couplings."""

import argparse
import ast
import base64
import json
import re
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from reduction import check_coupling

DATA = Path("data/sources/conference")
SAGE_ID = "8c9249af83a5625d04deba682e7771ba2937b55c"
GRAPHS = "src/sage/graphs/generators/smallgraphs.py"
PROPUS = "https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/symmetric/940/certificate.json"


def import_graph(path):
    if path:
        raw = path.read_bytes()
    else:
        with urlopen(f"https://raw.githubusercontent.com/sagemath/sage/{SAGE_ID}/{GRAPHS}", timeout=20) as response:
            raw = response.read()
    graph, = [node for node in ast.parse(raw).body if isinstance(node, ast.FunctionDef) and node.name == "GritsenkoGraph"]
    values = {}
    for statement in graph.body:
        if isinstance(statement, ast.Assign) and len(statement.targets) == 1:
            target, = statement.targets
            if isinstance(target, ast.Name) and target.id in ("p", "q", "edges"):
                values[target.id] = ast.literal_eval(statement.value)
        if isinstance(statement, ast.AugAssign) and isinstance(statement.target, ast.Name):
            name = statement.target.id
            if name in ("p", "q") and isinstance(statement.op, ast.Add):
                values[name] += ast.literal_eval(statement.value)
    item = {
        "order": 66, "edge_representatives": values["edges"], "generators": [values["p"], values["q"]],
        "source": f"https://github.com/sagemath/sage/blob/{SAGE_ID}/{GRAPHS}#L3418",
        "source_sha256": sha256(raw).hexdigest(), "paper": "https://arxiv.org/abs/2102.05432",
    }
    DATA.mkdir(parents=True, exist_ok=True)
    (DATA / "gritsenko_66.json").write_text(json.dumps(item, indent=2) + "\n", encoding="utf-8")


def bordered(core):
    n = len(core)
    c = np.ones((n+1, n+1), dtype=np.int32)
    c[0, 0] = 0
    c[1:, 1:] = core
    return c


def from_graph(item):
    n = item["order"] - 1
    permutations = []
    for name in item["generators"]:
        perm = list(range(n))
        for cycle in re.findall(r"\(([^()]*)\)", name):
            points = [int(x) for x in cycle.split(",")]
            for a, b in zip(points, points[1:] + points[:1], strict=True):
                perm[a] = b
        if sorted(perm) != list(range(n)):
            raise ValueError("invalid graph automorphism generator")
        permutations.append(perm)
    edges = {tuple(sorted(edge)) for edge in item["edge_representatives"]}
    todo = list(edges)
    while todo:
        x, y = todo.pop()
        for perm in permutations:
            moved = tuple(sorted((perm[x], perm[y])))
            if moved not in edges:
                edges.add(moved)
                todo.append(moved)
    adjacency = np.zeros((n, n), dtype=np.int32)
    for x, y in edges:
        adjacency[x, y] = adjacency[y, x] = 1
    if np.any(np.diag(adjacency)) or not np.all(adjacency.sum(axis=1) == 32):
        raise ValueError("the 65-point graph has the wrong degree")
    if not np.array_equal(adjacency @ adjacency, 16 * np.eye(n, dtype=np.int32) - adjacency + 16):
        raise ValueError("the strongly regular graph identity failed")
    return bordered(1 - np.eye(n, dtype=np.int32) - 2 * adjacency)


def from_verma(item):
    masks = np.asarray(item["masks"], dtype=np.int32)
    signs = 1 - 2 * ((masks[..., None] >> np.arange(7)) & 1)
    idx = np.arange(12)
    signs[idx, idx, 0] = 0
    positions = np.arange(7)
    differences = (positions[None, :] - positions[:, None]) % 7
    core = signs[:, :, differences].transpose(0, 2, 1, 3).reshape(84, 84)
    c = np.ones((86, 86), dtype=np.int32)
    c[:2, :2] = [[0, 1], [1, 0]]
    c[1, 2:] = c[2:, 1] = np.repeat(item["border"], 7)
    c[2:, 2:] = core
    return c


def from_propus(item):
    core = item["core"]
    n = core["order"]
    count = n*(n-1)//2
    bits = np.unpackbits(np.frombuffer(base64.b64decode(core["upper"], validate=True), dtype=np.uint8))
    if len(bits) != 8*((count+7)//8) or np.any(bits[count:]):
        raise ValueError("incorrect packed triangular data")
    q = np.zeros((n,n), dtype=np.int8)
    q[np.triu_indices(n, 1)] = 2 * bits[:count].astype(np.int8) - 1
    q += q.T
    if sha256(q.tobytes()).hexdigest() != core["sha256"]:
        raise ValueError("the conference core SHA-256 differs from the source")
    return bordered(q)


def replay():
    entries = [
        ("gritsenko_66.json", from_graph, None),
        ("verma_86.json", from_verma, None),
        ("propus_940.json", from_propus, PROPUS),
    ]
    records = []
    for name, build, url in entries:
        path = DATA / name
        raw = path.read_bytes()
        item = json.loads(raw)
        c = build(item)
        b = len(c)
        eye = np.eye(b, dtype=np.int32)
        if (not np.array_equal(c, c.T) or not np.array_equal(np.abs(c), 1 - eye)
                or not np.array_equal(c @ c, (b - 1) * eye)):
            raise ValueError(f"failed symmetric conference identity at order {b}")
        p = np.kron(c, np.array([[0, 1], [-1, 0]], dtype=np.int32))
        check_coupling({"b": b, "d": 2, "P": p})
        records.append({
            "b": b, "d": 2, "explicit_coupling_checked": True, "source": url or item["source"],
            "certificate": path.as_posix(), "certificate_sha256": sha256(raw).hexdigest(),
            "conference_sha256": sha256(c.astype(np.int8).tobytes()).hexdigest(),
        })
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--import-gritsenko", action="store_true")
    parser.add_argument("--sage-source", type=Path)
    parser.add_argument("--output", type=Path, default=Path("results/conference_couplings.json"))
    args = parser.parse_args()
    if args.import_gritsenko:
        import_graph(args.sage_source)
    report = replay()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("verified width-two couplings:", [item["b"] for item in report])


if __name__ == "__main__":
    main()
