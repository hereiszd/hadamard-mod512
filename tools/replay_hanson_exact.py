"""Replay Robert John Hanson's two v1 matrices and check the orbit counts."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from build_controls import gos_array
from replay_verma_nine import check

RECEIPT = Path("results/hanson_exact_20261214.json")
COMMITS = {
    3884: "40fcf0d04ca81f36e0f8ec1744e17beb1ecb1a84",
    3004: "e5cec39b22ca667086918e14f1f07a66ac236ea3",
}
PACKED = {
    3884: "89dde8f767dac8064335d1efc86f01985cf3ef530a2c44e8dd5144978619275c",
    3004: "0fe0f929537d8dcc8047821595f103bbcbc0d2178fe6d7f8e94ea11d453d2e1d",
}


def fetch(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=60) as response:
                return response.read()
        except OSError:
            if attempt == 2:
                raise


def orbit_count(*generators):
    unseen = set(range(len(generators[0])))
    count = 0
    while unseen:
        count += 1
        stack = [unseen.pop()]
        while stack:
            point = stack.pop()
            for g in generators:
                target = int(g[point])
                if target in unseen:
                    unseen.remove(target)
                    stack.append(target)
    return count


def reconstruct(n, cert, signs):
    dims = (2, 5, 97) if n == 3884 else (2, 3, 5, 5, 5)
    if cert["n"] != n or tuple(cert["dims"]) != dims:
        raise ValueError("group")
    points = np.indices(dims, dtype=np.int32).reshape(len(dims), -1)
    cosets = points[0]
    if not np.array_equal(cosets, cert["coset_ids"]):
        raise ValueError("cosets")
    words = np.array(cert["sequences"])
    if not np.isin(words, [-1, 1]).all() or words.tolist() != [cert[k] for k in "XYZW"]:
        raise ValueError("sequences")
    words = words.astype(np.int8)

    def index(*coords):
        return np.ravel_multi_index(coords, dims, mode="wrap")

    inverse = index(*(-points))
    if n == 3884:
        a, b, c = points
        moves = [index(a + 1, 2*b, 43*c)] * 4
        factors = [-1, 1, 1, 1]
        linear = index(a, 2*b, 43*c)
    else:
        a, b, c, d, e = points
        u, v = 3*d + 2*e, 4*d + 4*e
        linear = index(a, 2*b, c, u, v)
        moves = [linear, index(a + 1, b, 4*c, u, v)] + [index(a + 1, 2*b, c, u, v)] * 2
        factors = [1] * 4
    counts = []
    for word, move, factor in zip(words, moves, factors):
        if not np.array_equal(word[move], factor * word):
            raise ValueError("orbit sign")
        counts.append(orbit_count(move))
    # Translation and a global sign disappear in the autocorrelation.
    # At 3004 the Y linear part is -linear**7, since M**6 = -I.
    lags = orbit_count(linear, inverse) - 1
    diff = index(*(points[:, None, :] - points[:, :, None]))
    core = gos_array(words * np.array([[1], [-1], [-1], [-1]], dtype=np.int8), diff, inverse)
    fibres = (2*np.arange(4)[:, None] + cosets).ravel()
    corner, top, left = (np.array(cert[key]) for key in "KEF")
    full = np.block([[corner, top[:, fibres]], [left[fibres], core]])
    if not np.array_equal(full, 44 - signs.astype(np.int16)):
        raise ValueError(f"matrix and certificate differ at {n}")
    sums = words.reshape(4, 2, -1).sum(axis=2)
    if (sums[:, 0] - sums[:, 1]).tolist() != [2, 0, 0, 0] or sum(words.sum(axis=1)**2) != n:
        raise ValueError("C2 projection")
    return dict(group=list(dims), fibre_sums=sums.tolist(), border=4, index=2, signs_by_sequence=counts,
                orbit_signs=sum(counts), nonzero_lag_orbits=lags, matches_ascii=True)


def verify(n, commit):
    base = f"https://raw.githubusercontent.com/roberthansonco/hadamard-{n}/{commit}"
    manifest = fetch(f"{base}/SHA256SUMS.txt")
    hashes = {name: digest for digest, name in
              (line.split(maxsplit=1) for line in manifest.decode().splitlines() if line)}
    name = f"H_{n}.txt"
    solution = f"VERIFIED_{n}_SOLUTION.json"
    compressed = fetch(f"{base}/{name}.gz")
    raw = gzip.decompress(compressed)
    data = fetch(f"{base}/{solution}")
    for key, blob in ((name, raw), (name + ".gz", compressed), (solution, data)):
        if sha256(blob).hexdigest() != hashes[key]:
            raise ValueError(key)
    matrix = np.frombuffer(raw, np.uint8).reshape(n, n + 1)
    signs = matrix[:, :n]
    if not np.all(matrix[:, n] == 10) or not np.isin(signs, [43, 45]).all():
        raise ValueError("invalid ASCII matrix")
    structure = reconstruct(n, json.loads(data), signs)
    bits = signs == 45
    rows = np.packbits(bits, axis=1, bitorder="little")
    columns = np.packbits(bits.T, axis=1, bitorder="little")
    digest = sha256(rows.tobytes()).hexdigest()
    if digest != PACKED[n]:
        raise ValueError("packed rows")
    return dict(order=n, status="verified_exact", source=f"{RECEIPT.as_posix()} (order {n})",
                construction="Robert John Hanson, bordered Goethals-Seidel v1",
                doi="10.5281/zenodo.25160673", license="CC BY 4.0", commit=commit,
                source_url=f"{base}/{name}.gz", solution_url=f"{base}/{solution}",
                manifest_sha256=sha256(manifest).hexdigest(), gzip_sha256=hashes[name + ".gz"],
                ascii_sha256=hashes[name], solution_sha256=hashes[solution],
                structure=structure, matrix_sha256=digest,
                columns_sha256=sha256(columns.tobytes()).hexdigest(),
                rows=check(rows, n), columns=check(columns, n), rows_gcd=0, columns_gcd=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    results = {}
    args = parser.parse_args()
    for order, revision in COMMITS.items():
        item = verify(order, revision)
        results[str(order)] = item
        print(order, item["structure"], item["rows"], item["columns"], flush=True)
    output = json.dumps(results, indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(output, encoding="utf-8", newline="\n")
    elif results != json.loads(RECEIPT.read_bytes()):
        raise ValueError("published results differ")
