"""Recheck both integer Grams of Harshit Verma's nine CC BY 4.0 sign matrices."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np

COMMIT = "6833f0566df5f98cd3a42c72cd2615e1fc66420c"
BASE = f"https://raw.githubusercontent.com/harshit5674/hadamard-nine-orders/{COMMIT}"
RECEIPT = Path("results/verma_nine_exact_20261213.json")
# SHA-256 of the ASCII text with LF, transcribed from the author's v1.0 manifest.
HASHES = {
    3004: "b908185f5f19934b65ffc477010e02ee62dfd2bd1a49d08f35c204884061c804",
    4124: "633766612f2fbae63dd732b1d152623f1cf071ba4a337bcf0fa3d3ebd1bd0666",
    4892: "cb2da80b8b0d88e8b29ab3c047776aa06ec0c547cdf447952f8cb4fc5080aa8e",
    5132: "af89b9a8cbdfceb11cba6386245ca518dc8e16fa231c06f04cb806d2ce2a9c38",
    5892: "3af4d50070b3f627363e70fbf080da15a17401cff9115adfdf4030a3b44b5321",
    6172: "be31b5e4391c83228c6e0c9e44ac118ebb9053052dbe008c0ba4c208f9dce60f",
    7132: "40aafbb012bfe7f0dca392a87713302a42f388b4952d9e7c8e64f5a07eb4a579",
    7180: "d11325dd2630b9ee699206f6b907477877693c5cb9563bcadf36594b26a4ecd0",
    8860: "17097ef1bdea14aedaaf323929bdb64c721d0f23f0ee6470247039180b8e655d",
}


def check(packed, n):
    words = [int.from_bytes(row, "little") for row in packed]
    pairs = 0
    for i, x in enumerate(words):
        for y in words[:i]:
            if 2 * (x ^ y).bit_count() != n:
                raise ValueError((n, i, "nonzero inner product"))
        pairs += i
    if pairs != n * (n - 1) // 2:
        raise ValueError("pair count")
    return dict(pairs_checked=pairs, diagonal=n, max_abs_off_diagonal=0,
                bad_pairs_mod512=0, mod512=True)


def verify(n):
    url = f"{BASE}/matrices/H{n}.txt.gz"
    for attempt in range(3):
        try:
            with urlopen(url, timeout=60) as remote, gzip.GzipFile(fileobj=remote) as stream:
                raw = stream.read(n * (n + 1) + 1)
            if sha256(raw).hexdigest() != HASHES[n]:
                raise ValueError(f"uncompressed SHA-256 mismatch at {n}")
            break
        except (OSError, EOFError):
            if attempt == 2:
                raise
    data = np.frombuffer(raw, np.uint8).reshape(n, n + 1)
    signs = data[:, :n]
    if not np.all(data[:, n] == 10) or not np.all((signs == 43) | (signs == 45)):
        raise ValueError(f"invalid ASCII matrix at {n}")
    # Every vector contains n signs, hence its squared norm is n.
    bits = signs == 45
    rows = np.packbits(bits, axis=1, bitorder="little")
    columns = np.packbits(bits.T, axis=1, bitorder="little")
    result = dict(order=n, status="verified_exact",
                  source=f"{RECEIPT.as_posix()} (order {n})",
                  construction="Harshit Verma, Hadamard Matrices for Nine Open Orders v1.0",
                  doi="10.5281/zenodo.25129031", license="CC BY 4.0", source_url=url,
                  ascii_sha256=HASHES[n], matrix_sha256=sha256(rows.tobytes()).hexdigest(),
                  rows=check(rows, n), columns=check(columns, n), rows_gcd=0, columns_gcd=0)
    print(n, "both Grams passed", flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        results = {str(item["order"]): item for item in pool.map(verify, HASHES)}
    if args.write:
        RECEIPT.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    elif results != json.loads(RECEIPT.read_bytes()):
        raise ValueError("published results differ")
    print({side: sum(r[side]["pairs_checked"] for r in results.values()) for side in ("rows", "columns")})


if __name__ == "__main__":
    main()
