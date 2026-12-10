"""Replay Yair Lavi's 6876-order Hadamard matrix (CC BY 4.0)."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from build_controls import check_matrix

ORDER = 6876
REVISION = "7af833ec1cea455833e73c657e8ae567ffd82167"
SOURCE = f"https://raw.githubusercontent.com/yairlv/hadamard-6876/{REVISION}/H6876.txt.gz"
ARCHIVE_SHA256 = "a92c1afd969414551af6941048e630f2457dd0e8ae9d6b78726725b71db22d29"
TEXT_SHA256 = "a9f67047a301ba31ee78ad3d420bdf3a8e23a536dc9914403a182d30119d9708"
RECEIPT = Path("results/lavi_6876_exact_20261210.json")


def verify(archive):
    if sha256(archive).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("the compressed source digest differs")
    text = gzip.decompress(archive)
    if sha256(text).hexdigest() != TEXT_SHA256:
        raise ValueError("the source text digest differs")
    lines = text.splitlines()
    if len(lines) != ORDER or any(len(line) != ORDER or line.strip(b"+-") for line in lines):
        raise ValueError("invalid sign matrix")
    signs = np.frombuffer(b"".join(lines), dtype=np.uint8).reshape(ORDER, ORDER)
    matrix = 1 - 2 * (signs == ord("-")).astype(np.int8)
    report = check_matrix(matrix)
    if any(report[side]["max_abs_off_diagonal"] for side in ("rows", "columns")):
        raise ValueError("integer orthogonality failed")
    return {str(ORDER): {
        "order": ORDER, "status": "verified_exact", "source": RECEIPT.as_posix(),
        "construction": "Lavi width-nine Golay lift", "source_url": SOURCE,
        "publication": "https://doi.org/10.5281/zenodo.24990858",
        "author": "Yair Lavi", "license": "CC BY 4.0",
        "archive_sha256": ARCHIVE_SHA256, "source_text_sha256": TEXT_SHA256,
        "rows_gcd": report["rows"]["gcd"], "columns_gcd": report["columns"]["gcd"],
        "matrix_sha256": report["sha256_packed_rows"], "verification": report,
    }}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.archive:
        archive = args.archive.read_bytes()
    else:
        for attempt in range(3):
            try:
                with urlopen(SOURCE, timeout=15) as response:
                    archive = response.read()
                break
            except OSError:
                if attempt == 2:
                    raise
    report = verify(archive)
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    elif report != json.loads(RECEIPT.read_bytes()):
        raise ValueError("the exact receipt did not reproduce")
    print(json.dumps(report[str(ORDER)]["verification"]))


if __name__ == "__main__":
    main()
