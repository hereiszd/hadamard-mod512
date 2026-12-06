"""Fetch and replay the remaining low-order exact matrices in the current ledger."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.error import URLError
from urllib.request import Request, urlopen

from build_controls import matrix_packed, read_math74_matrix

MATH74 = "https://www.math74.com/Hadamard"


def fetch(order, directory):
    basename = f"Hadamard_{order:04d}.png"
    url = f"{MATH74}/{(order - 1) // 1000:02d}/{basename}"
    path = directory / basename
    if not path.exists():
        directory.mkdir(parents=True, exist_ok=True)
        request = Request(url, headers={"User-Agent": "mod512-hadamard-research/1.0"})
        for attempt in range(3):
            try:
                with urlopen(request, timeout=15) as response:
                    image = response.read()
                if not image.startswith(b"\x89PNG\r\n\x1a\n"):
                    raise ValueError(f"expected a PNG for order {order}")
                with NamedTemporaryFile(dir=directory,prefix=f"{basename}.",suffix=".tmp",delete=False) as stream:
                    temporary = Path(stream.name)
                    try:
                        stream.write(image)
                    except OSError:
                        stream.close()
                        temporary.unlink(missing_ok=True)
                        raise
                try:
                    temporary.replace(path)
                finally:
                    temporary.unlink(missing_ok=True)
                break
            except (URLError, OSError, ValueError):
                if attempt == 2:
                    raise
    return path, url


def replay(order, directory):
    path, url = fetch(order, directory)
    matrix, scale = read_math74_matrix(path, order)
    packed = matrix_packed(matrix)
    width = (order + 7) // 8
    rows = [int.from_bytes(packed[i : i + width], "little") for i in range(0, len(packed), width)]
    for i, left in enumerate(rows):
        for j in range(i):
            if (left ^ rows[j]).bit_count() != order // 2:
                raise ValueError(f"order {order}, rows {i} and {j} fail exact orthogonality")
    return {
        "order": order, "status": "verified_exact",
        "source": f"results/small_exact_replay.json (order {order})",
        "construction": "Math74 explicit ordinary Hadamard",
        "source_url": url, "local_source": path.as_posix(),
        "source_png_sha256": sha256(path.read_bytes()).hexdigest(),
        "matrix_sha256": sha256(packed).hexdigest(), "pixels_per_entry": scale,
        "pairs_checked": order * (order - 1) // 2, "rows_gcd": 0, "columns_gcd": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--below", type=int, default=2876)
    parser.add_argument("--orders", type=int, nargs="+", help="Replay these positive orders explicitly")
    parser.add_argument("--workers", type=int, help="Run parallel processes for exact bitset checks")
    parser.add_argument("--ledger", type=Path, default=Path("results/gap_report.csv"))
    parser.add_argument("--output", type=Path, default=Path("results/small_exact_replay.json"))
    args = parser.parse_args()
    if args.orders:
        orders = list(dict.fromkeys(args.orders))
        if any(order < 1 or order % 4 for order in orders):
            parser.error("the requested orders must be positive multiples of four")
    else:
        with args.ledger.open(encoding="utf-8", newline="") as stream:
            orders = [int(row["order"]) for row in csv.DictReader(stream)
                      if row["status"] in ("catalog_exact", "reported_exact") and int(row["order"]) < args.below]
    directory = Path("data/sources/math74")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    directory.mkdir(parents=True, exist_ok=True)
    records = json.loads(args.output.read_text(encoding="utf-8")) if args.output.exists() else {}
    failed = {}
    orders = [order for order in orders if str(order) not in records]
    print(f"replaying {len(orders)} ordinary matrices", flush=True)
    # Keep each verified order even when another download or replay fails.
    workers = args.workers
    if workers is not None and workers <= 0:
        parser.error("workers must be positive")
    executor = ProcessPoolExecutor(max_workers=workers) if workers else ThreadPoolExecutor(max_workers=5)
    with executor as pool:
        futures = {pool.submit(replay, order, directory): order for order in orders}
        for future in as_completed(futures):
            order = futures[future]
            try:
                records[str(order)] = future.result()
            except (OSError, ValueError) as error:
                failed[order] = str(error)
                continue
            temporary = args.output.with_suffix(".tmp")
            temporary.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
            temporary.replace(args.output)
            if len(records) % 20 == 0:
                print(f"{len(records)} total ordinary matrices replayed", flush=True)
    print(json.dumps({"replayed": len(records), "failed": failed}), flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
