"""Import local search receipts matched to their dispatch and verification logs."""

import argparse
import json
from math import prod
from pathlib import Path
from tempfile import NamedTemporaryFile, gettempdir


QUEUES = ("coverage-20261207", "nearest-targets-20261207", "product-directed-20261207",
          "product-refined-20261207", "lowest-refined-20261207")
RESULTS = Path("results")
SOLVED = {"FEASIBLE", "OPTIMAL", "PROVED"}


def events(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines(keepends=True)
            if line.endswith("\n") and line.strip()]


def read_receipt(state, row, start):
    name = row["receipt"]
    if Path(name).name != name or not name.startswith(("split_fibre_", "paley_two_coset_")):
        raise ValueError(f"invalid receipt name {name}")
    file = state / "receipts" / name
    raw = file.read_bytes()
    proof = json.loads(raw)
    order, group = proof["order"], proof["group"]
    if (order != start["order"] or proof["modulus"] != 512 or proof["status"] != row["status"]
            or proof["seconds_limit"] != start["seconds"] or proof["random_seed"] != start["seed"]):
        raise ValueError(f"solver parameters differ from dispatch record for {name}")
    if "seed_order" in proof:
        if order != proof["seed_order"] + proof["rank"]*(prod(group)-1):
            raise ValueError(f"inflation dimensions differ for {name}")
    elif order != 4*prod(group):
        raise ValueError(f"product search dimensions differ for {name}")
    if proof["status"] in SOLVED:
        full = proof["full_matrix"]
        if row["event"] != "witness" or full["order"] != order or not file.with_suffix(".verify.txt").stat().st_size:
            raise ValueError(f"the witness has no independent replay for {name}")
        for side in ("rows", "columns"):
            if full[side] != row[side] or not full[side]["mod512"] or full[side]["gcd"] % 512:
                raise ValueError(f"the recorded {side} Gram failed for {name}")
    return raw, proof


def collect(queues, results):
    written = []
    for state in queues:
        log = state / "progress.jsonl"
        if not log.exists():
            continue
        rows = events(log)
        starts = {(row["case"], row["attempt"]): row for row in rows if row["event"] == "started"}
        for row in rows:
            if row["event"] not in ("finished", "checkpoint", "witness") or not row.get("receipt"):
                continue
            raw, proof = read_receipt(state, row, starts[row["case"], row["attempt"]])
            target = results / row["receipt"]
            if target.exists():
                if proof != json.loads(target.read_bytes()):
                    raise ValueError(f"a different receipt already exists at {target}")
                continue
            with NamedTemporaryFile(dir=results, suffix=".importing", delete=False) as stream:
                stream.write(raw)
                temp = Path(stream.name)
            try:
                temp.replace(target)
            finally:
                temp.unlink(missing_ok=True)
            written.append(target.name)
    return written


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--state", action="append", type=Path, help="search queue directory; may be repeated")
    parser.add_argument("--results", type=Path, default=RESULTS)
    args = parser.parse_args()
    root = Path(gettempdir(), "moldet01-evening-20261206")
    args.results.mkdir(parents=True, exist_ok=True)
    print(json.dumps(collect(args.state or [root / queue for queue in QUEUES], args.results)))


if __name__ == "__main__":
    main()
