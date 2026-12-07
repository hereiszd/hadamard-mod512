"""Read prescribed rows of verified group-developed ordinary GS matrices."""

from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from replay_additional_exact import developed, words
from replay_classical_gs import replay as classical_replay
from replay_conference_factors import sample_blocks


@cache
def receipts(file):
    path = Path("results", file)
    return json.loads(path.read_bytes()) if path.exists() else {}


def descriptor(order):
    for file, folder in (("classical_gs_replay.json", "yum/classical_gs"), ("gsi_exact_replay.json", "gsi")):
        item = receipts(file).get(str(order))
        if item and item["construction"] in ("group-developed Goethals-Seidel", "paley-blocks"):
            return {"group_gs": f"data/sources/{folder}/{order}.json", "sha256": item["certificate_sha256"]}
    return None


@cache
def seed_data(order, name, digest):
    path = Path(name)
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("the ordinary GS seed has an unexpected digest")
    item = json.loads(raw)
    if item["order"] != order:
        raise ValueError("the ordinary GS seed has a different order")
    if "words" in item:
        evidence = classical_replay(path, Path("results/classical_gs_replay.json"))
        values, group = words(item["words"]), tuple(item["group"])
        if any(evidence[f"{side}_gcd"] for side in ("rows", "columns")):
            raise ValueError("the ordinary GS seed failed its row or column Gram")
    else:
        evidence = developed(item)
        values, group = words(item["sequences"]), tuple(evidence["sequence_group"])
    return values, group


def gs_rows(order, source, rows):
    values, group = seed_data(order, source["group_gs"], source["sha256"])
    length = values.shape[1]
    dimensions = np.array(group)
    all_coords = np.indices(group).reshape(len(group), length).T
    toy = sample_blocks(4)
    result = np.empty((len(rows), order), dtype=np.int8)
    for row, j in enumerate(rows):
        i, x = divmod(int(j), length)
        for k in range(4):
            origin = toy[3*i, 3*k]
            flip_x = 1 if abs(toy[3*i+1, 3*k]) % 3 == 2 else -1
            flip_y = 1 if abs(toy[3*i, 3*k+1]) % 3 == 2 else -1
            indices = np.ravel_multi_index(((flip_x*all_coords[x] + flip_y*all_coords) % dimensions).T, group)
            result[row, k*length:(k+1)*length] = np.sign(origin) * values[(abs(origin)-1)//3, indices]
    return result
