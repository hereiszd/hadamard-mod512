"""Enumerate balanced 257-point supports from cyclic binary idempotents."""

import argparse
import json
from functools import cache
from itertools import permutations
from pathlib import Path
from time import monotonic

import numpy as np

from search_cyclic_asymmetry import orbit_masks, rotate


SIZE = 257
FULL = (1 << SIZE) - 1
WIDTH = 5


def multiply(a, b):
    answer = 0
    while a:
        bit = a & -a
        answer ^= rotate(b, bit.bit_length() - 1, SIZE, FULL)
        a ^= bit
    return answer


@cache
def primitive_idempotents():
    parts = [1]
    for orbit in orbit_masks(SIZE):
        refined = []
        for part in parts:
            first = multiply(part, orbit)
            refined.extend(x for x in (first, part ^ first) if x)
        parts = refined
    union = 0
    for i, part in enumerate(parts):
        if multiply(part, part) != part or any(multiply(part, earlier) for earlier in parts[:i]):
            raise ValueError("the cyclic components do not form orthogonal idempotents")
        union ^= part
    if len(parts) != 17 or union != 1 or FULL not in parts:
        raise ValueError("the group ring has an unexpected factorization")
    return sorted(part for part in parts if part != FULL)


def combinations(components, shifts):
    words = [0]
    for component in components:
        words = [word ^ rotate(component, shift, SIZE, FULL) for shift in shifts for word in words]
    packed = b"".join(word.to_bytes(8 * WIDTH, "little") for word in words)
    return np.frombuffer(packed, dtype="<u8").reshape(-1, WIDTH)


def population(words):
    if hasattr(np, "bitwise_count"):
        return np.bitwise_count(words).sum(axis=-1)
    bits = np.unpackbits(words.view(np.uint8), axis=-1)
    return bits.sum(axis=-1)


def constant_overlap(positive):
    desired = (positive & rotate(positive, 1, SIZE, FULL)).bit_count() % 32
    if all((positive & rotate(positive, s, SIZE, FULL)).bit_count() % 32 == desired
           for s in range(2, SIZE // 2 + 1)):
        return (desired - 1) % 32
    return None


def assignment_tables(parts, shifts, singleton_shift):
    if singleton_shift is None:
        yield combinations(parts[:8], shifts), combinations(parts[8:], shifts), FULL
        return
    shared = [shift for shift in shifts if shift != singleton_shift]
    for i, component in enumerate(parts):
        other = parts[:i] + parts[i + 1:]
        constant = FULL ^ rotate(component, singleton_shift, SIZE, FULL)
        yield combinations(other[:7], shared), combinations(other[7:], shared), constant


def search(shifts, stop, singleton_shift=None):
    parts = primitive_idempotents()
    receipt = {
        "group": [SIZE], "rank": 8, "modulus": 512, "component_count": len(parts),
        "component_shifts": list(shifts),
        "assignments": (len(shifts)**len(parts) if singleton_shift is None else len(parts) * 3**(len(parts) - 1)),
    }
    if singleton_shift is not None:
        receipt["singleton_shift"] = singleton_shift
    examined, balanced = 0, 0
    residues = {}
    for left, right, constant in assignment_tables(parts, shifts, singleton_shift):
        offset = np.frombuffer(constant.to_bytes(8 * WIDTH, "little"), dtype="<u8")
        for start in range(0, len(left), 16):
            if stop():
                break
            words = (left[start:start + 16, None, :] ^ right[None, :, :] ^ offset).reshape(-1, WIDTH)
            examined += len(words)
            selected = words[population(words) == 129].tobytes()
            row_bytes = 8 * WIDTH
            balanced += len(selected) // row_bytes
            for step in range(0, len(selected), row_bytes):
                positive = int.from_bytes(selected[step:step + row_bytes], "little")
                residue = constant_overlap(positive)
                if residue is not None:
                    residues.setdefault(str(residue), hex(FULL ^ positive))
        if stop():
            break
    return {**receipt, "status": "COMPLETE" if examined == receipt["assignments"] else "CHECKPOINT",
            "assignments_examined": examined, "balanced_candidates": balanced,
            "negative_support_extending_residue_mod32": residues}


def overlap_target(order):
    return ((12 if order % 16 == 12 else 4) - order) // 16 % 32


def reconstruct(order, negative):
    from search_dyadic_p257 import verify

    support = int(negative, 16)
    words = np.ones((3, SIZE), dtype=np.int8)
    words[0, [i for i in range(SIZE) if support >> i & 1]] = -1
    words[1 if order % 16 == 12 else 2, 1:] = -1
    return verify(order, order - 8 * (SIZE - 1), words)


def timed_search(args, stop):
    started = monotonic()
    result = search(tuple(args.shifts), lambda: stop() or monotonic() - started >= args.seconds, args.singleton_shift)
    elapsed = monotonic() - started
    state = result["status"]
    result.update(order=args.order, seed_order=args.order - 8 * (SIZE - 1), seconds_limit=args.seconds,
                  random_seed=args.random_seed, elapsed_seconds=elapsed, assignment_state=state)
    target = str(overlap_target(args.order))
    negative = result["negative_support_extending_residue_mod32"].get(target)
    if negative is not None:
        result["witness_intersection_mod32"] = int(target)
        candidate = args.output.with_suffix(".candidate.json")
        temporary = candidate.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        temporary.replace(candidate)
        result.update(reconstruct(args.order, negative), status="PROVED")
    elif state == "COMPLETE":
        result.update(status="EXCLUDED", rows="EXCLUDED", columns="EXCLUDED")
    else:
        result["status"] = "UNKNOWN"
    return result


def replay(receipt, stop):
    if "order" in receipt and receipt["status"] == "PROVED":
        negative = receipt["negative_support_extending_residue_mod32"][str(receipt["witness_intersection_mod32"])]
        matrix = reconstruct(receipt["order"], negative)["full_matrix"]
        if matrix != receipt["full_matrix"]:
            raise ValueError("the dyadic witness does not reproduce")
        return matrix
    result = search(tuple(receipt["component_shifts"]), stop, receipt.get("singleton_shift"))
    if "order" in receipt:
        if (receipt["status"] != "EXCLUDED" or result["status"] != "COMPLETE"
                or str(overlap_target(receipt["order"])) in result["negative_support_extending_residue_mod32"]
                or any(result[k] != receipt[k] for k in result if k != "status")):
            raise ValueError("the timed idempotent exclusion does not reproduce")
    elif result != receipt:
        raise ValueError("the idempotent search does not reproduce")
    return result


def affine_representative(points):
    return min(tuple(sorted((mark - a) * pow((b - a) % SIZE, -1, SIZE) % SIZE for mark in points))
               for a, b in permutations(points, 2))


def triple_summary(directory):
    expected = {affine_representative((0, 1, a)) for a in range(2, SIZE)}
    paths = [directory / "dyadic_257_components_012_20261209.json",
             *sorted(directory.glob("dyadic_257_idempotents_*_dec07_attempt*.json"))]
    found = {}
    for path in paths:
        if not path.is_file():
            continue
        receipt = json.loads(path.read_bytes())
        shifts = receipt["component_shifts"]
        if len(shifts) != 3 or receipt.get("assignment_state", receipt["status"]) != "COMPLETE":
            continue
        representative = affine_representative(shifts)
        if (representative in found or representative not in expected or receipt["assignments_examined"] != 3**16
                or receipt["group"] != [SIZE] or receipt["rank"] != 8 or receipt["component_count"] != 16
                or receipt["modulus"] != 512):
            raise ValueError(f"inconsistent completed affine representative in {path}")
        found[representative] = {
            "shifts": shifts, "evidence": path.as_posix(), "balanced_candidates": receipt["balanced_candidates"],
            "overlap_residues_mod32": sorted(map(int, receipt["negative_support_extending_residue_mod32"])),
        }
    missing = sorted(expected - found.keys())
    return {
        "group": [SIZE], "rank": 8, "modulus": 512, "component_count": 16,
        "affine_representatives_expected": len(expected), "affine_representatives_completed": len(found),
        "assignments_examined": len(found) * 3**16,
        "balanced_candidates": sum(row["balanced_candidates"] for row in found.values()),
        "remaining_affine_representatives": [list(points) for points in missing],
        "rows": [found[key] for key in sorted(found)],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shifts", type=int, nargs="+")
    parser.add_argument("--singleton-shift", type=int)
    parser.add_argument("--stop-file", type=Path)
    parser.add_argument("--order", type=int)
    parser.add_argument("--seconds", type=float)
    parser.add_argument("--random-seed", type=int, default=0)
    file = parser.add_mutually_exclusive_group(required=True)
    file.add_argument("--output", type=Path)
    file.add_argument("--replay", type=Path)
    args = parser.parse_args()
    stop = args.stop_file.exists if args.stop_file else lambda: False
    if args.replay:
        receipt = json.loads(args.replay.read_bytes())
        print(json.dumps(replay(receipt, stop)))
        return
    if (not args.shifts or len(set(args.shifts)) != len(args.shifts) or any(not 0 <= s < SIZE for s in args.shifts)
            or (args.singleton_shift is None and len(args.shifts) not in (2, 3))
            or (args.singleton_shift is not None and (len(args.shifts) != 4 or args.singleton_shift not in args.shifts))):
        parser.error("supply two or three distinct shifts, or four with one assigned to a single component")
    if args.order is not None:
        if args.order <= 8 * (SIZE - 1) or args.order % 8 != 4 or not args.seconds or args.seconds <= 0:
            parser.error("a timed search needs an odd-quarter target order and a positive budget")
        result = timed_search(args, stop)
    else:
        result = search(tuple(args.shifts), stop, args.singleton_shift)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
