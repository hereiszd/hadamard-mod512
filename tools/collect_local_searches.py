"""Import local search receipts matched to their dispatch and verification logs."""

import argparse
import json
from hashlib import sha256
from math import prod
from pathlib import Path
from tempfile import NamedTemporaryFile, gettempdir
from time import sleep


QUEUES = ("coverage-20261207", "nearest-targets-20261207", "product-directed-20261207",
          "product-refined-20261207", "lowest-refined-20261207", "resume-0200-20261208",
          "conference-low-gaps-20261207", "extra-until-0800-20261208", "morning-refinements-20261208",
          "new-product-20261208", "new-conference-20261208")
RESULTS = Path("results")
SOLVED = {"FEASIBLE", "OPTIMAL", "PROVED"}
CONFERENCE = "conference_four_words_"
OCTONION = "octonion_257_"
BORDERED = "bordered_cosets_"
HANSON_BORDER = "hanson_border_"
QUOTIENT_BORDER = "quotient_border_"
NATIVE_SKEW = "native_skew_core_"
MODULAR_T = "modular_t_core_"
EQUIVARIANT_T = "equivariant_t_cp_"
COUPLED = "coupled_inflation_"
TRANSLATED_GS = "quadratic_translate_gs_cp_"
ALIGNED_GOLAY = "aligned_golay_cp_"
CYCLIC_ASYMMETRY = "cyclic_asymmetry_cp_"
DYADIC_IDEMPOTENTS = "dyadic_257_idempotents_"


def events(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines(keepends=True)
            if line.endswith("\n") and line.strip()]


def read_receipt(state, row, start):
    name = row["receipt"]
    if Path(name).name != name or not name.startswith(
        ("split_fibre_", "paley_two_coset_", CONFERENCE, OCTONION, BORDERED,
         HANSON_BORDER, QUOTIENT_BORDER, NATIVE_SKEW, MODULAR_T, COUPLED, TRANSLATED_GS, CYCLIC_ASYMMETRY,
         DYADIC_IDEMPOTENTS, ALIGNED_GOLAY, EQUIVARIANT_T)
    ):
        raise ValueError(f"invalid receipt name {name}")
    file = state / "receipts" / name
    raw = file.read_bytes()
    proof = json.loads(raw)
    order, group = proof["order"], proof["group"]
    is_conference = name.startswith(CONFERENCE)
    modulus = proof.get("modulus", 512) if is_conference else proof["modulus"]
    if (order != start["order"] or modulus != 512 or proof["status"] != row["status"]
            or proof["seconds_limit"] != start["seconds"] or proof["random_seed"] != start["seed"]):
        raise ValueError(f"solver parameters differ from dispatch record for {name}")
    if is_conference:
        p = proof["p"]
        if p != prod(group) or order != 2*(proof["q"] + 1 + 8*(p-1)):
            raise ValueError(f"four-word conference dimensions differ for {name}")
    elif name.startswith(BORDERED):
        if proof["border"] != 4 or prod(group) % 2 or order != 4*(prod(group) + 1):
            raise ValueError(f"bordered search dimensions differ for {name}")
        orbits = proof["orbits"]
        if blocks := orbits.get("binary_blocks"):
            expected = f"{BORDERED}{order}_binary" + "x".join(map(str, blocks)) + "".join(
                f"_f{q}i{i}" for q, i in zip(orbits["fields"], orbits["indices"], strict=True)
            )
            dimension = sum(blocks)
            if (start["case"] != expected or orbits["cyclic"] != 1 << dimension or group[:dimension] != [2]*dimension
                    or prod(group[dimension:]) != prod(orbits["fields"])):
                raise ValueError(f"binary bordered search scope differs for {name}")
    elif name.startswith(HANSON_BORDER):
        source = Path("data/sources/hanson/VERIFIED_2396_SOLUTION.json")
        expected = f"{HANSON_BORDER}{order}" + "".join(
            f"_f{q}i{i}" for q, i in zip(proof["fields"], proof["indices"], strict=True)
        )
        if (proof["border"] != 20 or group[:2] != [2, 3] or prod(group[2:]) != prod(proof["fields"])
                or order != 4*prod(group) + 20 or start["case"] != expected
                or proof["border_source_sha256"] != sha256(source.read_bytes()).hexdigest()):
            raise ValueError(f"Hanson border search scope differs for {name}")
    elif name.startswith(QUOTIENT_BORDER):
        frame = proof["frame_order"]
        if frame == 2396:
            source = Path("data/sources/hanson/VERIFIED_2396_SOLUTION.json")
            quotient = [2, 3]
        else:
            source = Path("data/sources/wide_borders.json")
            frames = {item["order"]: item["quotient"] for item in json.loads(source.read_bytes())["frames"]}
            quotient = frames[frame]
        expected = f"{QUOTIENT_BORDER}{frame}_{order}" + "".join(
            f"_f{q}i{i}" for q, i in zip(proof["fields"], proof["indices"], strict=True)
        )
        if points := proof.get("split"):
            expected += "_split" + "x".join(map(str, points))
        if anchors := proof.get("anchors"):
            expected += "_anchors" + "x".join(map(str, anchors))
        binary = proof.get("inner_binary", 0)
        prefix = quotient + [2] * binary
        if binary:
            expected += f"_inner2x{binary}"
        if (proof["border"] != 4*(prod(quotient)-1) or proof["quotient"] != quotient
                or group[:len(prefix)] != prefix or prod(group[len(prefix):]) != prod(proof["fields"])
                or order != 4*prod(group) + proof["border"] or start["case"] != expected
                or proof["border_source_sha256"] != sha256(source.read_bytes()).hexdigest()):
            raise ValueError(f"quotient border search scope differs for {name}")
    elif name.startswith(NATIVE_SKEW):
        expected = f"{NATIVE_SKEW}{order}_" + "x".join(map(str, group))
        if order != prod(group) + 1 or proof["core_order"] != order - 1 or start["case"] != expected:
            raise ValueError(f"skew core search scope differs for {name}")
    elif name.startswith(MODULAR_T):
        prime, w, index = (proof[key] for key in ("t_prime", "williamson_order", "index"))
        expected = f"{MODULAR_T}{order}_{prime}i{index}w{w}"
        if points := proof.get("split"):
            expected += "_split" + "x".join(map(str, points))
        if group != [prime, w] or order != 4*prime*w or start["case"] != expected:
            raise ValueError(f"modular T-matrix search scope differs for {name}")
    elif name.startswith(EQUIVARIANT_T):
        prime, w, index, twist = (proof[key] for key in ("t_prime", "williamson_order", "index", "twist"))
        expected = f"{EQUIVARIANT_T}{order}_{prime}i{index}w{w}_{twist}"
        if points := proof.get("anchors"):
            expected += "_a" + "x".join(map(str, points))
        if group != [prime, w] or order != 4*prime*w or start["case"] != expected:
            raise ValueError(f"equivariant T-matrix search scope differs for {name}")
    elif name.startswith(COUPLED):
        inner, a, b = (proof[key] for key in ("inner_group", "outer_step", "inner_step"))
        expected = f"{COUPLED}{order}_{inner}_a{a}_b{b}"
        if prod(group) != 513 or proof["rank"] != 4 or order != proof["seed_order"] + 2048 or start["case"] != expected:
            raise ValueError(f"coupled multiplier scope differs for {name}")
    elif name.startswith(TRANSLATED_GS):
        p, anchors = proof["prime"], proof["anchors"]
        expected = f"{TRANSLATED_GS}{order}_a" + "x".join(map(str, anchors))
        if source := proof.get("paley_section"):
            section_path = RESULTS / "paley_sections_719_751_20261210.json"
            if (source != section_path.as_posix() or len(anchors) != 4
                    or proof["paley_section_sha256"] != sha256(section_path.read_bytes()).hexdigest()):
                raise ValueError(f"Paley section scope differs for {name}")
            section = next(row for row in json.loads(section_path.read_bytes())["sections"] if row["field_size"] == p)
            if not set(anchors) <= set(section["row_labels"]):
                raise ValueError(f"Paley section anchors differ for {name}")
            expected += "_paley12"
        if (group != [p] or order != 4*p or len(anchors) not in (4,5) or len(set(anchors)) != len(anchors)
                or any(not 0 <= a < p for a in anchors) or start["case"] != expected):
            raise ValueError(f"quadratic-character anchor scope differs for {name}")
    elif name.startswith(ALIGNED_GOLAY):
        width, fields, indices, cyclic, anchors = (
            proof[key] for key in ("lift_width", "fields", "indices", "cyclic_factors", "anchors")
        )
        expected = f"{ALIGNED_GOLAY}{order}_w{width}_" + "_".join(
            f"{'c' if q in cyclic else 'f'}{q}i{i}" for q, i in zip(fields, indices, strict=True)
        )
        if anchors:
            expected += "_a" + "x".join(map(str, anchors))
        if (width not in (1, 3) or order != 4*width*(2*prod(group)+1) or prod(group) != prod(fields)
                or not set(cyclic) <= set(fields) or start["case"] != expected):
            raise ValueError(f"aligned Golay base search scope differs for {name}")
    elif name.startswith(CYCLIC_ASYMMETRY):
        if "equal_opposite_pairs" in proof:
            positions = proof["equal_opposite_pairs"]
            suffix = "eq" + "x".join(map(str, positions))
            valid = (1 <= len(positions) <= 2 and positions == sorted(set(positions))
                     and all(0 < a <= (order - 1) // 2 for a in positions))
        else:
            a, b = proof["opposite_pair"]
            suffix = f"a{a}"
            valid = 0 < a < b and a + b == order - 1
        if group != [order - 1] or not valid or start["case"] != f"{CYCLIC_ASYMMETRY}{order}_{suffix}":
            raise ValueError(f"cyclic asymmetry scope differs for {name}")
    elif name.startswith(DYADIC_IDEMPOTENTS):
        shifts = proof["component_shifts"]
        expected = f"{DYADIC_IDEMPOTENTS}{order}_s" + "x".join(map(str, shifts))
        singleton = proof.get("singleton_shift")
        if singleton is not None:
            expected += f"_single{singleton}"
        valid = len(shifts) in (2, 3) if singleton is None else len(shifts) == 4 and singleton in shifts
        if (group != [257] or proof["rank"] != 8 or order != proof["seed_order"] + 2048
                or not valid or len(set(shifts)) != len(shifts) or start["case"] != expected):
            raise ValueError(f"dyadic idempotent scope differs for {name}")
    elif "seed_order" in proof:
        if order != proof["seed_order"] + proof["rank"]*(prod(group)-1):
            raise ValueError(f"inflation dimensions differ for {name}")
    elif order != 4*prod(group):
        raise ValueError(f"product search dimensions differ for {name}")
    if name.startswith(OCTONION):
        profile = proof["support_profile"]
        b, f = profile.count(128), profile.count(256)
        expected = f"{OCTONION}{order}_{proof['index']}_{b}_{f}"
        if (group != [257] or proof["rank"] != 8 or len(profile) != 8 or profile.count(0) + b + f != 8
                or proof["symmetric"] is not True or start["case"] != expected):
            raise ValueError(f"octonion scope differs from dispatch for {name}")
    if proof["status"] in SOLVED:
        full = proof["full_matrix"]
        if row["event"] != "witness" or full["order"] != order or not file.with_suffix(".verify.txt").stat().st_size:
            raise ValueError(f"the witness has no independent replay for {name}")
        for side in ("rows", "columns"):
            if full[side] != row[side] or not full[side]["mod512"] or full[side]["gcd"] % 512:
                raise ValueError(f"the recorded {side} Gram failed for {name}")
    return raw, proof


def write_atomic(target, raw):
    with NamedTemporaryFile(dir=target.parent, suffix=".importing", delete=False) as stream:
        stream.write(raw)
        temp = Path(stream.name)
    try:
        for attempt in range(8):
            try:
                temp.replace(target)
                break
            except PermissionError:
                if attempt == 7:
                    raise
                sleep(0.05)
    finally:
        temp.unlink(missing_ok=True)


def promote_structured(target, witnesses, replay):
    cases = json.loads(target.read_bytes()) if target.exists() else []
    covered = {case["order"] for case in cases}
    previous_count = len(cases)
    for order, proof in sorted(witnesses.items()):
        if order in covered:
            continue
        if replay(proof) != proof["structured_gram"]:
            raise ValueError(f"the structured proof does not reproduce at order {order}")
        cases.append(proof)
    if len(cases) == previous_count:
        return False
    write_atomic(target, (json.dumps(cases, indent=2) + "\n").encode("utf-8"))
    return True


def collect(queues, results):
    written = []
    conference_witnesses = {}
    octonion_witnesses = {}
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
            if proof["status"] in SOLVED:
                if target.name.startswith(CONFERENCE):
                    conference_witnesses.setdefault(proof["order"], proof)
                elif target.name.startswith(OCTONION):
                    octonion_witnesses.setdefault(proof["order"], proof)
            if target.exists():
                if proof != json.loads(target.read_bytes()):
                    raise ValueError(f"a different receipt already exists at {target}")
                continue
            write_atomic(target, raw)
            written.append(target.name)
    if conference_witnesses:
        from replay_conference_patches import replay

        if promote_structured(results / "conference_patches.json", conference_witnesses, replay):
            written.append("conference_patches.json")
    if octonion_witnesses:
        from replay_direct_inflations import replay

        if promote_structured(results / "direct_inflation_witnesses.json", octonion_witnesses, replay):
            written.append("direct_inflation_witnesses.json")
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
