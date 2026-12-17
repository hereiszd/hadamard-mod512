"""Audit the finite reduction, proof references, and tracked research inputs."""

import csv
import json
import re
from collections import Counter
from hashlib import file_digest
from pathlib import Path


RESULTS = Path("results")
INPUTS = Path("data/sources")
MODULUS = 512
PROVED = {"proved_exact","verified_exact","verified_mod512_two_sided","proved_mod512_two_sided"}
MISSING = {"unresolved","witness_mod256"}
PROGRESSION_COVERS = {"marked_progression_cover", "conference_progression_cover", "direct_inflation_cover",
                      "corner_progression_cover"}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_rows(ledger, bases, marks, covers):
    by_residue={row["residue"]:row for row in ledger["rows"]}
    assert list(by_residue)==list(range(4,512,8))
    assert len(bases)==ledger["base_count"]
    assert max(bases)==ledger["largest_base"]
    assert Counter(row["status"] for row in bases.values())==ledger["status_counts"]
    missing=[n for n,row in bases.items() if row["status"] in MISSING]
    assert len(missing)==ledger["without_mod512_witness_count"]
    assert missing[:20]==ledger["smallest_without_mod512_witness"]
    completed=[4]
    for a,row in list(by_residue.items())[1:]:
        r=row["selected"]
        method=r["method"]
        if method in PROGRESSION_COVERS:
            period=r["period"]
            phase_seeds={int(k):v for k,v in r["phase_seeds"].items()}
            expected={n%period for n in range(a,a+period,512)}
            assert set(phase_seeds)==expected
            assert all(h%period==p for p,h in phase_seeds.items())
            if method=="marked_progression_cover":
                assert all((h,period) in marks for h in phase_seeds.values())
            else:
                certificate = covers[method][a]
                assert certificate["period"]==period
                assert certificate["certificate"]["phase_seeds"]==r["phase_seeds"]
            assert r["T"]==max(a,max(phase_seeds.values())-period+512)
        else:
            assert r["T"]==a+r["step"] and r["step"]>0 and r["step"]%512==0
            if method=="splice":
                assert r["T"]==r["b"]*(a-r["d"])
            else:
                assert method=="weight_three_enlargement"
                assert r["step"]==4*(r["outer_core"]*r["inner_core"]-1)
                assert (3*(r["inner_core"]+1)-a)%512==0
        expected=list(range(a,r["T"],512))
        assert [n for n in bases if n%512==a]==expected
        assert len(expected)==r["base_count"]==row["base_count"]
        if all(bases[n]["status"] in PROVED for n in expected):
            completed.append(a)
    assert completed==ledger["classes_with_all_bases_locally_proved"]
    if missing:
        for n in range(4,missing[0],8):
            a=n%512
            if a==4:
                continue
            r=by_residue[a]["selected"]
            if r["method"] in PROGRESSION_COVERS and n>=r["T"]:
                start=r["phase_seeds"][str(n%r["period"])]
                assert n>=start and (n-start)%r["period"]==0
                continue
            while n>=r["T"]:
                n-=r["step"]
            assert bases[n]["status"] in PROVED
    return len(completed),missing[0] if missing else None


def check_sources():
    total=fetchable=0
    for line in (INPUTS/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest,name=line.split("  ",1)
        source=INPUTS/name
        if name.startswith("math74/") and not source.exists():
            fetchable+=1
            continue
        with source.open("rb") as stream:
            assert file_digest(stream,"sha256").hexdigest()==digest,name
        total+=1
    return total,fetchable


def check_conference_patches(bases):
    from replay_conference_patches import RECEIPT, replay

    if not RECEIPT.exists():
        return 0
    cases = read_json(RECEIPT)
    assert len({case["order"] for case in cases}) == len(cases)
    for case in cases:
        assert replay(case) == case["structured_gram"], case["order"]
        if case["order"] in bases:
            assert bases[case["order"]]["status"] in PROVED
    return len(cases)


def check_progressions(path, replay):
    if not path.exists():
        return {}
    cases = read_json(path)
    records = {case["residue"]: case for case in cases}
    assert len(records) == len(cases)
    for case in cases:
        assert replay(case) == case["certificate"], case["residue"]
    return records


def check_direct_inflations(bases, path, replay):
    if not path.exists():
        return 0
    cases = read_json(path)
    assert len({case["order"] for case in cases}) == len(cases)
    for case in cases:
        assert replay(case) == case["structured_gram"], case["order"]
        if case["order"] in bases:
            assert bases[case["order"]]["status"] in PROVED
    return len(cases)


def main():
    from check_t_double_point import RECEIPT as t_double_path, study as t_double_replay
    from check_t_orbit_norm import RECEIPT as t_orbit_path, study as t_orbit_replay
    from reduction import read_controls, write_ledger
    from replay_conference_progressions import RECEIPT as conference_path, replay as conference_replay
    from replay_direct_progressions import RECEIPT as direct_path, replay as direct_replay
    from replay_direct_inflations import RECEIPT as inflation_path, replay as inflation_replay
    from replay_rank_four_extensions import RESULT as rank_four_path, replay as rank_four_replay
    from replay_realified_inflations import RECEIPT as realified_path, replay as realified_replay

    ledger=read_json(RESULTS/"mod512_research_ledger.json")
    with (RESULTS/"gap_report.csv").open(encoding="utf-8",newline="") as stream:
        records=list(csv.DictReader(stream))
    bases={int(record["order"]):record for record in records}
    from replay_matveev_5036 import OUT as matveev_record, study as replay_matveev
    matveev = replay_matveev()
    assert matveev == read_json(matveev_record)
    if 5036 in bases:
        assert bases[5036]["status"] == "verified_exact"
        assert bases[5036]["matrix_sha256"] == matveev["matrix_sha256"]
    assert list(bases)==sorted(bases) and len(records)==len(bases)
    mark_file=RESULTS/"marked_progressions.json"
    marks={(case["seed_order"],case["step"]) for case in read_json(mark_file)} if mark_file.exists() else set()
    conferences=check_progressions(conference_path, conference_replay)
    direct=check_progressions(direct_path, direct_replay)
    corners = write_ledger(RESULTS, read_controls(RESULTS), check_corner_covers=True)
    closed,minimum=check_rows(ledger,bases,marks,{"conference_progression_cover":conferences,
                                               "direct_inflation_cover":direct,
                                               "corner_progression_cover":corners})
    conference_count=check_conference_patches(bases)
    direct_count=check_direct_inflations(bases,inflation_path,inflation_replay)
    realified_count=check_direct_inflations(bases,realified_path,realified_replay)
    rank_four_count = 0
    if rank_four_path.exists():
        rank_four = read_json(rank_four_path)
        assert rank_four == rank_four_replay()
        for case in rank_four:
            assert all(case[side]["mod512"] for side in ("rows", "columns")), case["order"]
            if case["order"] in bases:
                assert bases[case["order"]]["status"] in PROVED
        rank_four_count = len(rank_four)
    t_orbit_count = 0
    if t_orbit_path.exists():
        t_orbit = t_orbit_replay()
        assert t_orbit == read_json(t_orbit_path)
        t_orbit_count = len(t_orbit)
    t_double_count = 0
    if t_double_path.exists():
        t_double = t_double_replay()
        assert t_double == read_json(t_double_path)
        t_double_count = len(t_double)
    for path in (*Path(".").glob("*.md"), INPUTS/"README.md"):
        for target in re.findall(r"\]\(([^()]+)\)",path.read_text(encoding="utf-8")):
            if not target.startswith(("http://","https://","#")):
                assert (path.parent/target.split("#")[0]).exists(), (path,target)
    checked,downloadable=check_sources()
    print(json.dumps({
        "finite_bases":len(bases),"without_witness":ledger["without_mod512_witness_count"],
        "complete_residues":closed, "smallest_gap":minimum,
        "source_hashes_checked":checked,"optional_rasters_available_by_download":downloadable,
        "matveev_5036":{side:matveev[side] for side in ("rows","columns")},
        "replicated_conference_witnesses":conference_count,
        "direct_inflation_witnesses":direct_count,
        "realified_inflation_witnesses":realified_count,
        "rank_four_corner_extensions":rank_four_count,
        "t_orbit_norm_scopes":t_orbit_count,
        "t_double_point_scopes":t_double_count,
        "conference_progressions":len(conferences),
        "direct_inflation_progressions":len(direct),
        "corner_progressions":len(corners),
    }))


if __name__=="__main__":
    main()
