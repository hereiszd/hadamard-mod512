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
    from check_aligned_golay_bases import replay as replay_aligned_bases
    from check_cyclic_2876_three_pairs import EVIDENCE as three_pair_quotients, replay as replay_three_pair_quotients
    from check_cyclic_four_two_doublings import (
        EVIDENCE as four_pair_path, PROJECTIONS as four_pair_projections,
        projection_study as four_pair_projection_replay, replay as four_pair_replay,
    )
    from check_cyclic_four_unit_doubling import EVIDENCE as four_unit_path, replay as replay_four_unit
    from replay_aligned_golay_border import RECEIPT as aligned_border_path, controls as aligned_border_replay
    from check_near_skew_3004_projection import RECEIPT as near_skew_projection_path, study as near_skew_projection
    from check_near_skew_resumed_projections import (
        RECEIPT as resumed_projection_path, study as resumed_projection_replay,
    )
    from check_near_symmetric_3004_projection import (
        RECEIPT as near_symmetric_path, study as near_symmetric_replay,
    )
    from check_quadratic_t_radius import RECEIPT as quadratic_radius_path, study as quadratic_radius_replay
    from check_t_double_point import RECEIPT as t_double_path, study as t_double_replay
    from check_t_double_point import OPPOSITE_RECEIPT as t_opposite_path, opposite_study
    from check_t_orbit_norm import RECEIPT as t_orbit_path, study as t_orbit_replay
    from reduction import read_controls, write_ledger
    from replay_conference_progressions import RECEIPT as conference_path, replay as conference_replay
    from replay_direct_progressions import RECEIPT as direct_path, replay as direct_replay
    from replay_direct_inflations import RECEIPT as inflation_path, replay as inflation_replay
    from replay_rank_four_extensions import RESULT as rank_four_path, replay as rank_four_replay
    from replay_realified_inflations import RECEIPT as realified_path, replay as realified_replay
    from replay_cyclic_2876_three_pairs import EVIDENCE as three_pair_full, replay as replay_three_pair_full
    from search_cyclic_asymmetry import replay as replay_cyclic_asymmetry
    from replay_cyclic_3004_three_pairs import RECEIPT as three_pair_path, study as three_pair_replay
    from replay_cyclic_5892_three_pairs import QUOTIENTS as three_pair_5892_path, replay as replay_three_pair_5892
    from search_dyadic_257_idempotents import triple_summary

    ledger=read_json(RESULTS/"mod512_research_ledger.json")
    with (RESULTS/"gap_report.csv").open(encoding="utf-8",newline="") as stream:
        records=list(csv.DictReader(stream))
    bases={int(record["order"]):record for record in records}
    from replay_matveev_5036 import OUT as matveev_record, study as replay_matveev
    matveev = replay_matveev()
    assert matveev == read_json(matveev_record)
    from replay_matveev_5308 import OUT as record5308, study as replay5308
    exact5308 = replay5308()
    assert exact5308 == read_json(record5308)
    assert bases[5308]["status"] == "verified_exact"
    assert bases[5308]["matrix_sha256"] == exact5308["matrix_sha256"]
    alternatives = ledger["alternative_witnesses"]["5308"]
    assert alternatives["external_exact"] == {k:exact5308[k] for k in ("source","doi","matrix_sha256","status")}
    if 5036 in bases:
        assert bases[5036]["status"] == "verified_exact"
        assert bases[5036]["matrix_sha256"] == matveev["matrix_sha256"]
    assert list(bases)==sorted(bases) and len(records)==len(bases)
    mark_file=RESULTS/"marked_progressions.json"
    marks={(case["seed_order"],case["step"]) for case in read_json(mark_file)} if mark_file.exists() else set()
    conferences=check_progressions(conference_path, conference_replay)
    direct=check_progressions(direct_path, direct_replay)
    corners = write_ledger(RESULTS, read_controls(RESULTS), check_corner_covers=True)
    from certified_cyclotomic import records as cyclic_records
    cyclic = cyclic_records(RESULTS,check_hash=True)
    for n,proof in cyclic.items():
        if n==5308:
            assert proof == alternatives["project_modular"]
            assert proof["matrix_sha256"] != exact5308["matrix_sha256"]
            assert proof["status"]=="verified_mod512_two_sided"
        elif n in bases:
            assert bases[n]["matrix_sha256"]==proof["matrix_sha256"]
            assert bases[n]["status"]==proof["status"]
        elif n%512 in corners:
            cover = corners[n%512]
            seed = cover["seeds"][str(n%cover["period"])]
            assert seed["order"]<=n
            if seed["order"]==n:
                assert seed["matrix_sha256"]==proof["matrix_sha256"]
    closed,minimum=check_rows(ledger,bases,marks,{"conference_progression_cover":conferences,
                                               "direct_inflation_cover":direct,
                                               "corner_progression_cover":corners})
    conference_count=check_conference_patches(bases)
    direct_count=check_direct_inflations(bases,inflation_path,inflation_replay)
    from extend_2876_15164 import OUT as crt_path, structure as crt_structure
    if crt_path.exists():
        from contextlib import redirect_stdout
        from io import StringIO
        from verify_breakthroughs import check316
        with redirect_stdout(StringIO()):
            check316(RESULTS)
        case = read_json(crt_path)
        full = case.pop("full_matrix")
        assert case == crt_structure()[0] and full["order"] == 15164
        for side in ("rows", "columns"):
            assert full[side]["pairs_checked"] == 15164*15163//2
            assert full[side]["bad_pairs_mod512"] == 0 and full[side]["gcd"] == 512
        direct_count += 1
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
    t_opposite_count = 0
    if t_opposite_path.exists():
        t_opposite = opposite_study()
        assert t_opposite == read_json(t_opposite_path)
        t_opposite_count = len(t_opposite)
    quadratic_radius_count = 0
    if quadratic_radius_path.exists():
        radii = quadratic_radius_replay()
        assert radii == read_json(quadratic_radius_path)
        quadratic_radius_count = len(radii)
    asymmetry_path = RESULTS / "cyclic_asymmetry_20261209.jsonl"
    asymmetry_count = replay_cyclic_asymmetry(asymmetry_path, lambda: False) if asymmetry_path.exists() else 0
    near_skew_projection_count = 0
    if near_skew_projection_path.exists():
        projection = near_skew_projection()
        assert projection == read_json(near_skew_projection_path)
        near_skew_projection_count = len(projection["quotient_projections"])
    resumed_projection_count = 0
    if resumed_projection_path.exists():
        projections = resumed_projection_replay()
        assert projections == read_json(resumed_projection_path)
        resumed_projection_count = len(projections)
    three_pair_count = 0
    if three_pair_path.exists():
        projections = three_pair_replay()
        assert projections == read_json(three_pair_path)
        three_pair_count = projections["orbits"]
    three_pair_2876 = 0
    if three_pair_quotients.exists():
        quotients = replay_three_pair_quotients(three_pair_quotients)
        three_pair_2876 = quotients["excluded_by_quotient"] + quotients["previously_excluded_doubling"]
        if three_pair_full.exists():
            outcomes = replay_three_pair_full(three_pair_full)["outcomes"]
            assert sum(outcomes.values()) <= quotients["unresolved"]
            three_pair_2876 += outcomes.get("EXCLUDED_BY_PARITY", 0) + outcomes.get("EXCLUDED", 0)
    four_pair_excluded = {}
    if four_pair_path.exists():
        for order, outcomes in four_pair_replay(four_pair_path)["outcomes"].items():
            four_pair_excluded[order] = sum(count for status, count in outcomes.items() if status.startswith("EXCLUDED"))
        if four_pair_projections.exists():
            projections = four_pair_projection_replay(four_pair_path)
            assert projections == read_json(four_pair_projections)
            four_pair_excluded[3004] += len(projections["cases"])
    four_unit_excluded = {}
    if four_unit_path.exists():
        for order, outcomes in replay_four_unit()["outcomes"].items():
            four_unit_excluded[order] = sum(count for status, count in outcomes.items() if status.startswith("EXCLUDED"))
    single_pair_path = RESULTS / "cyclic_asymmetry_2876_single_pair_20261210.jsonl"
    single_pair_2876 = replay_cyclic_asymmetry(single_pair_path, lambda: False) if single_pair_path.exists() else 0
    three_pair_5892 = replay_three_pair_5892()["excluded"] if three_pair_5892_path.exists() else 0
    for path in RESULTS.glob("aligned_golay_cp_[0-9]*_dec07_attempt[0-9]*.json"):
        receipt = read_json(path)
        if receipt["status"] in {"FEASIBLE", "OPTIMAL"}:
            from search_aligned_golay_cpsat import replay as replay_aligned_solver

            assert replay_aligned_solver(receipt)["full_matrix"] == receipt["full_matrix"], path
    equivariant_t_controls = 0
    if (RESULTS / "kolpakov_equivariant_t_controls_20261210.json").exists():
        from replay_equivariant_t_controls import RECEIPT as equivariant_t_path, study as equivariant_t_study

        controls = equivariant_t_study()
        assert controls == read_json(equivariant_t_path)
        equivariant_t_controls = len(controls)
    for path in RESULTS.glob("equivariant_t_cp_[0-9]*_dec07_attempt[0-9]*.json"):
        receipt = read_json(path)
        if receipt["status"] in {"FEASIBLE", "OPTIMAL"}:
            from search_equivariant_t_cpsat import replay as replay_equivariant_t

            assert replay_equivariant_t(receipt)["full_matrix"] == receipt["full_matrix"], path
    aligned_count = 0
    for evidence in ("aligned_golay_bases_20261210.json", "aligned_golay_bases_extended_20261210.json"):
        evidence_path = RESULTS / evidence
        if evidence_path.exists():
            aligned_count += replay_aligned_bases(evidence_path)
    aligned_border_count = 0
    if aligned_border_path.exists():
        certificate = read_json(aligned_border_path)
        controls = aligned_border_replay(certificate["frame"], certificate["base95"])
        assert controls == certificate["controls"]
        aligned_border_count = len(controls)
    near_symmetric_count = 0
    if near_symmetric_path.exists():
        projections = near_symmetric_replay()
        assert projections == read_json(near_symmetric_path)
        near_symmetric_count = len(projections)
    dyadic_triples_path = RESULTS / "dyadic_257_triple_summary_20261209.json"
    dyadic_triple_count = 0
    if dyadic_triples_path.exists():
        triples = triple_summary(RESULTS)
        assert triples == read_json(dyadic_triples_path)
        dyadic_triple_count = triples["affine_representatives_completed"]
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
        "matveev_5308":{side:exact5308[side] for side in ("rows","columns")},
        "cyclotomic_gram_checks":cyclic,
        "replicated_conference_witnesses":conference_count,
        "direct_inflation_witnesses":direct_count,
        "realified_inflation_witnesses":realified_count,
        "rank_four_corner_extensions":rank_four_count,
        "t_orbit_norm_scopes":t_orbit_count,
        "t_double_point_scopes":t_double_count,
        "t_opposite_point_scopes":t_opposite_count,
        "quadratic_t_edit_bounds":quadratic_radius_count,
        "cyclic_asymmetry_scopes":asymmetry_count,
        "near_skew_3004_quotient_projections":near_skew_projection_count,
        "near_symmetric_3004_excluded_projections": near_symmetric_count,
        "near_skew_resumed_excluded_scopes": resumed_projection_count,
        "near_skew_3004_three_pair_orbits": three_pair_count,
        "near_skew_2876_three_pair_excluded_orbits": three_pair_2876,
        "near_skew_5892_three_pair_excluded_orbits": three_pair_5892,
        "near_skew_four_pair_two_doublings_excluded_orbits": four_pair_excluded,
        "near_skew_four_pair_unit_doubling_excluded_positions": four_unit_excluded,
        "single_unequal_pair_2876_orbits": single_pair_2876,
        "aligned_golay_base_scopes": aligned_count,
        "aligned_golay_width_three_controls": aligned_border_count,
        "equivariant_t_exact_controls": equivariant_t_controls,
        "dyadic_257_triple_scopes":dyadic_triple_count,
        "conference_progressions":len(conferences),
        "direct_inflation_progressions":len(direct),
        "corner_progressions":len(corners),
    }))


if __name__=="__main__":
    main()
