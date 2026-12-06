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


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_rows(ledger, bases, marks):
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
        if method=="marked_progression_cover":
            period=r["period"]
            phase_seeds={int(k):v for k,v in r["phase_seeds"].items()}
            expected={n%period for n in range(a,a+period,512)}
            assert set(phase_seeds)==expected
            assert all(h%period==p and (h,period) in marks for p,h in phase_seeds.items())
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
            if r["method"]=="marked_progression_cover" and n>=r["T"]:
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


def main():
    ledger=read_json(RESULTS/"mod512_research_ledger.json")
    with (RESULTS/"gap_report.csv").open(encoding="utf-8",newline="") as stream:
        records=list(csv.DictReader(stream))
    bases={int(record["order"]):record for record in records}
    assert list(bases)==sorted(bases) and len(records)==len(bases)
    mark_file=RESULTS/"marked_progressions.json"
    marks={(case["seed_order"],case["step"]) for case in read_json(mark_file)} if mark_file.exists() else set()
    closed,minimum=check_rows(ledger,bases,marks)
    for path in (*Path(".").glob("*.md"), INPUTS/"README.md"):
        for target in re.findall(r"\]\(([^()]+)\)",path.read_text(encoding="utf-8")):
            if not target.startswith(("http://","https://","#")):
                assert (path.parent/target.split("#")[0]).exists(), (path,target)
    checked,downloadable=check_sources()
    print(json.dumps({
        "finite_bases":len(bases),"without_witness":ledger["without_mod512_witness_count"],
        "complete_residues":closed, "smallest_gap":minimum,
        "source_hashes_checked":checked,"optional_rasters_available_by_download":downloadable,
    }))


if __name__=="__main__":
    main()
