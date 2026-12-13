"""Screen all gaps against one/two-point splices and current progression thresholds."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from pathlib import Path

from reduction import PROVED_STATUSES, prime_power
from research_budget import Budget,add_budget_arguments
from resume_research_queue import load, save, reproduces

ROOT=Path("results")


def require(ok,message):
    if not ok:
        raise ValueError(message)


def layouts(n):
    a=n%512
    for s in range(n//(a-1)+1):
        for d in range((n-s*(a-1))//(a-2)+1):
            t=s*(a-1)+d*(a-2)
            if s+d>1 and (n-t)%512==0:
                yield s,d,t


def analyse(a,s,d,recheck):
    if not s or not d:
        return {"status":"UNKNOWN","case":"pure"}
    groups=[(s-1,2*d-2,3),(s,2*d-2,0)]
    if s>1:
        groups.append((s-2,2*d,2))
    if d>1:
        groups.append((s,2*d-4,4))
    ratios=set()
    counts=[]
    forced_zero=True
    for m,k,h in groups:
        accepted=[]
        for x in range(-m,m+1,2):
            for y in range(-k,k+1,2):
                if recheck:
                    terms=[z for z in range(-h,h+1) if ((a-1)*x+(a//2-1)*y-z)%512==0]
                else:
                    z=((a-1)*x+(a//2-1)*y+256)%512-256
                    terms=[z] if abs(z)<=h else []
                for c in terms:
                    accepted.append((x,y,c))
                    if 2*x+y:forced_zero=False
                    if x!=c:
                        ratios.add(str(Fraction(2*x+y,x-c)))
                    elif 2*x+y:
                        ratios.add("infinite")
        counts.append(len(accepted))
        if h==3 and not any(abs(c)==1 for _,_,c in accepted):
            return {"status":"EXCLUDED","case":"within_cross_block"}
        if h==2:
            single=sorted({(x-c,y+2*c) for x,y,c in accepted})
        if h==3:
            mixed=sorted({(x-c,y+2*c) for x,y,c in accepted})
        if h==0:
            within=sorted({x for x,y,c in accepted})
    record={"overlap_counts":counts,"slopes":sorted(ratios),"status":"UNKNOWN","case":"undetermined"}
    if s>=3:
        record["single_corrected_pairs"]=single
    if forced_zero or (len(ratios)==1 and "infinite" not in ratios):
        k=Fraction(0) if forced_zero else Fraction(next(iter(ratios)))
        w=2-k
        if not w:return record
        h=w*s+2*d
        b=h-w+k*k/w
        e=h-2+2*k*k
        record.update(k=str(k),weight=str(w),single_diagonal=str(b),double_diagonal=str(e))
        if b and e and w*b!=e:
            record.update(status="EXCLUDED",case="weighted_real" if forced_zero else "diagonal_mismatch")
        elif (a,s,d)==(188,6,17):
            cert=load(ROOT/"mixed_splice_188_exclusion_0800_20261213.json")
            audit=load(ROOT/"mixed_splice_188_audit_0800_20261213.json")
            require(cert["rows"]==cert["columns"]=="EXCLUDED" and audit["state"]=="complete"
                    and audit["compatible"]==0,"scalar proof")
            record.update(status="EXCLUDED",case="scalar_corners_188")
        elif (a,s,d)==(268,14,37):
            proof=load(ROOT/"mixed_splice_268_exclusion_0800_20261213.json")
            require(proof["state"]=="complete" and proof["rows"]==proof["columns"]=="EXCLUDED"
                    and proof["total_upper"]<proof["total_lower"],"projection score proof")
            record.update(status="EXCLUDED",case="projection_scores_268")
    if record["status"]=="EXCLUDED" or s<3:
        return record
    # The scalar rows of A-I have norm squared s. Two of three have
    # distance even and hence inner product congruent to s modulo 4.
    possible=[(p,q) for p,q in single if (p-s)%4==0]
    reason=None
    if not possible:
        reason="single_parity"
    elif s>=5 and all(abs(q)==2*d+4 and ((p if q>0 else -p)*2 < -s)
                      for p,q in possible):
        reason="parallel_double_rows"
    elif all(abs(p)==s and ((q if p>0 else -q)+4)*2 < -2*d
             for p,q in possible):
        reason="parallel_single_rows"
    elif (s%4==0 and all(x%4==0 for x in within) and all(q==0 for p,q in single)):
        # Within one double block the two scalar projections have even
        # mutual distance, so exactly one corrected cross inner product
        # per scalar row is 2 modulo 4.
        large=[abs(q)-6 for p,q in mixed if p%4==2]
        if not large or 2*min(large)-2*d>4:
            reason="cross_triangle"
            record.update(mixed_corrected_pairs=mixed,within=within)
    if reason:
        record.update(status="EXCLUDED",case=reason)
    return record


def check(budget,recheck):
    budget.check(force=True)
    with (ROOT/"gap_report.csv").open(encoding="utf8",newline="") as f:
        entries={int(row["order"]):row for row in csv.DictReader(f)}
    ledger=load(ROOT/"mod512_research_ledger.json")
    gaps=sorted(n for n in entries if entries[n]["status"] not in PROVED_STATUSES)
    result=[]
    counts=Counter()
    profiles={}
    for n in gaps:
        budget.check()
        a=n%512
        spec=next(row for row in ledger["rows"] if row["residue"]==a)
        if a not in profiles:
            profiles[a]={"residue":a,"orders":[z for z in gaps if z%512==a],
                "selected":spec["selected"]["method"],"threshold":spec["selected"]["T"],
                "recorded_alternatives":[[c["method"],c["T"]] for c in spec["candidates"]]}
        require(all(c["T"]>n for c in spec["candidates"]),"earlier catalogued threshold")
        cases=[]
        # Independently iterate by total number of seed blocks on replay.
        if recheck:
            values=sorted((p-d,d,t) for p in range(2,n//(a-2)+1) for d in range(p+1)
                          if (t:=p*(a-1)-d)<=n and (n-t)%512==0)
        else:
            values=list(layouts(n))
        for s,d,t in values:
            data=analyse(a,s,d,recheck)
            counts[data["case"]]+=1
            cases.append({"single":s,"double":d,"minimum":t,"additional_steps":(n-t)//512,
                          "rows":data["status"],"columns":data["status"],**data})
        eligible=[z for z in range(a,n,512) if entries[z]["status"] in PROVED_STATUSES]
        result.append({"order":n,"residue":a,"ordinary_paley_I":prime_power(n-1),
                       "ordinary_paley_II":prime_power(n//2-1),"known_lower_seeds":eligible,
                       "nearest_seed":eligible[-1] if eligible else None,"splices":cases})
    require(len(gaps)==ledger["without_mod512_witness_count"] and len(profiles)==64-len(ledger["classes_with_all_bases_locally_proved"]),"baseline changed")
    return {"state":"complete","scope":"ledger candidates and mixed splice arithmetic only",
            "classes":list(profiles.values()),"gaps":result,"layout_counts":dict(counts),
            "layout_total":sum(counts.values())}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output",type=Path)
    action.add_argument("--replay",type=Path)
    add_budget_arguments(parser)
    args=parser.parse_args()
    result=check(Budget(args),bool(args.replay))
    print(result["layout_counts"],flush=True)
    if args.output:
        save(args.output,result)
    elif not reproduces(result,args.replay):
        raise ValueError("residue profile differs")
