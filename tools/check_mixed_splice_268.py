"""Integer certificate for the (14,37) mixed splice in residue 268."""
import argparse
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path

from research_budget import Budget, add_budget_arguments
from resume_research_queue import save, reproduces


def require(x,msg):
    if not x:
        raise ValueError(msg)


def histograms(replay):
    out={}
    for choices in ((0,2,4),(-1,1,3)):
        if replay:
            triples=set(tuple(sorted(z)) for z in product(choices,repeat=7))
        else:
            triples=combinations_with_replacement(choices,7)
        out[choices]=sorted(triples)
    result=[]
    for a,b in product(*out.values()):
        tot=sum(a)**2+sum(b)**2
        if 25*(sum(x*x for x in a+b)-28)!=3*tot:
            continue
        # Twice the squared signed group sums of f, and the B score.
        f=[[(x+1)%3-1 for x in z] for z in (a,b)]
        require(2*tot%25==0,"nonintegral score")
        nonzero=[sum(x!=0 for x in z) for z in f]
        result.append({"g_even":list(a),"g_odd":list(b),"support":nonzero,
                       "C_contribution":2*sum(sum(z)**2 for z in f),
                       "B_contribution":2*tot//25})
    return result


def check(budget,replay):
    budget.check(force=True)
    terms={}
    for name,m,n,t in [("ss",12,74,2),("sd",13,72,3),("dd",14,70,4),("inside",14,72,0)]:
        options=set()
        for x in range(-m,m+1,2):
            for y in range(-n,n+1,2):
                for c in range(-t,t+1):
                    h=x-c
                    k=y+2*c
                    require(((267*x+133*y-c)%512==0)==(3*k==19*h),"linear equivalence")
                    if 3*k==19*h:
                        options.add((h,k))
        require(options=={(-6,-38),(0,0),(6,38)},name)
        terms[name]=sorted(options)
    sizes=[m for m in range(8) if isqrt((8+6*m)*(8+6*(14-m)))**2==(8+6*m)*(8+6*(14-m))]
    require(sizes==[2,7] and isqrt(20)**2!=20,"multiplicities")
    rows=histograms(replay)
    scores=set()
    for a,b in product(rows,repeat=2):
        for u in (b["support"],b["support"][::-1]):
            if all(i+j==7 for i,j in zip(a["support"],u,strict=True)):
                scores.add(tuple(a[k]+b[k] for k in ("B_contribution","C_contribution")))
    joint=scores & {(y,x) for x,y in scores}
    special=(196,196)
    require(special in joint,"extreme")
    largest=max(sum(z) for z in joint-{special})
    lower=2*(14*74+2*7*6*34)
    cap=sum(special)+36*largest
    require(lower>cap,"energy")
    return {"state":"complete","residue":268,"single":14,"double":37,
            "scope":"mixed splice only","rows":"EXCLUDED","columns":"EXCLUDED",
            "corrected_pairs":terms,"square_determinant_sizes":sizes,
            "histogram_count":len(rows),"histograms":rows,"joint_scores":sorted(joint),
            "ordinary_maximum":largest,"total_lower":lower,"total_upper":cap}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output",type=Path)
    action.add_argument("--replay",type=Path)
    add_budget_arguments(parser)
    args=parser.parse_args()
    result=check(Budget(args),bool(args.replay))
    print(result["histogram_count"],result["joint_scores"],result["total_lower"],result["total_upper"])
    if args.output:
        save(args.output,result)
    elif not reproduces(result,args.replay):
        raise ValueError("histogram proof differs")
