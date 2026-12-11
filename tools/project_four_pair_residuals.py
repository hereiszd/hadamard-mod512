"""Finish four-pair cyclic scopes using bounded modular quotient roots."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import monotonic
import json

import numpy as np

from check_near_skew_3004_projection import binary_mask, circular_product, eliminate, skew_vector, solutions
from research_budget import Budget, add_budget_arguments
from resume_research_queue import load, save


def columns_selected(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def allowed_corrections(root, g0, bounds, scale, columns, target, system, limit):
    new_modulus = 4*scale
    residues = g0+2*root
    lower = np.abs((residues+2*scale)%new_modulus-2*scale)<=bounds
    upper = np.abs(residues%new_modulus-2*scale)<=bounds
    if not np.all(lower | upper):
        return []
    fixed = binary_mask(~lower)
    free = binary_mask(lower & upper)
    for j in columns_selected(fixed):
        target ^= columns[j]
    axes, pivots = system(free)
    out = []
    for correction in solutions(target,pivots,limit):
        lifted = sum(1 << axes[i] for i in columns_selected(correction))
        out.append(lifted | fixed)
    return out


def bounded_project(divisor, order, points, limit, budget):
    fibre, residue = divmod(order-1,divisor)
    if residue:
        raise ValueError("the divisor does not give a quotient")
    h = np.zeros(divisor,dtype=np.int64)
    capacity = np.full(divisor,fibre,dtype=np.int64)
    for i,sign in points:
        h[i] += sign
        capacity[i] -= 1
    target = circular_product(h,h)+fibre
    target[0] -= order
    half = divisor//2
    positive = slice(1,half+1)
    g0 = np.zeros(divisor,dtype=np.int64)
    g0[positive] = capacity[positive]%2
    g0[half+1:] = -g0[positive][::-1]
    remainder = target-circular_product(g0,g0)
    if np.any(remainder%4):
        return {"quotient":divisor,"status":"EXCLUDED","reason":"modulo 4","roots":0}
    left = remainder//4
    linear = [binary_mask(np.roll(g0,i)-np.roll(g0,-i)) for i in range(1,half+1)]
    quadratic = [c ^ (1 << (2*i%divisor)) ^ (1 << (-2*i%divisor)) for i,c in enumerate(linear,1)]

    @lru_cache(maxsize=2048)
    def system(is_linear, mask):
        axes = list(columns_selected(mask))
        equations = linear if is_linear else quadratic
        return axes,eliminate([equations[i] for i in axes])

    roots = [np.zeros(divisor,dtype=np.int64)]
    counts = []
    try:
        for level in range(7):
            if not roots:
                break
            scale = 1 << level
            next_roots = []
            columns = linear if level else quadratic
            for i,root in enumerate(roots):
                if i%64==0:
                    budget.check()
                error = left-circular_product(root,g0)-circular_product(root,root)
                if np.any(error%scale):
                    raise ValueError("a partial root failed its preceding square congruence")
                wanted = binary_mask(error//scale)
                for delta in allowed_corrections(root[positive],g0[positive],capacity[positive],scale,
                                                  columns,wanted,lambda x:system(bool(level),x),
                                                  limit-len(next_roots)):
                    next_roots.append(root+scale*skew_vector(delta,divisor))
            roots = next_roots
            counts.append(len(roots))
    except OverflowError:
        return {"quotient":divisor,"status":"UNKNOWN","reason":"root limit","roots_by_level":counts}
    for r in roots:
        v = g0+2*r
        if np.any((circular_product(v,v)-target)%512) or np.any(np.abs((v+128)%256-128)>capacity):
            raise ValueError("the final projected root failed its square or coefficient bounds")
    return {"quotient":divisor,"status":"UNDECIDED" if roots else "EXCLUDED","roots":len(roots),
            "roots_by_level":counts}


def source_scopes(paths):
    seen = set()
    for path in paths:
        lines = path.with_suffix(".jsonl").read_bytes().splitlines()
        for line in lines:
            row = json.loads(line)
            for case in row["residual"]:
                pairs = tuple(case["pairs"])
                if case["status"] == "NOT_ENUMERATED" and pairs not in seen:
                    seen.add(pairs)
                    yield pairs,case["parity_dimension"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order",type=int,choices=(2876,3004,5892),required=True)
    parser.add_argument("--inputs",type=Path,nargs="+",required=True)
    parser.add_argument("--quotients",type=int,nargs="+",required=True)
    parser.add_argument("--root-limit",type=int,default=4096)
    parser.add_argument("--output",type=Path,required=True)
    add_budget_arguments(parser)
    args=parser.parse_args()
    budget=Budget(args)
    head={"order":args.order,"inputs":[p.as_posix() for p in args.inputs],"quotients":args.quotients,
          "root_limit":args.root_limit}
    remaining=list(source_scopes(args.inputs))
    result={**head,"state":"running","finished":[],"scopes":len(remaining),"active":None}
    if args.output.exists():
        previous=load(args.output)
        if any(previous[k]!=v for k,v in head.items()):
            parser.error("the saved parameters differ")
        result["finished"]=previous["finished"]
    done={tuple(x["pairs"]) for x in result["finished"]}

    @lru_cache(maxsize=32768)
    def projection(q, points):
        return bounded_project(q,args.order,points,args.root_limit,budget)

    try:
        budget.check(force=True)
        for i,(pairs,dim) in enumerate(remaining):
            if pairs in done:
                continue
            budget.check(force=i%16==0)
            start=monotonic()
            result["active"]=list(pairs)
            sign_cases=[]
            for positive in combinations(pairs,len(pairs)//2):
                points=[(0,1 if len(pairs)%2 else -1)]
                for t in pairs:
                    sign=1 if t in positive else -1
                    points.extend(((t,sign),(-t,sign)))
                attempts=[]
                for q in args.quotients:
                    budget.check()
                    test=projection(q,tuple(sorted((x%q,sign) for x,sign in points)))
                    attempts.append(test)
                    if test["status"]=="EXCLUDED":
                        break
                sign_cases.append({"positive_pairs":list(positive),"projections":attempts})
            excludes=all(x["projections"][-1]["status"]=="EXCLUDED" for x in sign_cases)
            status="EXCLUDED" if excludes else "UNDECIDED"
            result["finished"].append({"pairs":list(pairs),"parity_dimension":dim,"sign_cases":sign_cases,
                                       "status":status,"rows":status,"columns":status,
                                       "elapsed_seconds":monotonic()-start})
            result["active"]=None
            if (i+1)%8==0:
                save(args.output,result)
                print(json.dumps({"scopes":i+1,**dict(Counter(x["status"] for x in result["finished"]))}),flush=True)
        result["state"]="complete"
    except InterruptedError as error:
        result.update(state="interrupted",stop_reason=str(error))
    save(args.output,result)
    print(json.dumps({"state":result["state"],"scopes":len(result["finished"]),
                      **dict(Counter(x["status"] for x in result["finished"]))}),flush=True)


if __name__=="__main__":
    main()
