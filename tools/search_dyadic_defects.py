"""Enumerate parity-compatible words near a reflection at prime length 257."""

import argparse
import json
from itertools import combinations
from pathlib import Path
from time import monotonic

import numpy as np

from search_dyadic_p257 import P, verify


HALF = (P-1)//2
MASK = (1<<P)-1
SMALL_MASK = (1<<(HALF+1))-1
OFF_DIAGONAL = MASK^1
TARGETS = {5:3004,13:2876}
REPRESENTATIVES = [min(r,P-r) for j in range(HALF) for r in (pow(3,j,P),)]
SQUARED_BASIS = [1]+[(1<<(2*x%P)) | (1<<(-2*x%P)) for x in range(1,HALF+1)]
BASIS = [1]+[(1<<x)|(1<<(P-x)) for x in range(1,HALF+1)]


def rotate(bits, shift):
    return ((bits<<shift) | (bits>>(P-shift))) & MASK


def solve_symmetric(positions, requested):
    """Solve S²+D S = requested+T²+D T over F₂ with S invariant under negation."""
    difference = 0
    for x in positions:
        difference |= BASIS[x]
    rhs = requested
    for x in positions:
        rhs ^= (1<<(2*x%P)) ^ rotate(difference,x)
    rhs &= SMALL_MASK
    columns = [0]*(HALF+1)
    preimages = [0]*(HALF+1)
    kernel = []
    for i,squared in enumerate(SQUARED_BASIS):
        if i:
            value = squared ^ rotate(difference,i) ^ rotate(difference,P-i)
        else:
            value = squared ^ difference
        value &= SMALL_MASK
        preimage = BASIS[i]
        while value:
            pivot = value.bit_length()-1
            if not columns[pivot]:
                columns[pivot],preimages[pivot] = value,preimage
                break
            value ^= columns[pivot]
            preimage ^= preimages[pivot]
        if not value:
            kernel.append(preimage)
    solution = sum(1<<x for x in positions)
    while rhs:
        pivot = rhs.bit_length()-1
        if not columns[pivot]:
            return None,()
        rhs ^= columns[pivot]
        solution ^= preimages[pivot]
    return solution,kernel


def canonical_defects(size):
    if not size:
        yield ()
        return
    for selected in combinations(range(1,HALF),size-1):
        indices = (0,*selected)
        if all(indices<=tuple(sorted((i-shift)%HALF for i in indices)) for shift in selected):
            yield tuple(REPRESENTATIVES[i] for i in indices)


def candidate_supports(solution,kernel):
    yield solution
    for i in range(1,1<<len(kernel)):
        solution ^= kernel[(i&-i).bit_length()-1]
        yield solution


def search(size, near_skew, stop_file, seconds, previous):
    assert solve_symmetric((),OFF_DIAGONAL)==(OFF_DIAGONAL,[])
    simple,kernel = solve_symmetric((1,),1)
    if simple is None or not any(a==2 for a in candidate_supports(simple,kernel)):
        raise ValueError("the single-support parity control did not reproduce")
    result = previous or {"size":size,"near_skew":near_skew,"examined":0,"consistent_parity":0,
                          "balanced_candidates":0,"verified":{}}
    if result["size"]!=size or bool(result.get("near_skew"))!=near_skew:
        raise ValueError("the checkpoint has a different reflection defect count")
    deadline = monotonic()+seconds
    for i,positions in enumerate(canonical_defects(size)):
        if i<result["examined"]:
            continue
        if monotonic()>=deadline or (stop_file is not None and stop_file.exists()):
            return {**result,"status":"UNKNOWN"}
        mismatches = tuple(sorted(set(range(1,HALF+1))-set(positions))) if near_skew else positions
        solution,kernel = solve_symmetric(mismatches,OFF_DIAGONAL)
        result["examined"] = i+1
        if solution is None:
            continue
        result["consistent_parity"] += 1
        if len(kernel)>16:
            raise ValueError("the parity kernel exceeds the bound from the irreducible factors")
        for negative in candidate_supports(solution,kernel):
            if negative.bit_count()!=HALF:
                continue
            result["balanced_candidates"] += 1
            residue = (negative&rotate(negative,1)).bit_count()%32
            if residue not in TARGETS or str(TARGETS[residue]) in result["verified"]:
                continue
            if any((negative&rotate(negative,s)).bit_count()%32 != residue for s in range(2,HALF+1)):
                continue
            order = TARGETS[residue]
            seed_order = order-8*(P-1)
            words = np.ones((3,P),dtype=np.int8)
            negative_positions = [j for j in range(P) if negative>>j&1]
            words[0,negative_positions] = -1
            words[1,1:] = -1
            result["verified"][str(order)] = {
                "order":order,"seed_order":seed_order,"negative_positions":negative_positions,
                "intersection_mod32":residue,**verify(order,seed_order,words),
            }
    return {**result,"status":"COMPLETE"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--size",type=int,choices=range(6),required=True)
    parser.add_argument("--near-skew",action="store_true")
    parser.add_argument("--seconds",type=float,default=2400)
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    previous = json.loads(args.output.read_bytes()) if args.resume and args.output.exists() else None
    result = search(args.size,args.near_skew,args.stop_file,args.seconds,previous)
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k!="verified"} | {"verified":list(result["verified"])}),flush=True)


if __name__=="__main__":
    main()
