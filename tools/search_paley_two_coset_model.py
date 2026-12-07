"""Solve paired Paley-II inflation equations directly on multiplier-orbit supports."""

import argparse
import json
from itertools import combinations
from math import gcd, lcm, prod
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from search_2876 import group_tables
from search_paley_two_rank4 import build, labels_for
from search_split_fibre import watch


FIELDS = {641:{2572:5,2876:157,2956:197,3076:257},385:{2052:257,2956:709,3004:733}}


def divisible(model, expr, residue, modulus, lower, upper, name):
    remainder = residue % modulus
    left = (lower-remainder+modulus-1)//modulus
    right = (upper-remainder)//modulus
    factor = model.new_int_var(left,right,name)
    model.add(expr == modulus*factor+remainder)


def model_for(order,group,indices):
    p=prod(group)
    q=FIELDS[p][order]
    labels=labels_for(group,indices)
    plus,inverse=group_tables(group)
    lengths=np.bincount(labels)
    parts=len(lengths)
    n=order-4*(p-1)
    target=4-n
    model=cp_model.CpModel()
    choices=[]
    weights=[]
    squares=[]
    quad=[]
    orbit_divisor=gcd(*map(int,lengths[1:]))
    for r in range(4):
        sign=[model.new_bool_var(f"word_{r}_orbit_{i}") for i in range(parts)]
        if orbit_divisor%2==0:
            model.add(sign[0]==0)
        w=model.new_int_var(0,p//128,f"negative_count_{r}")
        model.add(sum(int(d)*v for d,v in zip(lengths,sign,strict=True))==128*w)
        s=model.new_int_var(1,p*p,f"squared_row_sum_{r}")
        model.add_allowed_assignments([w,s],[(k,(p-256*k)**2) for k in range(p//128+1)])
        choices.append(sign)
        weights.append(w)
        squares.append(s)
        both={(i,i):sign[i] for i in range(parts)}
        for i,j in combinations(range(parts),2):
            v=model.new_bool_var(f"both_negative_{r}_{i}_{j}")
            model.add_implication(v,sign[i])
            model.add_implication(v,sign[j])
            model.add_bool_or([sign[i].Not(),sign[j].Not(),v])
            both[i,j]=v
        quad.append(both)
    for a,b in zip(weights,weights[1:]):
        model.add(a <= b)
    model.add(sum(weights)==1+2*model.new_int_var(0,2*(p//128),"sum_parity"))
    if order == 3004 and group == (5, 7, 11) and indices[0] == 1:
        # For F5 index one, the squared norm of the difference between the
        # zero and nonzero slices is 111 modulo 128. The bound is 308, and
        # the exact square-sum obstruction in the search notes excludes 111.
        slice_orbits = parts // 2
        differences = []
        for sign, both, weight in zip(choices, quad, weights, strict=True):
            model.add_linear_constraint(weight, 1, 2)
            for i in range(slice_orbits):
                j = i + slice_orbits
                differences.append(int(lengths[i]) * (sign[i] + sign[j] - 2 * both[i, j]))
        model.add(sum(differences) == 239)
    # A common scalar multiplication may move a nonzero support coset
    # of the first word to coset one.
    if len(group)==1:
        model.add(weights[0]<= (p//128)*choices[0][1])
    overlap_target = (target-4*p)//4
    triples = {}
    if overlap_target%2 and np.array_equal(labels,labels[inverse]):
        # For symmetric supports the parity of their overlap at u is the
        # support indicator at u/2, since all other paired terms cancel.
        for c in range(1,parts):
            signs = [word[c] for word in choices]
            triple = model.new_bool_var(f"three_negative_{c}")
            model.add(sum(signs)==1+2*triple)
            model.add_bool_xor(signs)
            triples[c] = triple
        locations = np.arange(p)
        halves = np.argsort(plus[locations,locations])
    divisible(model,sum(squares),4*p+(p-1)*target,512*lcm(2,orbit_divisor),
              4,4*p*p,"sum_over_all_nonzero_orbits")
    for c in range(1,parts):
        shift=int(np.flatnonzero(labels==c)[0])
        shifted=labels[plus[shift]]
        coeff=np.bincount((np.minimum(labels,shifted)*parts+np.maximum(labels,shifted)),
                          minlength=parts*parts).reshape(parts,parts)
        if triples:
            center = int(labels[halves[shift]])
            coeff[center,center] -= 1
            if np.any(coeff%2):
                raise ValueError("a paired symmetric overlap has an additional odd coefficient")
            coeff //= 2
            terms = [(int(coeff[i,j]),v) for word in quad for (i,j),v in word.items() if coeff[i,j]]
            terms.append((1,triples[center]))
            remainder = (overlap_target-1)//2
            divisible(model,sum(k*v for k,v in terms),remainder,64,0,2*p,f"paired_support_correlation_{c}")
            parity = [v for k,v in terms if k%2]
            if remainder%2==0:
                parity[0] = parity[0].Not()
            model.add_bool_xor(parity)
        else:
            dot=sum(int(coeff[i,j])*variable for word in quad for (i,j),variable in word.items() if coeff[i,j])
            divisible(model,dot,overlap_target,128,0,4*p,f"support_correlation_{c}")
    return model,choices,labels,q


def partition_model(order,index):
    """One positive sign per nonzero position reduces the model to color equality."""
    p = 641
    q = FIELDS[p][order]
    labels = labels_for((p,),(index,))
    plus,inverse = group_tables((p,))
    if not np.array_equal(labels,labels[inverse]):
        raise ValueError("the partition requires symmetric multiplier supports")
    part_count = len(np.bincount(labels))
    orbit_length = (p-1)//index
    model = cp_model.CpModel()
    colors = [model.new_int_var(0,3,f"color_{i}") for i in range(1,part_count)]
    model.add(colors[0]==0)
    counts = []
    for color in range(4):
        belongs = [model.new_bool_var(f"in_{color}_{i}") for i in range(1,part_count)]
        for variable,flag in zip(colors,belongs,strict=True):
            model.add(variable==color).only_enforce_if(flag)
            model.add(variable!=color).only_enforce_if(flag.Not())
        count = model.new_int_var(0,(p-1)//128,f"size_{color}")
        model.add(orbit_length*sum(belongs)==128*count)
        if counts:
            model.add(counts[-1]>=count)
        counts.append(count)
    same = {}
    for i,j in combinations(range(1,part_count),2):
        equals = model.new_bool_var(f"same_color_{i}_{j}")
        model.add(colors[i-1]==colors[j-1]).only_enforce_if(equals)
        model.add(colors[i-1]!=colors[j-1]).only_enforce_if(equals.Not())
        same[i,j] = equals
    target = (4-2*(q+1)-4*p)//4-2*(p-2)
    if target%2!=1:
        raise ValueError("a symmetric color partition must have odd overlap at nonzero shifts")
    for c in range(1,part_count):
        shift = int(np.flatnonzero(labels==c)[0])
        moved = labels[plus[shift]]
        pairs = np.minimum(labels,moved)*part_count+np.maximum(labels,moved)
        coef = np.bincount(pairs,minlength=part_count**2).reshape(part_count,part_count)
        constant = int(np.trace(coef[1:,1:]))
        if constant%2!=1 or any(coef[i,j]%2 for i,j in same):
            raise ValueError("reflection pairing failed for the orbit partition")
        terms = [(int(coef[i,j]//2),flag) for (i,j),flag in same.items() if coef[i,j]]
        half_target = (target-constant)//2
        divisible(model,sum(k*v for k,v in terms),half_target,64,0,(p-1)//2,f"partition_paf_{c}")
        parity = [v for k,v in terms if k%2]
        if parity:
            if half_target%2==0:
                parity[0] = parity[0].Not()
            model.add_bool_xor(parity)
        elif half_target%2:
            model.add_bool_or([])
    return model,colors,labels,q


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order",type=int,choices=(2052,2876,2956,3004,3076),default=2876)
    parser.add_argument("--index",type=int,choices=(20,40,80),default=20)
    parser.add_argument("--indices",type=int,nargs=3,metavar=("F5","F7","F11"))
    parser.add_argument("--partition",action="store_true")
    parser.add_argument("--seconds",type=float,default=1200)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--random-seed",type=int,default=2876)
    parser.add_argument("--control",action="store_true")
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    group = (641,) if args.indices is None else (5,7,11)
    indices = (args.index,) if args.indices is None else tuple(args.indices)
    p = prod(group)
    n = (2572 if args.partition else 3076 if p==641 else 2052) if args.control else args.order
    if n not in FIELDS[p] or any(i<1 or (q-1)%i for q,i in zip(group,indices,strict=True)):
        parser.error("the order and coset indices must fit the selected Paley-II seed and group")
    if args.partition:
        if p!=641 or n not in (2572,2956):
            parser.error("the partition search applies to 2956 and its 2572-order control on group 641")
        model,colors,labels,q = partition_model(n,args.index)
        if args.control:
            for color in colors:
                model.add(color==0)
    else:
        model,choices,labels,q = model_for(n,group,indices)
    if args.control and not args.partition:
        for r,row in enumerate(choices):
            for k,sign in enumerate(row):
                model.add(sign==int(r==3 and k>0))
    solver=cp_model.CpSolver()
    solver.parameters.num_search_workers=args.workers
    solver.parameters.max_time_in_seconds=args.seconds
    solver.parameters.random_seed=args.random_seed
    finished=Event()
    if args.stop_file:
        Thread(target=watch,args=(args.stop_file,solver,finished),daemon=True).start()
    try:
        status=solver.solve(model)
    finally:
        finished.set()
    result={"order":n,"seed_field":q,"group_order":p,"group":list(group),"coset_indices":list(indices),
            "status":solver.status_name(status),"elapsed_seconds":solver.wall_time,
            "conflicts":solver.num_conflicts,"branches":solver.num_branches,
            "seconds_limit":args.seconds,"workers":args.workers,"random_seed":args.random_seed,
            "partition":args.partition}
    if len(group)==1:
        result["coset_index"] = args.index
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        if args.partition:
            assignment = [solver.value(color) for color in colors]
            indicators = [[0]+[int(color!=r) for color in assignment] for r in range(4)]
        else:
            indicators = [[solver.value(sign) for sign in row] for row in choices]
        words = 1-2*np.asarray(indicators,dtype=np.int8)[:,labels]
        result.update(negative_orbit_indicators=indicators,**build(n,q,group,words))
    elif args.control or status==cp_model.MODEL_INVALID:
        raise ValueError(f"invalid coset model or positive control: {solver.status_name(status)}")
    temp=args.output.with_suffix(".tmp")
    temp.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temp.replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k!="full_matrix"}),flush=True)


if __name__=="__main__":
    main()
