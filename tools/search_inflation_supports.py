"""Search low-rank 513-cell inflations with a pair of distinguished inner points."""

import argparse
import json
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from search_2876 import group_tables, square_f27
from search_fibre_2876 import congruence, verify_words
from search_split_fibre import inner_data, watch


OUTER, INNER, P = 19, 27, 513
CLASSES = 5


def data():
    plus,inverse = group_tables((3,3,3))
    squares = {square_f27(y) for y in range(1,INNER)}
    labels = np.asarray([0]+[1 if y in squares else 2 for y in range(1,INNER)])
    labels[[1,int(inverse[1])]] = [3,4]
    shifts = {}
    for s in range(INNER):
        counts = np.bincount(CLASSES*labels+labels[plus[s]],minlength=CLASSES**2)
        shifts.setdefault(tuple(counts),s)
    return labels,shifts


def model_for(order,rank,labels,shifts):
    model = cp_model.CpModel()
    seed = order-rank*(P-1)
    classes = int(labels.max()) + 1
    populations = np.bincount(labels)
    words,weights,pairs = [],[],[]
    for r in range(rank):
        word = [model.new_bool_var(f"word_{r}_{x}_{j}") for x in range(OUTER) for j in range(classes)]
        words.append(word)
        k = model.new_int_var(0,P//128,f"support_size_{r}")
        model.add(sum(int(populations[i%classes])*v for i,v in enumerate(word))==128*k)
        weights.append(k)
        sequence = []
        for x in range(OUTER):
            index = model.new_int_var(0,(1<<classes)-1,f"fibre_type_{r}_{x}")
            model.add(index==sum((1<<j)*word[x*classes+j] for j in range(classes)))
            sequence.append(index)
        model.add_min_equality(sequence[0],sequence)
        both = {(i,i):v for i,v in enumerate(word)}
        for i,j in combinations(range(len(word)),2):
            z = model.new_bool_var(f"overlap_{r}_{i}_{j}")
            model.add_implication(z,word[i])
            model.add_implication(z,word[j])
            model.add_bool_or([word[i].Not(),word[j].Not(),z])
            both[i,j] = z
        pairs.append(both)
    for a,b in zip(weights,weights[1:]):
        model.add(a<=b)
    model.add(sum(weights)==2*model.new_int_var(0,rank*(P//128)//2,"line_sum_parity"))
    target = (rank-seed-rank*P)//4
    for s in range(OUTER//2+1):
        for counts,t in shifts.items():
            if s==0 and t==0:
                continue
            coefficients = Counter()
            for x in range(OUTER):
                for a,b in product(range(classes),repeat=2):
                    if counts[classes*a+b]:
                        i,j = classes*x+a,classes*((x+s)%OUTER)+b
                        coefficients[min(i,j),max(i,j)] += int(counts[classes*a+b])
            overlap = sum(c*p[key] for p in pairs for key,c in coefficients.items())
            congruence(model,overlap,target,rank*P,f"overlap_{s}_{t}",128)
    return model,words,seed


def expand(support,labels):
    negatives = np.asarray(support,dtype=np.int8).reshape(-1,OUTER,int(labels.max())+1)
    return (1-2*negatives[:,:,labels]).reshape(len(negatives),P)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank",type=int,choices=(2,4),default=2)
    parser.add_argument("--order",type=int,choices=(2876,2956,3004),default=2956)
    parser.add_argument("--control",action="store_true")
    parser.add_argument("--seconds",type=float,default=2100)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--random-seed",type=int,default=2956)
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    rank = args.rank
    order = (1052 if rank==2 else 2620) if args.control else args.order
    labels,shifts = data()
    model,words,seed = model_for(order,rank,labels,shifts)
    if args.control:
        ref = Path(f"results/split_fibre_{'rank2_1052' if rank==2 else '2620'}_control.json")
        original = inner_data()[json.loads(ref.read_bytes())["types"]]
        representatives = [int(np.flatnonzero(labels==i)[0]) for i in range(CLASSES)]
        indicators = original[:,:,representatives]<0
        for i in range(CLASSES):
            if not np.all((original[:,:,labels==i]<0)==indicators[:,:,i,None]):
                raise ValueError("the old control is outside the refined orbit partition")
        ordered = sorted(indicators,key=lambda a:int(np.sum(a*np.bincount(labels)[None,:])))
        for variables,table in zip(words,ordered,strict=True):
            weights = table @ (1<<np.arange(CLASSES))
            line = np.roll(table,-int(np.argmin(weights)),axis=0).ravel()
            for v,value in zip(variables,line,strict=True):
                model.add(v==int(value))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.num_search_workers = args.workers
    solver.parameters.random_seed = args.random_seed
    finished = Event()
    if args.stop_file is not None:
        Thread(target=watch,args=(args.stop_file,solver,finished),daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        finished.set()
    if status==cp_model.MODEL_INVALID or (args.control and status!=cp_model.OPTIMAL):
        raise ValueError(f"inflation support model or control failed: {solver.status_name(status)} {model.validate()}")
    result = {"order":order,"rank":rank,"seed_order":seed,"group":[19,3,3,3],
              "status":solver.status_name(status),"seconds_limit":args.seconds,
              "elapsed_seconds":solver.wall_time,"conflicts":solver.num_conflicts}
    if status in (cp_model.FEASIBLE,cp_model.OPTIMAL):
        support = [[solver.value(v) for v in word] for word in words]
        result.update(negative_fibre_indicators=support,**verify_words(expand(support,labels),order,seed))
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ("negative_fibre_indicators","full_matrix")}),flush=True)


if __name__=="__main__":
    main()
