"""Search rank-eight dyadic inflations on prime-order 257 multiplier orbits."""

import argparse
import json
from itertools import combinations
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, inflate, paley_skew_prime, prescribed_corner, read_math74_matrix
from reduction import prime_power
from replay_small_exact import fetch
from search_2876 import coset_labels, group_tables
from search_3004 import skew_double
from search_fibre_2876 import congruence
from search_split_fibre import watch


P = 257
RANK = 8
WEIGHTS = (4,3,1)


def make_model(order,index):
    seed_order = order-RANK*(P-1)
    target = RANK-seed_order
    labels = coset_labels(P,3,index)
    orbit_sizes = np.bincount(labels)
    plus,inverse = group_tables((P,))
    if not np.array_equal(labels,labels[inverse]):
        raise ValueError("inversion must preserve the displayed orbits")
    part_count = len(orbit_sizes)
    model = cp_model.CpModel()
    words, sizes, squares, flags, pairs = [], [], [], [], []
    for w in range(3):
        word = [model.new_bool_var(f"neg_{w}_{i}") for i in range(part_count)]
        words.append(word)
        size = model.new_int_var(0,P,f"negative_population_{w}")
        model.add(size==sum(int(s)*b for s,b in zip(orbit_sizes,word,strict=True)))
        square = model.new_int_var(1,P**2,f"word_sum_squared_{w}")
        flag = model.new_bool_var(f"line_sum_flag_{w}")
        model.add_allowed_assignments([size,square,flag],[(b,(P-2*b)**2,1-b//128%2) for b in (0,128,256)])
        sizes.append(size)
        squares.append(square)
        flags.append(flag)
        both = {(i,i):b for i,b in enumerate(word)}
        for i,j in combinations(range(part_count),2):
            z = model.new_bool_var(f"overlap_{w}_{i}_{j}")
            model.add_implication(z,word[i])
            model.add_implication(z,word[j])
            model.add_bool_or([word[i].Not(),word[j].Not(),z])
            both[i,j] = z
        pairs.append(both)
    model.add(flags[1]==flags[2])
    total_size = sum(c*b for c,b in zip(WEIGHTS,sizes,strict=True))
    total_square = sum(c*s for c,s in zip(WEIGHTS,squares,strict=True))
    congruence(model,total_square,RANK*P+(P-1)*target,RANK*P**2,"sum_of_weighted_squares",1024)
    for part in range(1,part_count):
        u = int(np.flatnonzero(labels==part)[0])
        shifted = labels[plus[u]]
        counts = np.bincount(part_count*np.minimum(labels,shifted)+np.maximum(labels,shifted),
                             minlength=part_count**2).reshape(part_count,part_count)
        overlap = sum(weight*int(counts[i,j])*both[i,j]
                      for weight,both in zip(WEIGHTS,pairs,strict=True)
                      for i,j in both if counts[i,j])
        model.add(overlap<=total_size)
        congruence(model,overlap-total_size,(target-RANK*P)//4,RANK*P,f"paf_{part}",128)
    return model,words,labels,seed_order


def verify(order,seed_order,words):
    plus,inverse = group_tables((P,))
    paf = (words[:,None,:]*words[:,plus]).sum(axis=2)
    combined = np.asarray(WEIGHTS)@paf
    sums = words.sum(axis=1)
    if (not np.array_equal(words[1:],words[1:,inverse]) or np.any(sums%256!=1)
            or sums[1]%512!=sums[2]%512 or combined[0]!=RANK*P
            or np.any((combined[1:]-(RANK-seed_order))%512)):
        raise ValueError("the words do not satisfy the dyadic orthogonality conditions")
    small = skew_double(skew_double(np.ones((1,1),dtype=np.int8)))
    identity = np.eye(len(small),dtype=np.int8)
    skew = small-identity
    corner = skew_double(small)
    if seed_order==16:
        seed = np.kron(np.array([[1,1],[1,-1]],dtype=np.int8),corner)
        source = "Sylvester product with the order-eight skew Hadamard"
    elif prime_power(seed_order-1)==(seed_order-1,1):
        seed = paley_skew_prime(seed_order-1)
        source = f"Paley I over GF({seed_order-1})"
    else:
        directory = Path("data/sources/math74")
        directory.mkdir(parents=True,exist_ok=True)
        image,source = fetch(seed_order,directory)
        seed,_ = read_math74_matrix(image,seed_order)
    if any(s["gcd"] for k,s in check_matrix(seed).items() if k in ("rows","columns")):
        raise ValueError("the seed does not pass exact Gram verification")
    seed,selected = prescribed_corner(seed,corner)
    w,v,z = words[:,plus[inverse]]
    patch = np.block([
        [np.kron(small,w),np.kron(skew,v)+np.kron(identity,z)],
        [np.kron(skew,v)-np.kron(identity,z),np.kron(small.T,w.T)],
    ])
    full = check_matrix(inflate(seed,patch,P,RANK))
    if full["order"]!=order or not all(full[k]["mod512"] for k in ("rows","columns")):
        raise ValueError("assembled dyadic matrix failed its full Gram checks")
    return {"word_sums":sums.tolist(),"seed_source":source,"seed_corner":selected,"full_matrix":full}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order",type=int,choices=(2876,2956,3004),default=3004)
    parser.add_argument("--index",type=int,choices=(16,32,64),default=16)
    parser.add_argument("--control",action="store_true")
    parser.add_argument("--seconds",type=float,default=1800)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--random-seed",type=int,default=3004)
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--replay",type=Path)
    args = parser.parse_args()
    if args.replay:
        record = json.loads(args.replay.read_bytes())
        labels = coset_labels(P,3,record["coset_index"])
        words = 1-2*np.asarray(record["negative_orbit_indicators"],dtype=np.int8)[:,labels]
        report = verify(record["order"],record["seed_order"],words)
        if report["full_matrix"]!=record["full_matrix"]:
            raise ValueError("replay did not reproduce the recorded matrix")
        print(json.dumps(report))
        return
    if args.output is None:
        parser.error("--output is required for a search")
    order = 2064 if args.control else args.order
    model,words,labels,seed = make_model(order,args.index)
    if args.control:
        for w,line in enumerate(words):
            for i,bit in enumerate(line):
                model.add(bit==int(w==0 and i>0))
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
        raise ValueError(f"dyadic support model or control failed: {solver.status_name(status)}")
    result = {"order":order,"seed_order":seed,"group_order":P,"rank":RANK,"coset_index":args.index,
              "status":solver.status_name(status),"elapsed_seconds":solver.wall_time,"seconds_limit":args.seconds,
              "conflicts":solver.num_conflicts,"workers":args.workers,"random_seed":args.random_seed}
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        indicators = [[solver.value(v) for v in line] for line in words]
        signs = 1-2*np.asarray(indicators,dtype=np.int8)[:,labels]
        result.update(negative_orbit_indicators=indicators,**verify(order,seed,signs))
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ("negative_orbit_indicators","full_matrix")}),flush=True)


if __name__=="__main__":
    main()
