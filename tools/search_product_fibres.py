"""Search GS arrays on cyclic products using quadratic-character fibres."""

import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path
from threading import Event, Thread

import numpy as np
from ortools.sat.python import cp_model

from build_controls import check_matrix, gos_array, matrix_packed
from fibre_correlations import SIGNS_SPLIT, TYPES, UNSPLIT, terms
from reduction import prime_power
from replay_marked_progressions import prime_character
from search_2876 import coset_labels, group_tables
from search_fibre_2876 import congruence
from search_paley_two_rank4 import primitive_root
from search_split_fibre import add_square, watch


RANK = 4


def inner_classes(inner, split):
    chi = prime_character(inner)
    labels = np.where(chi>0,1,2)
    labels[0] = 0
    if split:
        labels[1] = 3
    return chi,labels


def fibre_library(inner, check_correlations=True):
    chi,labels = inner_classes(inner,True)
    fibres = np.asarray(SIGNS_SPLIT,dtype=np.int8)[:,labels]
    if not check_correlations:
        return fibres
    t = np.arange(inner)
    features = np.column_stack((
        np.ones(inner, dtype=np.int16),t == 0,chi,chi[(t+1)%inner],chi[(t-1)%inner],
        t == 1,t == inner-1,
    ))
    ordinary = np.ones(inner, dtype=bool)
    ordinary[[0,1,inner-1]] = False
    if set(map(tuple,features[ordinary,2:5])) != set(product((1,-1),repeat=3)):
        raise ValueError("missing character patterns")
    shifts = (t[:,None]+t[None,:])%inner
    character_at_minus_one = -1 if inner%4==3 else 1
    for i,j in product(range(16),repeat=2):
        correlations = np.sum(fibres[i]*fibres[j,shifts],axis=1)
        if not np.array_equal(correlations,features@terms(i,j,inner,character_at_minus_one)):
            raise ValueError("fibre table does not reproduce the periodic correlations")
    return fibres


def opposite_sectors(outer,inner,split,modulus):
    return [n for n in range(RANK*outer+1)
            if (outer*inner-(inner+1)//4*n)%(modulus//4) <= (1+split)*RANK*outer-n]


def restrict_sector(model, variables, allowed, sector):
    if not allowed or (sector is not None and sector not in allowed):
        model.add_bool_or([])
    elif sector is not None:
        model.add(sum(variables)==sector)
    else:
        model.add_linear_expression_in_domain(sum(variables),cp_model.Domain.from_values(allowed))


def model_for(outer, inner, split, modulus, sector):
    model = cp_model.CpModel()
    order = RANK*outer*inner
    domain = tuple(range(16)) if split else tuple(UNSPLIT)
    bounds = (inner,inner+5,2,2,2,4,4)
    coefficients = [[[] for _ in bounds] for _ in range((outer+1)//2)]
    fibre_data = [(i,inner*u+d+e,v,d,e,int(v!=0)) for i,(u,v,d,e) in enumerate(TYPES)]
    pair_data = [(i,j,*terms(i,j,inner)) for i,j in product(domain,repeat=2)]
    same_data = [(i,*terms(i,i,inner)) for i in domain]
    types, v_norms, norms, opposite_classes = [], [], [], []
    for w in range(RANK):
        line = [model.new_int_var_from_domain(cp_model.Domain.from_values(domain),f"f_{w}_{x}")
                for x in range(outer)]
        types.append(line)
        model.add_min_equality(line[0],line)
        if w:
            model.add(types[w-1][0] <= line[0])
        row_sums, vs, ds, es = [], [], [], []
        for x, variable in enumerate(line):
            r = model.new_int_var(-inner,inner,f"r_{w}_{x}")
            v = model.new_int_var(-1,1,f"v_{w}_{x}")
            d = model.new_int_var(-2,2,f"d_{w}_{x}")
            e = model.new_int_var(-2,2,f"e_{w}_{x}")
            opposite = model.new_bool_var(f"opposite_{w}_{x}")
            model.add_allowed_assignments([variable,r,v,d,e,opposite],[fibre_data[i] for i in domain])
            for collection, value in zip((row_sums,vs,ds,es,opposite_classes),
                                         (r,v,d,e,opposite),strict=True):
                collection.append(value)
        v_norms.append(inner*add_square(model,vs,outer,f"sum_v_{w}") +
                       add_square(model,ds,2*outer,f"sum_d_{w}") +
                       add_square(model,es,2*outer,f"sum_e_{w}"))
        norms.append(add_square(model,row_sums,outer*inner,f"word_norm_{w}"))
        for a in range(outer):
            for b in range(a,outer):
                values = [model.new_int_var(-maximum,maximum,f"paf_{w}_{a}_{b}_{i}")
                          for i,maximum in enumerate(bounds)]
                if a==b:
                    model.add_allowed_assignments([line[a],*values],same_data)
                else:
                    model.add_allowed_assignments([line[a],line[b],*values],pair_data)
                x,k,y,z1,z2,d1,d2 = values
                shift = min(b-a,outer-(b-a))
                if b-a > outer//2:
                    values = (x,k,-y,-z2,-z1,d2,d1)
                for bucket,value in zip(coefficients[shift],values,strict=True):
                    bucket.append(value)
    restrict_sector(model,opposite_classes,opposite_sectors(outer,inner,split,modulus),sector)
    x_sum, k_sum = [], []
    for shift,row in enumerate(coefficients):
        x,k,*extras = map(sum,row)
        congruence(model,x,0,order,f"constant_{shift}",modulus)
        # Flipping one ordinary character gives multiples of modulus/2. On the two
        # exceptional shifts, the spike coefficients themselves are multiples of modulus.
        for extra in extras:
            model.add(extra==0)
        if shift:
            congruence(model,k,0,RANK*outer*(inner+5),f"origin_{shift}",modulus)
        else:
            model.add(x+k==order)
        weight = 2 if shift else 1
        x_sum.append(weight*x)
        k_sum.append(weight*k)
    model.add(sum(k_sum)==sum(v_norms))
    model.add(sum(norms)==inner*sum(x_sum)+sum(k_sum))
    return model,types


def support_model(outer, inner, split, modulus, sector, orbit_index=None,
                  support_profile=None, constant_correlation=None):
    """Use negative-sign supports and one Boolean intersection variable per coordinate pair."""
    model = cp_model.CpModel()
    if orbit_index is None:
        _,labels = inner_classes(inner,split)
    else:
        labels = coset_labels(inner,primitive_root(inner),orbit_index)
    classes = int(labels.max())+1
    group_order = outer*inner
    populations = np.bincount(labels)
    transitions = {}
    for shift in range(inner):
        matrix = np.bincount(classes*labels+np.roll(labels,-shift),minlength=classes**2)
        transitions.setdefault(tuple(matrix),shift)
    types, sizes, squares, opposite, pairs, sign_rows = [], [], [], [], [], []
    for w in range(RANK):
        signs = [model.new_bool_var(f"neg_{w}_{x}_{j}") for x in range(outer) for j in range(classes)]
        digits = []
        for x in range(outer):
            local = signs[x*classes:(x+1)*classes]
            num_bits = classes if orbit_index is not None else 4
            index = model.new_int_var(0,(1<<num_bits)-1,f"fibre_{w}_{x}")
            if orbit_index is None:
                a,b,c,*last = local
                e = last[0] if split else b
                model.add(index==8*a+4*b+2*c+e)
                switched = model.new_bool_var(f"opposite_{w}_{x}")
                model.add_allowed_assignments([b,c,switched],[(0,0,0),(0,1,1),(1,0,1),(1,1,0)])
                opposite.append(switched)
            else:
                model.add(index==sum((1<<(classes-1-i))*bit for i,bit in enumerate(local)))
            digits.append(index)
        model.add(signs[0]==0)
        model.add_min_equality(digits[0],digits)
        if types and (support_profile is None or support_profile[w-1] == support_profile[w]):
            model.add(types[-1][0]<=digits[0])
        types.append(digits)
        sign_rows.append(signs)
        if support_profile is None:
            size = sum(int(populations[k%classes])*s for k,s in enumerate(signs))
            square = add_square(model,[group_order,-2*size],group_order,f"sum_{w}")
        else:
            model.add(sum(signs[1:]) == support_profile[w])
            size = support_profile[w] * int(populations[1])
            square = (group_order - 2 * size)**2
        sizes.append(size)
        squares.append(square)
        intersections = {(i,i):v for i,v in enumerate(signs)}
        for i in range(len(signs)):
            for j in range(i+1,len(signs)):
                both = model.new_bool_var(f"both_{w}_{i}_{j}")
                model.add_implication(both,signs[i])
                model.add_implication(both,signs[j])
                model.add_bool_or([signs[i].Not(),signs[j].Not(),both])
                intersections[i,j] = both
        pairs.append(intersections)
    if orbit_index is None:
        restrict_sector(model,opposite,opposite_sectors(outer,inner,split,modulus),sector)
    if support_profile is not None:
        active = next((i for i, size in enumerate(support_profile) if 0 < size < orbit_index), None)
        if active is not None:
            model.add(sign_rows[active][1] == 1)
        if (inner - 1) // orbit_index % 2 == 0:
            for column in zip(*(row[1:] for row in sign_rows), strict=True):
                model.add_bool_xor(column)
    total_size = sum(sizes)
    congruence(model,sum(squares),RANK*group_order,RANK*group_order**2,"word_sum_squares",2*modulus)
    for s in range(outer//2+1):
        for counts,t in transitions.items():
            if s==0 and t==0:
                continue
            weights = Counter()
            for x in range(outer):
                for a,b in product(range(classes),repeat=2):
                    value = int(counts[classes*a+b])
                    if value:
                        i,j = x*classes+a,((x+s)%outer)*classes+b
                        weights[min(i,j),max(i,j)] += value
            overlap = sum(count*table[key] for table in pairs for key,count in weights.items())
            model.add(overlap<=total_size)
            if constant_correlation is None:
                congruence(model,overlap-total_size,-group_order,RANK*group_order,f"paf_{s}_{t}",modulus//4)
            else:
                model.add(4 * (group_order - total_size + overlap) == constant_correlation)
    return model,types


def sign_words(types,inner,orbit_index,check_correlations=True):
    if orbit_index is None:
        return fibre_library(inner,check_correlations)[types].reshape(RANK,-1)
    labels = coset_labels(inner,primitive_root(inner),orbit_index)
    masks = np.asarray(types,dtype=np.int64)[:,:,None]
    return (1-2*((masks>>(orbit_index-labels))&1)).astype(np.int8).reshape(RANK,-1)


def verify_correlations(words, group, modulus):
    """Check the integer autocorrelation at each group element using linear memory."""
    grid = words.reshape(RANK,*group)
    order = RANK*group[0]*group[1]
    histogram = Counter()
    for outer_shift in range(group[0]):
        shifted = np.roll(grid,outer_shift,axis=1)
        for inner_shift in range(group[1]):
            correlation = int(np.sum(grid*np.roll(shifted,inner_shift,axis=2)))
            if outer_shift or inner_shift:
                if correlation%modulus:
                    raise ValueError(f"invalid correlation at shift ({outer_shift}, {inner_shift})")
                histogram[correlation] += 1
            elif correlation != order:
                raise ValueError("invalid correlation at zero shift")
    return {"order":order,"group":list(group),"modulus":modulus,
            "word_sums":words.sum(axis=1).tolist(),
            "nonzero_shifts_checked":sum(histogram.values()),
            "paf_histogram":dict(sorted(histogram.items()))}


def verify(words, group, modulus, packed=None):
    order = RANK*group[0]*group[1]
    plus,inverse = group_tables(group)
    paf = (words[:,None,:]*words[:,plus]).sum(axis=(0,2))
    if paf[0]!=order or np.any(paf[1:]%modulus):
        raise ValueError("independent periodic autocorrelation failed")
    matrix = gos_array(words,plus[inverse],inverse)
    report = check_matrix(matrix)
    if any(report[k]["gcd"]%modulus for k in ("rows","columns")):
        raise ValueError("full matrix verification failed")
    if packed is not None:
        packed.write_bytes(matrix_packed(matrix))
    return {"word_sums":words.sum(axis=1).tolist(),"paf_histogram":dict(Counter(map(int,paf[1:]))),
            "full_matrix":report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outer",type=int,default=7)
    parser.add_argument("--inner",type=int,default=167)
    parser.add_argument("--control",action="store_true")
    parser.add_argument("--unsplit",action="store_true")
    parser.add_argument("--backend",choices=("coefficients","supports"),default="coefficients")
    parser.add_argument("--inner-index",type=int)
    parser.add_argument("--support-profile", type=int, nargs=4,
                        help="fix the negative coset counts in a prime-field search")
    parser.add_argument("--constant-correlation", type=int,
                        help="fix the combined correlation at all nonzero shifts")
    parser.add_argument("--sector",type=int)
    parser.add_argument("--seconds",type=float,default=300)
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--random-seed",type=int,default=4676)
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--replay",type=Path)
    parser.add_argument("--correlations-only",action="store_true",
                        help="replay all shifts of a sequence certificate using linear memory")
    parser.add_argument("--packed",type=Path)
    args = parser.parse_args()
    if args.correlations_only and (not args.replay or args.packed):
        parser.error("--correlations-only requires --replay and cannot write a packed matrix")
    if args.replay:
        saved = json.loads(args.replay.read_bytes())
        outer,inner = saved["group"]
        words = sign_words(saved["types"],inner,saved.get("inner_orbit_index"),
                           check_correlations=not args.correlations_only)
        if args.correlations_only:
            result = verify_correlations(words,(outer,inner),saved["modulus"])
            if result["order"] != saved["order"]:
                raise ValueError("replayed sequences have a different order from the certificate")
            report = {"certificate":args.replay.as_posix(),**result}
            if args.output is not None:
                args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
            print(json.dumps(report))
            return
        result = verify(words,(outer,inner),saved["modulus"],args.packed)
        if "full_matrix" in saved and result["full_matrix"]!=saved["full_matrix"]:
            raise ValueError("replayed matrix differs from the recorded certificate")
        if args.output is not None:
            args.output.write_text(json.dumps({**saved,**result,"status":"FEASIBLE"},indent=2)+"\n",encoding="utf-8")
        print(json.dumps(result))
        return
    if args.output is None:
        parser.error("--output is required for a search")
    outer,inner = args.outer,args.inner
    modulus = 256 if args.control else 512
    if (outer%2 != 1 or outer<1 or outer==1 and args.inner_index is None or 4*RANK*outer>=modulus
            or inner%4!=3 or prime_power(inner)!=(inner,1)):
        parser.error("require an odd outer length with 16*outer < modulus and a prime inner length 3 mod 4; outer 1 uses cosets")
    if args.control and (outer,inner)!=(7,167):
        parser.error("the published control uses --outer 7 --inner 167")
    max_index = 32 if outer==1 else 16
    if outer == 3:
        max_index = 49
    if outer == 1 and args.support_profile is not None:
        max_index = 60
    if args.inner_index is not None and (
        not 1<=args.inner_index<=max_index or (inner-1)%args.inner_index or args.sector is not None or args.control
    ):
        parser.error(f"select a divisor of the multiplicative order up to {max_index}")
    support_profile = sorted(args.support_profile) if args.support_profile is not None else None
    if support_profile is not None and (outer != 1 or args.inner_index is None or
                                        any(not 0 <= level <= args.inner_index for level in support_profile)):
        parser.error("four fixed negative coset counts require a valid prime-field index")
    if args.constant_correlation is not None and (support_profile is None or args.constant_correlation % modulus):
        parser.error("a fixed correlation requires a support profile and a multiple of the modulus")
    backend = "supports" if args.inner_index is not None else args.backend
    if backend=="supports":
        model,types = support_model(outer,inner,not args.unsplit,modulus,args.sector,args.inner_index,
                                    support_profile,args.constant_correlation)
    else:
        model,types = model_for(outer,inner,not args.unsplit,modulus,args.sector)
    if args.control:
        reference = Path("data/sources/yum/words/4676.json")
        cyclic = np.asarray(json.loads(reference.read_bytes())["W"],dtype=np.int8).reshape(RANK,-1)
        x,y = np.ogrid[:outer,:inner]
        from_product = (inner*pow(inner,-1,outer)*x+outer*pow(outer,-1,inner)*y)%(outer*inner)
        words = cyclic[:,from_product]
        lookup = {tuple(w):i for i,w in enumerate(fibre_library(inner))}
        lines = [[lookup[tuple(cell)] for cell in row] for row in words]
        if backend=="supports":
            lines = [min(line,[15-i for i in line]) for line in lines]
        normalized = [line[line.index(min(line)):]+line[:line.index(min(line))] for line in lines]
        for variables,line in zip(types,sorted(normalized),strict=True):
            for v,i in zip(variables,line,strict=True):
                model.add(v==i)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = args.seconds
    solver.parameters.num_search_workers = args.workers
    solver.parameters.random_seed = args.random_seed
    done = Event()
    if args.stop_file is not None:
        Thread(target=watch,args=(args.stop_file,solver,done),daemon=True).start()
    try:
        status = solver.solve(model)
    finally:
        done.set()
    if status==cp_model.MODEL_INVALID:
        raise ValueError(model.validate())
    point = None if args.unsplit or args.inner_index is not None else 1
    result = {"order":RANK*outer*inner,"group":[outer,inner],"modulus":modulus,"point":point,
              "backend":backend,"inner_orbit_index":args.inner_index,
              "opposite_sector":args.sector,"status":solver.status_name(status),
              "seconds_limit":args.seconds,"elapsed_seconds":solver.wall_time,
              "random_seed":args.random_seed,"workers":args.workers,"conflicts":solver.num_conflicts}
    if support_profile is not None:
        result["support_profile"] = support_profile
    if args.constant_correlation is not None:
        result["constant_correlation"] = args.constant_correlation
    candidate = None
    if status in (cp_model.FEASIBLE,cp_model.OPTIMAL):
        lines = [[solver.value(v) for v in line] for line in types]
        # Keep the orbit assignment recoverable if the full Gram replay is interrupted.
        candidate = args.output.with_name(args.output.name + ".candidate")
        candidate_temp = candidate.with_name(candidate.name + ".tmp")
        candidate_temp.write_text(json.dumps({**result, "types": lines}, indent=2) + "\n", encoding="utf-8")
        candidate_temp.replace(candidate)
        verified = verify(sign_words(lines,inner,args.inner_index),(outer,inner),modulus,args.packed)
        if args.constant_correlation is not None and set(verified["paf_histogram"]) != {args.constant_correlation}:
            raise ValueError("the direct correlation check disagrees with the fixed correlation")
        result.update(types=lines,**verified)
    if args.control and status!=cp_model.OPTIMAL:
        raise ValueError("the published mod-256 positive control did not pass")
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temporary.replace(args.output)
    if candidate is not None:
        candidate.unlink(missing_ok=True)
    print(json.dumps({k:v for k,v in result.items() if k not in ("types","full_matrix")}))


if __name__=="__main__":
    main()
