"""Search rank-four inflations of two paired Paley-II coordinates."""

import argparse
import json
from itertools import permutations, product
from math import prod
from pathlib import Path

import numpy as np

from build_controls import F4, check_matrix, gos_array, inflate
from reduction import prime_power
from replay_marked_progressions import paley_rows
from search_2876 import (complete_match, coset_labels, first_impossible_shift,
                         group_tables, words_for)


OUTFILE = Path("results/paley_two_rank4_search.json")


def seed_for(q):
    if q % 4 != 1 or prime_power(q) != (q,1):
        raise ValueError("a prime Paley-II field of order 1 mod 4 is required")
    h = 2*(q+1)
    original = paley_rows(("II",q), np.arange(h))
    selected = [0, q+1, 1, q+2]
    for rows in permutations(selected):
        for cols in permutations(selected):
            top = original[np.ix_(rows,cols)]
            cs = top[0]*F4[0]
            rs = top[:,0]*cs[0]*F4[:,0]
            if not np.array_equal(top*rs[:,None]*cs, F4):
                continue
            ro = list(rows)+[i for i in range(h) if i not in rows]
            co = list(cols)+[i for i in range(h) if i not in cols]
            seed=original[np.ix_(ro,co)]
            seed[:4] *= rs[:,None]
            seed[:,:4] *= cs
            if not np.all(np.prod(seed[4:,:4],axis=1)==1) or not np.all(np.prod(seed[:4,4:],axis=0)==-1):
                raise ValueError("the paired Paley-II rows and columns lack the required relative parity")
            return seed,{"field":q,"rows":list(rows),"columns":list(cols),
                         "row_signs":rs.tolist(),"column_signs":cs.tolist()}
    raise ValueError("the designated Paley-II corner could not be normalized")


def admissible_line_sums(sums):
    if any(s % 128 != 1 for s in sums):
        return False
    flags=[((s-1)//128) % 4 for s in sums]
    return len({f%2 for f in flags})==1 and sum(flags)%4==2*(flags[0]%2)


def check_flag_rule(seed):
    row_patterns = np.unique(seed[4:,:4],axis=0)
    col_patterns = np.unique(seed[:4,4:].T,axis=0)
    tiny = np.zeros((1,1),dtype=np.int32)
    zero = np.zeros(1,dtype=np.int32)
    for flags in product(range(4),repeat=4):
        sums=[1+128*f for f in flags]
        line = gos_array(np.asarray(sums)[:,None],tiny,zero)
        delta=line-F4
        actual = not np.any((delta@row_patterns.T) % 512) and not np.any(
            (delta.T@col_patterns.T) % 512)
        if actual != admissible_line_sums(sums):
            raise ValueError(f"line-sum criterion disagrees with the seed for flags {flags}")


def build(order, q, group, words):
    seed, corner = seed_for(q)
    check_flag_rule(seed)
    p = prod(group)
    if order != len(seed)+4*(p-1) or p % 256 != 129:
        raise ValueError("the rank-four inflation dimensions are inconsistent")
    plus, inversion = group_tables(group)
    sums = words.sum(axis=1).tolist()
    if not admissible_line_sums(sums):
        raise ValueError("the chosen line sums failed on the actual seed")
    shift_sum = (words[:,None,:]*words[:,plus]).sum(axis=(0,2))
    if np.any((shift_sum[1:] - (4-len(seed))) % 512):
        raise ValueError("the full periodic autocorrelation check failed")
    patch = gos_array(words, plus[inversion], inversion)
    report = check_matrix(inflate(seed,patch,p,4))
    if not report["rows"]["mod512"] or not report["columns"]["mod512"]:
        raise ValueError("the assembled matrix fails independent verification")
    return {"row_sums":sums,"corner":corner,"full_matrix":report}


def primitive_root(q):
    factors = [p for p in range(2,q) if (q-1)%p==0 and
               all(p%d for d in range(2,int(p**0.5)+1))]
    return next(g for g in range(2,q) if all(pow(g,(q-1)//p,q)!=1 for p in factors))


def labels_for(group,indices):
    labels=np.zeros(1,dtype=np.int16)
    for q,k in zip(group,indices,strict=True):
        inner=coset_labels(q,primitive_root(q),k)
        labels=((k+1)*labels[:,None]+inner[None,:]).ravel()
    return labels


def scope(order,q,group,indices):
    labels=labels_for(group,indices)
    orbit_sizes=np.bincount(labels)
    p=len(labels)
    weights=np.array([0],dtype=np.int16)
    for size in orbit_sizes:
        weights=np.concatenate((weights,weights+size))
    sums=p-2*weights.astype(np.int32)
    # Sum all shifts modulo 1024. Since p == 129 mod 256 and 4-seed is
    # divisible by eight, the four squares force the odd flag branch.
    masks=np.flatnonzero(sums%256==129)
    flags=((sums[masks]-1)//128)%4
    representatives=[np.flatnonzero(labels==k)[0] for k in range(1,len(orbit_sizes))]
    plus,_=group_tables(group)
    signatures={}
    for start in range(0,len(masks),128):
        block=masks[start:start+128]
        values=words_for(block,labels)
        correlations=(values[:,None,:]*values[:,plus[representatives]]).sum(axis=2)%512
        for mask, flag, co in zip(block,flags[start:start+128],correlations,strict=True):
            signatures.setdefault((int(flag//2),*map(int,co)),int(mask))
    target=(4-2*(q+1))%512
    answer={"order":order,"seed_order":2*(q+1),"group":group,"coset_indices":indices,
            "target_paf_mod512":target,"orbit_sizes":orbit_sizes.tolist(),
            "allowed_masks":len(masks),"distinct_signatures":[0,len(signatures)],"search":[]}
    impossible=first_impossible_shift(signatures,4,target,representatives,1)
    if impossible:
        answer["search"].append({"common_flag_parity":1,"projection":impossible})
        return {**answer,"status":"EXCLUDED"}
    match,detail=complete_match(signatures,4,target,1)
    answer["search"].append({"common_flag_parity":1,**detail})
    if match is not None:
        answer.update(status="VERIFIED",witness_masks=match,
                      **build(order,q,group,words_for(match,labels)))
        return answer
    return {**answer,"status":"EXCLUDED"}


def check_quotient_border(seed, rank):
    """Check the two linear maps that force the line-sum congruence."""
    tiny = np.zeros((1, 1), dtype=np.int32)
    zero = np.zeros(1, dtype=np.intp)
    basis = np.stack([gos_array(word[:, None], tiny, zero) for word in np.eye(rank, dtype=np.int32)])
    row_border = basis @ seed[rank, :rank]
    column_border = basis.transpose(0, 2, 1) @ seed[:rank, rank]
    for border in (row_border, column_border):
        if not np.array_equal(border @ border.T, rank * np.eye(rank, dtype=np.int32)):
            raise ValueError("a paired border does not imply line sums modulo 128")


def f11_quotient_obstruction():
    """Exclude sign words constant on each nonzero F11 fibre at order 3004."""
    group = (5, 7, 11)
    p = prod(group)
    seed_order, rank, modulus = 1468, 4, 512
    field, fibre_size = group[-1], prod(group[:-1])
    overlap_modulus = modulus // 4
    paf_target = rank - seed_order
    overlap_target = ((paf_target - rank * p) // 4) % overlap_modulus
    required_square_sum = (-overlap_target) % overlap_modulus

    # A marginal has value a above zero and value b above each nonzero point.
    # Each support has size a + 10b = 128k. Bound a and b by the fibre size.
    marginals = [(k, a, b) for k in range(p // overlap_modulus + 1)
                 for b in range(fibre_size + 1)
                 if 0 <= (a := overlap_modulus * k - (field - 1) * b) <= fibre_size]
    options = [(k, (a-b)**2 % overlap_modulus) for k, a, b in marginals]
    attainable = {sum(v for _, v in words) % overlap_modulus
                  for words in product(options, repeat=rank) if sum(k for k, _ in words) % 2}
    if required_square_sum in attainable:
        raise ValueError("the F11 quotient leaves the target attainable")

    seed, _ = seed_for(733)
    check_quotient_border(seed, rank)

    return {"order": seed_order + rank * (p-1), "seed_order": seed_order, "group": list(group),
            "target_paf_mod512": paf_target % modulus, "status": "EXCLUDED",
            "quotient": {"field": field, "fibre_size": fibre_size,
                         "marginals_k_a_b": [list(entry) for entry in marginals],
                         "sum_of_k_mod2": 1, "overlap_target_mod128": overlap_target,
                         "required_square_sum_mod128": required_square_sum,
                         "attainable_square_residue_count": len(attainable),
                         "attainable_matching_mod8": sorted(v for v in attainable
                                                           if v % 8 == required_square_sum % 8),
                         "row_gram": "EXCLUDED", "column_gram": "EXCLUDED"}}


def f7_quotient_obstruction():
    """Use exact autocorrelation of the differences between the two F7 slices."""
    group = (5, 7, 11)
    seed, _ = seed_for(733)
    seed_order, rank, modulus = len(seed), 4, 128
    check_quotient_border(seed, rank)
    field, p = group[1], prod(group)
    fibre_size = p // field
    paf_target = rank - seed_order
    overlap_target = ((paf_target - rank * p) // 4) % modulus
    norm = (-overlap_target) % modulus
    upper = rank * fibre_size
    # The difference of the two slices has entries in {-1,0,1}.
    # Its combined norm is 111, so its nonzero correlations have magnitude
    # below 128 and must vanish as integers.
    if not 0 < norm <= upper < norm + modulus:
        raise ValueError("the joint norm did not reduce to a single value")
    marginals = [[k, a, b] for k in range(p // modulus + 1)
                 for b in range(fibre_size + 1)
                 if 0 <= (a := modulus * k - (field - 1) * b) <= fibre_size and (a-b)**2 <= norm]
    options = [(k, (a-b)**2) for k, a, b in marginals]
    attainable = {sum(v for _, v in words) for words in product(options, repeat=rank)
                  if sum(k for k, _ in words) % 2}
    if norm in attainable:
        raise ValueError("the F7 slices leave the exact square sum attainable")
    return {"order": seed_order + rank*(p-1), "seed_order": seed_order, "group": list(group),
            "target_paf_mod512": paf_target % 512, "status": "EXCLUDED",
            "quotient": {"field": field, "fibre_size": fibre_size, "marginals_k_a_b": marginals,
                         "sum_of_k_mod2": 1, "overlap_target_mod128": overlap_target,
                         "joint_norm_upper_bound": upper, "required_exact_square_sum": norm,
                         "attainable_exact_square_sums_mod8_match": sorted(v for v in attainable
                                                                         if v % 8 == norm % 8),
                         "row_gram": "EXCLUDED", "column_gram": "EXCLUDED"}}


def record_quotient_exclusions(records, proof, indices):
    existing = {tuple(r["coset_indices"]): r for r in records
                if r["order"] == proof["order"] and r["group"] == proof["group"]}
    new = []
    for choice in indices:
        result = {**proof, "coset_indices": list(choice)}
        old = existing.get(choice)
        if old is None:
            new.append(result)
        elif old["status"] != "EXCLUDED" or (
                old.get("quotient", {}).get("field") == proof["quotient"]["field"] and old != result):
            raise ValueError(f"the existing record for {choice} disagrees with the quotient check")
    return new


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-orbits",type=int,default=19)
    parser.add_argument("--control",action="store_true")
    quotient = parser.add_mutually_exclusive_group()
    quotient.add_argument("--quotient-f11", action="store_true",
                          help="verify and record the F11 quotient exclusions at order 3004")
    quotient.add_argument("--quotient-f7", action="store_true",
                          help="verify and record the F7 quotient exclusions at order 3004")
    parser.add_argument("--output",type=Path,default=OUTFILE)
    args=parser.parse_args()
    if args.control:
        words=np.ones((4,385),dtype=np.int16)
        words[-1,1:]=-1
        result=build(2052,257,(5,7,11),words)
        args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print("2052 rank-four control verified",flush=True)
        return
    records=json.loads(args.output.read_text(encoding="utf-8")) if args.output.exists() else []
    if args.quotient_f11 or args.quotient_f7:
        if args.quotient_f11:
            proof = f11_quotient_obstruction()
            choices = product((1, 2, 4), (1, 2, 3, 6), (1,))
        else:
            proof = f7_quotient_obstruction()
            choices = product((1, 2, 4), (1,), (1, 2, 5, 10))
        new = record_quotient_exclusions(records, proof, choices)
        if new:
            temporary = args.output.with_suffix(".tmp")
            temporary.write_text(json.dumps(records + new, indent=2) + "\n", encoding="utf-8")
            temporary.replace(args.output)
        print(f"F{proof['quotient']['field']} quotient excludes 12 co-index choices at order 3004, "
              f"{len(new)} newly recorded")
        return
    seen={(r["order"],tuple(r["group"]),tuple(r["coset_indices"])) for r in records}
    plans=[
        (2876,157,(641,),(2,4,5,8,10,16,20)), (2956,197,(641,),(2,4,5,8,10,16,20)),
        (2956,709,(5,7,11),None), (3004,733,(5,7,11),None),
    ]
    for n,q,group,index in plans:
        poss = [(i,) for i in index] if index else product((1,2,4),(1,2,3,6),(1,2,5,10))
        for scope_indices in poss:
            if prod(i+1 for i in scope_indices)>args.max_orbits or (n,group,scope_indices) in seen:
                continue
            r=scope(n,q,group,scope_indices)
            records.append(r)
            temporary=args.output.with_suffix(".tmp")
            temporary.write_text(json.dumps(records,indent=2)+"\n",encoding="utf-8")
            temporary.replace(args.output)
            print(n,group,scope_indices,r["status"],r["allowed_masks"],flush=True)
            if r["status"]=="VERIFIED":
                break


if __name__=="__main__":
    main()
