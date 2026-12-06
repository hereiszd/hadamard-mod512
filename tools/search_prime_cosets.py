"""Exhaust four cyclotomic sign sequences on a prime additive group."""

import argparse
import json
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path

import numpy as np

from build_controls import check_matrix, gos_array
from correlation_pairs import match_large_rank4
from reduction import prime_power
from search_2876 import coset_labels, group_tables, words_for
from search_paley_two_rank4 import primitive_root
from search_product_templates import ordered_keys, pack


MODULUS = 512


def maximal_indices(prime, bound):
    indices = [index for index in range(1,bound+1) if (prime-1)%index == 0]
    return [index for index in indices if all(other%index for other in indices if other>index)]


def match_symmetric_cosets(index, masks, scores, targets, stop):
    """Use the product of the four signs at each nonzero point."""
    full = (1<<index)-1
    patterns = np.arange(full+1,dtype=np.int64)
    representatives = np.minimum(patterns,full^patterns)
    rotation = patterns
    for _ in range(index-1):
        rotation = ((rotation<<1)&full) | (rotation>>(index-1))
        np.minimum(representatives,rotation,out=representatives)
        np.minimum(representatives,full^rotation,out=representatives)

    lookup = np.full(full+1,-1,dtype=np.int64)
    lookup[masks>>1] = np.arange(len(masks))
    keys = pack((scores-1)//4)
    units = pack(np.ones((1,scores.shape[1]),dtype=np.int64))[0]
    lane_mask = 127*units
    guarded = pack((128+((np.asarray(targets)-4)//4)%128)[None,:])[0]
    indices = np.arange(len(masks))

    def pairs(pattern):
        other = lookup[(masks>>1)^pattern]
        left = indices[other>=indices]
        right = other[left]
        return left,right,(keys[left]+keys[right])&lane_mask

    stats = {"xor_buckets_checked":0,"unordered_pairs_checked":0}
    for pattern in patterns[representatives==patterns]:
        if stop():
            return None,{**stats,"interrupted":True}
        left,right,sums = pairs(pattern)
        first,second,complement = pairs(full^pattern)
        stats["xor_buckets_checked"] += 1
        stats["unordered_pairs_checked"] += len(left)+len(first)
        if not len(left) or not len(first):
            continue
        pair_keys = ordered_keys(sums)
        order = np.argsort(pair_keys)
        sorted_keys = pair_keys[order]
        desired = ordered_keys((guarded-complement)&lane_mask)
        positions = np.searchsorted(sorted_keys,desired).clip(max=len(order)-1)
        matches = np.flatnonzero(sorted_keys[positions]==desired)
        if len(matches):
            i = int(matches[0])
            j = int(order[positions[i]])
            return masks[[left[j],right[j],first[i],second[i]]].tolist(),stats
    return None,stats


def support_profile_possible(prime, orbit_size, levels):
    support_sizes = [min(orbit_size*level,prime-orbit_size*level) for level in levels]
    target = (sum(support_sizes)-prime)%128
    upper = sum(max(0,size-1) for size in support_sizes)
    pairs = sum(size*(size-1) for size in support_sizes)
    shifts = prime-1
    return (target<=upper and shifts*target<=pairs<=shifts*(target+128*((upper-target)//128))
            and (pairs-shifts*target)%(128*orbit_size)==0)


def xor_profile_possible(index, profile):
    if sum(profile)%2 != index%2:
        return False
    minority_sizes = [min(level,index-level) for level in profile]
    total = sum(minority_sizes)
    if sum(level>index//2 for level in profile)%2:
        return 2*max(minority_sizes)<=total
    return total>=index


def match_symmetric_profiles(index, masks, scores, targets, profiles, stop):
    patterns = masks>>1
    full = (1<<index)-1
    levels = np.bitwise_count(patterns)
    groups = {level:np.flatnonzero(levels==level) for level in set(levels)}
    lookup = None
    if index<=25:
        lookup = np.full(full+1,-1,dtype=np.int32)
        lookup[patterns] = np.arange(len(patterns))
    targets = np.asarray(targets)%MODULUS
    checked = 0
    for profile in profiles:
        first,second,third,fourth = sorted(profile,key=lambda level: len(groups[level]))
        unit = groups[first]
        original = patterns[unit]
        rotations,minimum = original,original.copy()
        for _ in range(index-1):
            rotations = ((rotations<<1)&full) | (rotations>>(index-1))
            np.minimum(minimum,rotations,out=minimum)
        tail = groups[fourth][np.argsort(patterns[groups[fourth]])]
        tail_patterns = patterns[tail]
        third_group = groups[third]
        for a in unit[minimum==original]:
            for b in groups[second]:
                if stop():
                    return None,{"triples_checked":checked,"interrupted":True}
                desired = full^patterns[a]^patterns[b]^patterns[third_group]
                if lookup is None:
                    positions = np.searchsorted(tail_patterns,desired).clip(max=len(tail)-1)
                    valid = tail_patterns[positions]==desired
                    matches = tail[positions]
                else:
                    matches = lookup[desired]
                    valid = (matches>=0)&(levels[matches]==fourth)
                c,d = third_group[valid],matches[valid]
                checked += len(third_group)
                needed = targets-scores[a]-scores[b]
                plausible = (scores[c,0]+scores[d,0]-needed[0])%MODULUS==0
                c,d = c[plausible],d[plausible]
                possible = np.flatnonzero(np.all((scores[c]+scores[d]-needed)%MODULUS==0,axis=1))
                if len(possible):
                    i = possible[0]
                    return masks[[a,b,c[i],d[i]]].tolist(),{"triples_checked":checked}
    return None,{"triples_checked":checked}


def masks_at_levels(index, levels):
    if index >= 62:
        raise ValueError("the remaining masks must fit in a signed 64-bit integer")
    full = (1<<index)-1
    candidates = []
    for level in sorted(levels):
        complement = full if level>index//2 else 0
        for positions in combinations(range(index),min(level,index-level)):
            mask = sum(1<<pos for pos in positions)^complement
            candidates.append(mask<<1)
    return np.asarray(candidates,dtype=np.int64)


def search_case(prime, index, stop, minority_limit=None):
    """Normalize the sign at zero and use the square sums to prune masks."""
    orbit_size = (prime-1)//index
    sums = [prime-2*orbit_size*negatives for negatives in range(index+1)]
    levels = (range(index+1) if minority_limit is None else
              [level for level in range(index+1) if min(level,index-level)<=minority_limit])
    profiles = [profile for profile in combinations_with_replacement(levels,4)
                if (sum(sums[level]**2 for level in profile)-4*prime)%MODULUS == 0]
    if minority_limit is not None:
        profiles = [profile for profile in profiles if support_profile_possible(prime,orbit_size,profile)
                    and (orbit_size%2 or xor_profile_possible(index,profile))]
    result = {"order":4*prime,"prime":prime,"index":index,"orbit_size":orbit_size,
              "modulus":MODULUS,"normalized_word_count":sum(comb(index,level) for level in levels),
              "sum_profiles":comb(len(levels)+3,4),"eligible_sum_profiles":len(profiles)}
    if minority_limit is not None:
        result["minority_coset_limit"] = minority_limit
    if not profiles:
        return {**result,"distinct_signatures":0,"status":"EXCLUDED"}

    levels = {level for profile in profiles for level in profile}
    if minority_limit is None:
        masks = np.arange(1<<index,dtype=np.int64)
        masks = masks[np.isin(np.bitwise_count(masks),list(levels))]<<1
    else:
        masks = masks_at_levels(index,levels)
    labels = coset_labels(prime,primitive_root(prime),index)
    width = index+1
    signs = words_for(masks,np.arange(width)).astype(np.int64)
    counts = np.bincount(labels,minlength=width)
    scores = [np.square(signs@counts)]
    offset = (prime-1)%4
    for orbit in range(1,width):
        shift = int(np.flatnonzero(labels==orbit)[0])
        pairs = labels.astype(np.int64)*width+np.roll(labels,shift)
        table = np.bincount(pairs,minlength=width**2).reshape(width,width)
        scores.append(np.sum((signs@table)*signs,axis=1)-offset)

    # Adjust the correlation coordinates so every coordinate is 1 mod 4.
    scores = np.asarray(scores).T%MODULUS
    targets = [4*prime,*([-4*offset]*index)]
    if index%2 and index<=15:
        found,stats = match_symmetric_cosets(index,masks,scores,targets,stop)
        result["candidate_masks"] = len(masks)
    elif minority_limit is not None and orbit_size%2 == 0:
        found,stats = match_symmetric_profiles(index,masks,scores,targets,profiles,stop)
        result["candidate_masks"] = len(masks)
    else:
        signatures = {(0,*vector):int(mask) for vector,mask in zip(scores.tolist(),masks,strict=True)}
        found,stats = match_large_rank4(signatures,targets,stop=stop)
        result["distinct_signatures"] = len(signatures)
    result.update(stats)
    if stats.get("interrupted"):
        return {**result,"status":"UNKNOWN"}
    if found is None:
        return {**result,"status":"EXCLUDED"}

    words = words_for(found,labels)
    sums = [int(np.sum(words*np.roll(words,shift,axis=1))) for shift in range(1,prime)]
    if any(value%MODULUS for value in sums):
        raise ValueError("the matched masks failed the direct correlation check")
    return {**result,"status":"PROVED","masks":found,"shifts_checked":len(sums),
            "off_zero_autocorrelations":sorted(set(sums))}


def verify_matrices(evidence, orders):
    for case in json.loads(evidence.read_bytes()):
        if case["status"] != "PROVED" or orders is not None and case["order"] not in orders:
            continue
        order,prime,index = (case[key] for key in ("order","prime","index"))
        labels = coset_labels(prime,primitive_root(prime),index)
        words = words_for(case["masks"],labels).astype(np.int8)
        plus,inverse = group_tables((prime,))
        matrix = gos_array(words,plus[inverse],inverse)
        report = check_matrix(matrix)
        if report["order"] != order or not all(report[key]["mod512"] for key in ("rows","columns")):
            raise ValueError(f"integer Gram verification failed at order {order}")
        receipt = {"order":order,"modulus":MODULUS,"status":"FEASIBLE","group":[prime],
                   "index":index,"masks":case["masks"],"source":evidence.as_posix(),
                   "full_matrix":report}
        path = evidence.with_name(f"prime_coset_witness_{order}_{index}.json")
        path.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
        print(json.dumps(receipt),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders",type=int,nargs="+")
    parser.add_argument("--max-index",type=int,default=15)
    parser.add_argument("--coset-index",type=int)
    parser.add_argument("--max-minority-cosets",type=int)
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--verify-matrices",action="store_true",
                        help="assemble and verify the full matrices in the existing output")
    args = parser.parse_args()
    if args.verify_matrices:
        verify_matrices(args.output,args.orders)
        return
    if not 1 <= args.max_index <= 16:
        parser.error("--max-index must be between 1 and 16")
    if args.max_minority_cosets is not None and (args.max_minority_cosets<0 or args.coset_index is None):
        parser.error("a nonnegative minority limit requires an explicit coset index")
    if args.coset_index is not None and (args.coset_index<1 or
            args.coset_index>16 and args.max_minority_cosets is None):
        parser.error("an index above 16 requires a restricted mask search")
    cases = []
    for order in dict.fromkeys(args.orders or (2876,2956,3004)):
        prime,remainder = divmod(order,4)
        if remainder or prime%2 != 1 or prime_power(prime) != (prime,1):
            parser.error(f"{order} must be four times an odd prime")
        indices = maximal_indices(prime,args.max_index) if args.coset_index is None else [args.coset_index]
        if any((prime-1)%index for index in indices):
            parser.error(f"coset indices must divide {prime-1}")
        cases.extend((prime,index,args.max_minority_cosets) for index in indices)

    previous = json.loads(args.output.read_bytes()) if args.output.exists() else []
    results = {(case["prime"],case["index"],case.get("minority_coset_limit")):case for case in previous}
    stopped = (lambda: args.stop_file.exists()) if args.stop_file else (lambda: False)
    for prime,index,minority in cases:
        if stopped():
            return
        if results.get((prime,index,minority),{}).get("status") in ("PROVED","EXCLUDED"):
            continue
        answer = search_case(prime,index,stopped,minority)
        results[prime,index,minority] = answer
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(list(results.values()),indent=2)+"\n",encoding="utf-8")
        temporary.replace(args.output)
        print(json.dumps(answer),flush=True)


if __name__ == "__main__":
    main()
