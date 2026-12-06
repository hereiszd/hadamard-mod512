"""Exhaust four cyclotomic sign sequences on a prime additive group."""

import argparse
import json
from itertools import chain, combinations, combinations_with_replacement, islice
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


def single_shift_bounds(labels, levels, stop):
    """Bound the minority-support overlap, uniformly for all nonzero shifts."""
    index = int(labels.max())
    width = index + 1
    pairs = labels.astype(np.int64) * width + np.roll(labels, 1)
    table = np.bincount(pairs, minlength=width**2).reshape(width, width)
    edges = (table + table.T)[1:, 1:]
    diagonal = table.diagonal()[1:]
    origin = table[0, 1:] + table[1:, 0]
    orbit_size = (len(labels) - 1) // index
    bounds = {}
    weights = None
    for level in sorted(levels):
        if stop():
            return None
        dense = level > index // 2
        size = min(level, index - level)
        if not size:
            bounds[level] = (0, 0)
            continue
        singles = diagonal + origin if dense else diagonal
        support = size * orbit_size + int(dense)
        if comb(index, size) > 1_000_000:
            if weights is None:
                adjacent = edges[~np.eye(index, dtype=bool)].reshape(index, index - 1)
                weights = np.sort(adjacent, axis=1)
            lower = 2 * singles + weights[:, :size - 1].sum(axis=1)
            upper = 2 * singles + weights[:, index - size:].sum(axis=1)
            bounds[level] = ((int(np.sort(lower)[:size].sum()) + 1) // 2,
                             min(support - 1, int(np.sort(upper)[-size:].sum()) // 2))
            continue

        subsets = combinations(range(index), size)
        low, high = support, 0
        while batch := tuple(islice(subsets, 16_384)):
            if stop():
                return None
            chosen = np.fromiter(chain.from_iterable(batch), dtype=np.int64).reshape(-1, size)
            overlaps = singles[chosen].sum(axis=1)
            for a, b in combinations(range(size), 2):
                overlaps += edges[chosen[:, a], chosen[:, b]]
            low = min(low, int(overlaps.min()))
            high = max(high, int(overlaps.max()))
        bounds[level] = (low, high)
    return bounds


def prune_sparse_profiles(prime, labels, orbit_size, profiles, stop):
    # For p = 7 mod 8, every nontrivial binary cyclotomic factor has odd degree.
    # Four symmetric words containing a constant then cannot pass modulo 512.
    counts = {"constant_word_profiles_excluded": 0, "spectral_profiles_excluded": 0}
    keep = []
    spectral_limit = 255 if prime >= 37 else 207
    for profile in profiles:
        if prime % 8 == 7 and orbit_size % 2 == 0 and profile[0] == 0:
            counts["constant_word_profiles_excluded"] += 1
            continue
        sizes = [min(orbit_size * level, prime - orbit_size * level) for level in profile]
        size = sum(sizes)
        residue = (size - prime) % 128
        total = sum(value * (value - 1) for value in sizes)
        # The overlap Gram is (size-residue) I + residue J + 128 A.
        # A connected regular graph with least eigenvalue above -2 is complete
        # or an odd cycle. At prime order >= 37 a cycle also falls below -255/128.
        # The induced-P4 bound suffices for the smaller primes in this search.
        if size - residue <= spectral_limit and total not in ((prime - 1) * residue,
                                                            (prime - 1) * (residue + 128)):
            counts["spectral_profiles_excluded"] += 1
            continue
        keep.append((profile, residue, total))

    bounds = single_shift_bounds(labels, {level for p, _, _ in keep for level in p}, stop)
    if bounds is None:
        return None, counts

    possible = []
    for profile, residue, total in keep:
        lower = sum(bounds[level][0] for level in profile)
        upper = sum(bounds[level][1] for level in profile)
        least = lower + (residue - lower) % 128
        greatest = upper - (upper - residue) % 128
        if (prime - 1) * least <= total <= (prime - 1) * greatest:
            possible.append(profile)
    counts["single_shift_profiles_excluded"] = len(keep) - len(possible)
    return possible, counts


def subset_masks(bits, size):
    return np.fromiter((sum(chosen) for chosen in combinations(bits, size)),
                       dtype=np.int64, count=comb(len(bits), size))


def xor_pair_count(index, first, second, width):
    shared, remainder = divmod(first + second - width, 2)
    if remainder or not 0 <= shared <= index - width or not 0 <= first - shared <= width:
        return 0
    return comb(index - width, shared) * comb(width, first - shared)


def xor_pair_plan(index, profile):
    first, second, third, fourth = profile
    partitions = ((first, second, third, fourth), (first, third, second, fourth),
                  (first, fourth, second, third))
    choices = []
    for a, b, c, d in partitions:
        widths = []
        work = 0
        for width in range(index + 1):
            left = xor_pair_count(index, a, b, width)
            right = xor_pair_count(index, c, d, index - width)
            if left and right:
                widths.append(width)
                work += comb(index, width) * (left + right)
        choices.append((work, (a, b, c, d), widths))
    return min(choices)


def rotation_representatives(index, weight):
    full = (1 << index) - 1
    bits = [1 << i for i in range(index)]
    patterns = subset_masks(bits, min(weight, index - weight))
    minimum = patterns.copy()
    rotation = patterns
    for _ in range(index - 1):
        rotation = ((rotation << 1) & full) | (rotation >> (index - 1))
        np.minimum(minimum, rotation, out=minimum)
    representatives = patterns[minimum == patterns]
    return full ^ representatives if weight > index // 2 else representatives


def xor_pair_masks(inside, outside, first, second):
    shared = (first + second - len(inside)) // 2
    common = subset_masks(outside, shared)
    different = subset_masks(inside, first - shared)
    return (common[:, None] | different).ravel()


def match_xor_buckets(index, masks, scores, targets, profiles, stop):
    """Match each pair with its complementary XOR, up to common rotation."""
    full = (1 << index) - 1
    bits = [1 << i for i in range(index)]
    lookup = np.full(full + 1, -1, dtype=np.int32)
    lookup[masks >> 1] = np.arange(len(masks))
    columns = min(7, scores.shape[1] - 1)
    keys = pack((scores[:, 1:columns + 1] - 1) // 4)[:, 0]
    lane_mask = sum(127 << (8 * lane) for lane in range(columns))
    targets = np.asarray(targets)
    guarded = pack((128 + ((targets[1:columns + 1] - 4) // 4) % 128)[None, :])[0, 0]
    stats = {"xor_buckets_checked": 0, "xor_pairs_checked": 0}
    for profile in profiles:
        _, (a, b, c, d), widths = xor_pair_plan(index, profile)
        for width in widths:
            if stop():
                return None, {**stats, "interrupted": True}
            for representative in rotation_representatives(index, width):
                if stop():
                    return None, {**stats, "interrupted": True}
                pattern = int(representative)
                inside = [bit for bit in bits if pattern & bit]
                outside = [bit for bit in bits if not pattern & bit]
                left_mask = xor_pair_masks(inside, outside, a, b)
                right_mask = xor_pair_masks(outside, inside, c, d)
                left, second = lookup[left_mask], lookup[left_mask ^ pattern]
                right, fourth = lookup[right_mask], lookup[right_mask ^ (full ^ pattern)]
                stats["xor_buckets_checked"] += 1
                stats["xor_pairs_checked"] += len(left) + len(right)
                pair_keys = (keys[left] + keys[second]) & lane_mask
                complement = (keys[right] + keys[fourth]) & lane_mask
                desired = (guarded - complement) & lane_mask
                order = np.argsort(pair_keys)
                sorted_keys = pair_keys[order]
                low = np.searchsorted(sorted_keys, desired, side="left")
                high = np.searchsorted(sorted_keys, desired, side="right")
                for row in np.flatnonzero(low < high):
                    positions = order[low[row]:high[row]]
                    wanted = targets - scores[right[row]] - scores[fourth[row]]
                    matched = np.flatnonzero(np.all((scores[left[positions]] +
                                                     scores[second[positions]] - wanted) % MODULUS == 0, axis=1))
                    if len(matched):
                        column = positions[matched[0]]
                        return masks[[left[column], second[column], right[row], fourth[row]]].tolist(), stats
    return None, stats


def match_two_constants(masks, scores, targets, profiles, stop):
    levels = np.bitwise_count(masks >> 1)
    constant_score = scores[np.flatnonzero(masks == 0)[0]]
    desired = (np.asarray(targets) - 2 * constant_score) % MODULUS
    checked = 0
    for _, _, first, second in profiles:
        tail = {tuple(scores[j]): int(masks[j]) for j in np.flatnonzero(levels == second)}
        for j in np.flatnonzero(levels == first):
            if stop():
                return None, {"pairs_checked": checked, "interrupted": True}
            checked += 1
            match = tail.get(tuple((desired - scores[j]) % MODULUS))
            if match is not None:
                return [0, 0, int(masks[j]), match], {"pairs_checked": checked}
    return None, {"pairs_checked": checked}


def match_symmetric_profiles(index, masks, scores, targets, profiles, stop):
    patterns = masks>>1
    full = (1<<index)-1
    levels = np.bitwise_count(patterns)
    groups = {level:np.flatnonzero(levels==level) for level in set(levels)}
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
                positions = np.searchsorted(tail_patterns,desired).clip(max=len(tail)-1)
                valid = tail_patterns[positions]==desired
                matches = tail[positions]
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
    bits = [1 << i for i in range(index)]
    candidates = []
    for level in sorted(levels):
        complement = full if level>index//2 else 0
        masks = subset_masks(bits, min(level, index - level))
        candidates.append((masks ^ complement) << 1)
    return np.concatenate(candidates) if candidates else np.empty(0, dtype=np.int64)


def search_case(prime, index, stop, minority_limit=None, profiles_only=False, support_profile=None):
    """Normalize the sign at zero and use the square sums to prune masks."""
    orbit_size = (prime-1)//index
    sums = [prime-2*orbit_size*negatives for negatives in range(index+1)]
    levels = (range(index+1) if minority_limit is None else
              [level for level in range(index+1) if min(level,index-level)<=minority_limit])
    if support_profile is not None:
        levels = set(support_profile)
        profile_space = (support_profile,)
    else:
        profile_space = combinations_with_replacement(levels, 4)
    profiles = [profile for profile in profile_space
                if (sum(sums[level]**2 for level in profile)-4*prime)%MODULUS == 0]
    if minority_limit is not None:
        profiles = [profile for profile in profiles if support_profile_possible(prime,orbit_size,profile)
                    and (orbit_size%2 or xor_profile_possible(index,profile))]
    result = {"order":4*prime,"prime":prime,"index":index,"orbit_size":orbit_size,
              "modulus":MODULUS,"normalized_word_count":sum(comb(index,level) for level in levels),
              "sum_profiles":1 if support_profile is not None else comb(len(levels)+3,4),
              "eligible_sum_profiles":len(profiles)}
    if minority_limit is not None:
        result["minority_coset_limit"] = minority_limit
    if support_profile is not None:
        result["support_profile"] = support_profile
    if not profiles:
        return {**result,"distinct_signatures":0,"status":"EXCLUDED"}

    labels = coset_labels(prime, primitive_root(prime), index)
    if minority_limit is not None:
        profiles, stats = prune_sparse_profiles(prime, labels, orbit_size, profiles, stop)
        result.update(stats)
        if profiles is None:
            return {**result, "interrupted": True, "status": "UNKNOWN"}
        result["profiles_after_pruning"] = profiles
        if not profiles:
            return {**result, "distinct_signatures": 0, "status": "EXCLUDED"}
        if profiles_only:
            return {**result, "status": "UNKNOWN"}
    return match_prime_profiles(prime, index, labels, profiles, result, stop)


def match_prime_profiles(prime, index, labels, profiles, result, stop):
    if stop():
        return {**result, "interrupted": True, "status": "UNKNOWN"}
    minority_limit = result.get("minority_coset_limit")
    orbit_size = result["orbit_size"]
    levels = {level for profile in profiles for level in profile}
    if minority_limit is None:
        masks = np.arange(1<<index,dtype=np.int64)
        masks = masks[np.isin(np.bitwise_count(masks),list(levels))]<<1
    else:
        masks = masks_at_levels(index,levels)
    width = index+1
    signs = words_for(masks,np.arange(width)).astype(np.int64)
    counts = np.bincount(labels,minlength=width)
    scores = [np.square(signs@counts)]
    offset = (prime-1)%4
    for orbit in range(1,width):
        if stop():
            return {**result, "interrupted": True, "status": "UNKNOWN"}
        shift = int(np.flatnonzero(labels==orbit)[0])
        pairs = labels.astype(np.int64)*width+np.roll(labels,shift)
        table = np.bincount(pairs,minlength=width**2).reshape(width,width)
        scores.append(np.sum((signs@table)*signs,axis=1)-offset)

    # Adjust the correlation coordinates so every coordinate is 1 mod 4.
    scores = np.asarray(scores).T%MODULUS
    targets = [4*prime,*([-4*offset]*index)]
    if index%2 and index<=15 and "support_profile" not in result:
        found,stats = match_symmetric_cosets(index,masks,scores,targets,stop)
        result["candidate_masks"] = len(masks)
    elif minority_limit is not None and all(profile[1] == 0 for profile in profiles):
        found,stats = match_two_constants(masks,scores,targets,profiles,stop)
        result["candidate_masks"] = len(masks)
    elif minority_limit is not None and orbit_size%2 == 0:
        match = match_xor_buckets if index <= 25 else match_symmetric_profiles
        found,stats = match(index,masks,scores,targets,profiles,stop)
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
    parser.add_argument("--profiles-only", action="store_true",
                        help="apply necessary support conditions before materializing masks")
    parser.add_argument("--support-profile", type=int, nargs=4,
                        help="fix the four negative coset counts for a symmetric search")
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
    if args.profiles_only and args.max_minority_cosets is None:
        parser.error("--profiles-only requires --max-minority-cosets")
    support_profile = tuple(sorted(args.support_profile)) if args.support_profile else ()
    if support_profile and (args.max_minority_cosets is None or
            any(not 0 <= level <= args.coset_index or
                min(level, args.coset_index - level) > args.max_minority_cosets for level in support_profile)):
        parser.error("--support-profile requires four allowable counts for an explicit sparse search")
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
        if support_profile and (prime - 1) // args.coset_index % 2:
            parser.error("--support-profile requires a subgroup containing -1")
        cases.extend((prime,index,args.max_minority_cosets) for index in indices)

    previous = json.loads(args.output.read_bytes()) if args.output.exists() else []
    results = {(case["prime"], case["index"], case.get("minority_coset_limit"),
                tuple(case.get("support_profile", ()))): case for case in previous}
    stopped = (lambda: args.stop_file.exists()) if args.stop_file else (lambda: False)
    for prime,index,minority in cases:
        if stopped():
            return
        key = prime, index, minority, support_profile
        if results.get(key, {}).get("status") in ("PROVED", "EXCLUDED"):
            continue
        answer = search_case(prime, index, stopped, minority, args.profiles_only, support_profile or None)
        results[key] = answer
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(list(results.values()),indent=2)+"\n",encoding="utf-8")
        temporary.replace(args.output)
        print(json.dumps(answer),flush=True)


if __name__ == "__main__":
    main()
