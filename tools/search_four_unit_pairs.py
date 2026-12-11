"""Screen four-pair cores and larger cores with prescribed unit doubling points."""

import argparse
from collections import Counter
from functools import cache, lru_cache
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
import json

import numpy as np

from check_cyclic_nonunit_triples import normalizers
from check_cyclic_unit_triples import doubles, pair, unit_inverses
from check_near_skew_doubling_triples import divisors, quotient_exceptions
from replay_cyclic_2876_three_pairs import fast_search, inverse_support
from research_budget import Budget, add_budget_arguments
from resume_research_queue import load, save
from search_cyclic_asymmetry import full_check


@cache
def quotient_table(size, fixed_mask, budget):
    length = size//2+1
    table = np.zeros((length,length,length),dtype=bool)
    known = {}
    points = [0]+[1 << x for x in range(1,length)]
    for iteration,(a,b,c) in enumerate(combinations_with_replacement(range(length),3)):
        if iteration%128==0:
            budget.check()
        code = fixed_mask ^ points[a] ^ points[b] ^ points[c]
        if code not in known:
            exceptions = []
            rest = code
            while rest:
                bit = rest & -rest
                exceptions.append(bit.bit_length()-1)
                rest ^= bit
            known[code] = bool(inverse_support(size,tuple(exceptions))[0])
        value = known[code]
        table[a,b,c] = table[a,c,b] = table[b,a,c] = table[b,c,a] = table[c,a,b] = table[c,b,a] = value
    return table


def canonical(positions, size, inverses):
    anchor = positions[0]
    if anchor!=1:
        return not any(tuple(sorted(pair(u*x,size) for x in positions)) < positions
                       for t in positions for u in normalizers(anchor,t,size))
    for u in positions[1:]:
        inverse = inverses[u]
        if inverse and tuple(sorted(pair(inverse*x,size) for x in positions)) < positions:
            return False
    return True


@lru_cache(maxsize=65536)
def quotient_accepted(divisor, exceptions):
    return bool(inverse_support(divisor,exceptions)[0])


def test_second(order, prefix, second, c, d, tables, inverses, doubling, budget, extra_quotients):
    size = order-1
    counts = Counter(raw_normalized_tuples=len(c))
    per_quotient = {}
    for divisor, table, reduced in tables:
        budget.check()
        keep = table[reduced[second],reduced[c],reduced[d]]
        per_quotient[str(divisor)] = len(keep)-int(np.count_nonzero(keep))
        c,d = c[keep],d[keep]
        if not len(c):
            break
    counts["accepted_by_quotients"] = len(c)
    undecided = []
    weights = masks = 0
    for third,fourth in zip(c.tolist(),d.tolist(),strict=True):
        budget.check()
        points = tuple(sorted((*prefix,second,third,fourth)))
        if len(prefix)==1:
            if not canonical(points,size,inverses):
                counts["noncanonical_after_quotients"] += 1
                continue
            if order in (2876,3004) and any(inverses[x] and doubling[x]!=x and doubling[x] in points for x in points):
                counts["previously_excluded_unit_doubling"] += 1
                continue
            if prefix[0]>1 and order==3004:
                edges = {frozenset((x,doubling[x])) for x in points if doubling[x]!=x and doubling[x] in points}
                if len(edges)>=2:
                    counts["previously_excluded_two_doublings"] += 1
                    continue
        else:
            units = []
            for x in points[1:]:
                if inverses[x] and doubling[x] in points and (len(prefix)==2 or doubling[doubling[x]] in points):
                    units.append(x)
            if any(tuple(sorted(pair(inverses[u]*x,size) for x in points)) < points for u in units):
                counts["noncanonical_after_quotients"] += 1
                continue
        if q := next((q for q in extra_quotients if not quotient_accepted(q,quotient_exceptions(points,q))),None):
            key = str(q)
            per_quotient[key] = per_quotient.get(key,0)+1
            counts["excluded_by_additional_quotient"] += 1
            continue
        result, _ = fast_search(order,points,budget.stop)
        if result["status"]=="CHECKPOINT":
            raise InterruptedError("support search interrupted")
        counts[result["status"]] += 1
        weights += result.get("weight_compatible",0)
        masks += result.get("examined",0)
        if result["status"] in ("PROVED","NOT_ENUMERATED"):
            evidence = {"pairs":points,**result}
            if result["status"]=="PROVED":
                evidence["matrix"] = full_check(size,None,int(result["positive_support_hex"],16),
                                                skew_exceptions=points)
            undecided.append(evidence)
    return {"second":second,"counts":dict(counts),"quotient_exclusions":per_quotient,
            "parity_supports_examined":masks,"weight_compatible_supports":weights,"residual":undecided}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(2876,3004,5892), required=True)
    parser.add_argument("--anchor", type=int, default=1)
    chain = parser.add_mutually_exclusive_group()
    chain.add_argument("--five-with-unit-edge", action="store_true")
    chain.add_argument("--six-with-unit-chain", action="store_true")
    parser.add_argument("--extra-quotients", type=int, nargs="+", default=())
    parser.add_argument("--first-second", type=int)
    parser.add_argument("--last-second", type=int)
    parser.add_argument("--output", type=Path, required=True)
    add_budget_arguments(parser)
    args = parser.parse_args()
    order = args.order
    size = order-1
    half = size//2
    anchor = args.anchor
    if (args.five_with_unit_edge or args.six_with_unit_chain) and anchor!=1:
        parser.error("the unit edge or chain must be normalized to start at 1")
    prefix = (1,2,4) if args.six_with_unit_chain else (1,2) if args.five_with_unit_edge else (anchor,)
    candidates = [i for i in range(anchor+1,half+1) if i not in prefix and gcd(i,size)>=anchor]
    if anchor<1 or size%anchor or len(candidates)<3:
        parser.error("the anchor must be a proper divisor with at least three eligible points")
    if any(q<=1 or q>=size or size%q for q in args.extra_quotients):
        parser.error("each additional quotient must be a proper nontrivial divisor")
    first = candidates[0] if args.first_second is None else args.first_second
    last = candidates[-3] if args.last_second is None else args.last_second
    if first not in candidates or last not in candidates[:-2] or first>last:
        parser.error("invalid second-pair range")
    seconds = [x for x in candidates if first<=x<=last]
    header = {"order":order,"group":[size],"first_second":first,"last_second":last,
              "scope":"four equal opposite pairs including a unit, with the unit normalized to 1"}
    if order in (2876,3004):
        header["previous_unit_doubling_receipt"] = "results/cyclic_four_unit_doubling_20261210.jsonl"
    if anchor!=1:
        header.update(anchor=anchor,scope="four equal opposite pairs with minimum gcd equal to the anchor")
        if order in (2876,3004):
            header["previous_two_doublings_receipt"] = "results/cyclic_four_two_doublings_hour_20261210.jsonl"
    if args.five_with_unit_edge:
        header.update(prefix=list(prefix),scope="five equal opposite pairs including a unit doubling edge")
        header.pop("previous_unit_doubling_receipt",None)
    if args.six_with_unit_chain:
        header.update(prefix=list(prefix),scope="six equal opposite pairs including a unit doubling chain of length two")
        header.pop("previous_unit_doubling_receipt",None)
    if args.extra_quotients:
        header["extra_quotients"] = list(args.extra_quotients)
    output = args.output
    log = output.with_suffix(".jsonl")
    if output.exists() and any(load(output)[k]!=v for k,v in header.items()):
        parser.error("the previous scope parameters differ")
    rows = [] if not log.exists() else [json.loads(line) for line in log.read_bytes().splitlines()]
    if [x["second"] for x in rows] != seconds[:len(rows)]:
        raise ValueError("the completed scopes are not a contiguous prefix")
    budget = Budget(args)
    inverses,doubling = unit_inverses(size),doubles(size)
    params = np.arange(half+1,dtype=np.int16)
    next_second = seconds[len(rows)] if len(rows)<len(seconds) else None
    totals, all_quotients = Counter(), Counter()
    for row in rows:
        totals.update(row["counts"])
        all_quotients.update(row["quotient_exclusions"])
    status = "complete"

    def checkpoint(state, **extra):
        save(output,{**header,"state":state,"next_second":next_second,"completed_seconds":len(rows),
                     "counts":dict(totals),"quotient_exclusions":dict(all_quotients),"receipt":log.as_posix(),**extra})

    try:
        budget.check(force=True)
        tables = []
        for q in divisors(size):
            local = gcd(anchor,q)
            points = params.astype(np.int32)
            if local<q:
                local_anchor = pair(anchor,q)
                scale = normalizers(local,local_anchor,q)[0]
                points *= scale
            rem = points % q
            reduced = np.minimum(rem,q-rem)
            fixed_mask = 0
            for x in prefix:
                if reduced[x]:
                    fixed_mask ^= 1 << int(reduced[x])
            tables.append((q,quotient_table(q,fixed_mask,budget),reduced))
        i,j = np.triu_indices(len(candidates),1)
        values = np.asarray(candidates,dtype=np.int16)
        c,d = values[i],values[j]
        for count,second in enumerate(seconds[len(rows):],len(rows)):
            budget.check(force=count%25==0)
            offset = int(np.searchsorted(c,second,side="right"))
            result = test_second(order,prefix,second,c[offset:],d[offset:],tables,inverses,doubling,budget,
                                 args.extra_quotients)
            with log.open("a",encoding="utf-8",newline="\n") as stream:
                stream.write(json.dumps(result)+"\n")
            rows.append(result)
            totals.update(result["counts"])
            all_quotients.update(result["quotient_exclusions"])
            next_second = seconds[count+1] if count+1<len(seconds) else None
            if (count+1)%10==0:
                checkpoint("running")
                print(json.dumps({"second":second,**dict(totals)}),flush=True)
            if result["counts"].get("PROVED"):
                status = "witness"
                break
    except InterruptedError as error:
        checkpoint("interrupted",stop_reason=str(error))
        return
    checkpoint(status)
    print(json.dumps({"state":status,**dict(totals)}),flush=True)


if __name__ == "__main__":
    main()
