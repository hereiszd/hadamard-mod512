"""Enumerate four-word Goethals-Seidel templates on small cyclic outer groups."""

import argparse
import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

from fibre_correlations import (SIGNS_SPLIT, UNSPLIT, check_split_template, check_unsplit_template,
                                inner_shift_patterns, terms)


DEFAULT = Path("results/product_fibre_templates.json")


def shift_correlations(words,outer,inner,split=False,pattern_class=None):
    residue = inner if pattern_class is None else pattern_class
    character_at_minus_one = -1 if residue%4==3 else 1
    table = np.asarray([[terms(i,j,inner,character_at_minus_one) for j in range(16)] for i in range(16)])
    patterns = np.asarray(inner_shift_patterns(residue,split)).T
    values = []
    for s in range(outer//2+1):
        data = table[words,np.roll(words,-s,axis=1)].sum(axis=1)@patterns
        # At outer shift zero the nonzero inner classes coincide for an odd character.
        off_zero = data[:,1:2] if not split and character_at_minus_one == -1 else data[:,1:]
        values.append(data if s else off_zero)
    return np.concatenate(values,axis=1)


def search_words(outer,scope,split):
    options = tuple(range(16)) if split else UNSPLIT
    if scope=="free":
        return np.asarray(list(product(options,repeat=outer)),dtype=np.int64)
    opposite = {i:i for i in options}
    if scope=="symmetric":
        opposite = {i:SIGNS_SPLIT.index((a,c,b,c)) for i in UNSPLIT
                    for a,b,c,_ in (SIGNS_SPLIT[i],)}
    central = [i for i,j in opposite.items() if i==j]
    return np.asarray([[first,*half,*(opposite[i] for i in reversed(half))]
                       for first in central for half in product(options,repeat=outer//2)],dtype=np.int64)


def pack(values):
    chunks = []
    for first in range(0,values.shape[1],7):
        block = values[:,first:first+7]
        powers = np.left_shift(np.int64(1),8*np.arange(block.shape[1],dtype=np.int64))
        chunks.append(block@powers)
    return np.stack(chunks,axis=1)


def ordered_keys(values):
    if values.shape[1]==1:
        return values[:,0]
    dtype = np.dtype([(f"part{i}",np.int64) for i in range(values.shape[1])])
    return np.ascontiguousarray(values).view(dtype).ravel()


def search(outer,inner,words,origin,slope,scope,split):
    """Match packed correlations with a carry bit reserved for each coordinate."""
    numerator = outer*inner - (origin + inner*slope)
    if np.any(numerator%4):
        raise ValueError("a periodic Hamming distance has the wrong parity")
    weights = pack(numerator//4 % 128)
    keys,witnesses = np.unique(weights,axis=0,return_index=True)
    places = pack(np.ones((1,origin.shape[1]),dtype=np.int64))[0]
    mask = 127*places
    target = (128+(outer*inner)%128)*places
    a,b = np.triu_indices(len(keys))
    pairs = (keys[a]+keys[b]) & mask
    pair_keys = ordered_keys(pairs)
    indexes = (np.argsort(pair_keys) if pairs.shape[1]==1 else
               np.lexsort(tuple(pairs[:,i] for i in range(pairs.shape[1]-1,-1,-1))))
    sorted_pairs = pair_keys[indexes]
    record = {"outer":outer,"inner_mod512":inner,"scope":scope,"split_inner":split,"word_count":len(words),
              "distinct_word_signatures":len(keys),"pairs_checked":len(pairs)}
    for first in range(0,len(pairs),32768):
        block = pairs[first:first+32768]
        desired = ordered_keys((target-block) & mask)
        positions = np.searchsorted(sorted_pairs,desired).clip(max=len(sorted_pairs)-1)
        found = np.flatnonzero(sorted_pairs[positions]==desired)
        if len(found):
            k = int(found[0])
            i,j = first+k,int(indexes[positions[k]])
            selected = words[witnesses[[a[i],b[i],a[j],b[j]]]]
            count = shift_correlations(selected,outer,inner,split).sum(axis=0)
            if np.any(count%512):
                raise ValueError("the pairing disagrees with a direct shift check")
            return {**record,"status":"PROVED","types":selected.tolist()}
    return {**record,"status":"EXCLUDED"}


def replay(records):
    for case in records:
        if case["status"] != "PROVED":
            continue
        check = check_split_template if case.get("split_inner",False) else check_unsplit_template
        if not check(case["outer"],case["inner_mod512"],case["types"],512):
            raise ValueError("the certified template failed on its shift representatives")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--outer",type=int,nargs="+",choices=(3,5,7,9),default=(3,5))
    parser.add_argument("--scope",choices=("free","reflection","symmetric"),default="free")
    parser.add_argument("--split-inner",action="store_true")
    parser.add_argument("--inner-mod512",type=int,nargs="+",default=range(3,512,4))
    parser.add_argument("--replay",action="store_true")
    args = parser.parse_args()
    suffix = "" if args.scope=="free" else f"_{args.scope}"
    output = args.output or DEFAULT.with_stem(f"{DEFAULT.stem}{suffix}{'_split' if args.split_inner else ''}")
    if args.replay:
        records = json.loads(output.read_bytes())
    else:
        records = []
        for outer in args.outer:
            if (args.scope=="free" and outer>(3 if args.split_inner else 5) or
                args.split_inner and (args.scope=="symmetric" or outer>5)):
                parser.error("supported split searches are free at outer 3 and reflected at outer 3 or 5")
            words = search_words(outer,args.scope,args.split_inner)
            projections = {}
            for inner in sorted({q%512 for q in args.inner_mod512}):
                if inner%2 == 0 or inner%4 == 1 and (args.split_inner or args.scope=="symmetric"):
                    parser.error("split and jointly symmetric searches require inner lengths 3 modulo 4")
                if inner%8 not in projections:
                    origin = shift_correlations(words,outer,0,args.split_inner,inner%8)
                    slope = shift_correlations(words,outer,1,args.split_inner,inner%8)-origin
                    projections[inner%8] = origin,slope
                origin,slope = projections[inner%8]
                records.append(search(outer,inner,words,origin,slope,args.scope,args.split_inner))
    replay(records)
    if not args.replay:
        temporary = output.with_suffix(".tmp")
        temporary.write_text(json.dumps(records,indent=2)+"\n",encoding="utf-8")
        temporary.replace(output)
    print(json.dumps({p:dict(Counter(r["status"] for r in records if r["outer"]==p))
                      for p in sorted({r["outer"] for r in records})}))


if __name__ == "__main__":
    main()
