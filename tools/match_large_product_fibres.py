"""Match free unsplit quadratic fibres by support profiles and autocorrelation."""

import argparse
import json
from collections import defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
from time import monotonic

import numpy as np

from correlation_pairs import paired_chunks
from fibre_correlations import SIGNS_SPLIT, TYPES, UNSPLIT, check_unsplit_template
from reduction import prime_power
from search_product_fibres import fibre_library, verify
from search_product_templates import shift_correlations


def admissible_sectors(outer,inner):
    for n in range(4*outer+1):
        residual = (4*outer*inner-(inner+1)*n)%512
        if residual%4 == 0 and residual//4 <= 4*outer-n:
            yield n,residual//4


def canonical_words(outer,inner):
    """Independent sign changes, outer translations and total inversion preserve PAF."""
    count = 1<<(3*outer)
    powers = np.arange(outer-1,-1,-1,dtype=np.int32)*3
    codes = np.arange(count,dtype=np.int32)
    digits = ((codes[:,None]>>powers)&7).astype(np.int8)
    opposite = np.arange(len(UNSPLIT),dtype=np.int32)
    if inner%4 == 3:
        opposite = np.asarray([UNSPLIT.index(SIGNS_SPLIT.index((a,c,b,c)))
                               for i in UNSPLIT for a,b,c,_ in (SIGNS_SPLIT[i],)],dtype=np.int32)
    reflected = opposite[digits[:,::-1]]@(1<<powers)
    smaller = codes.copy()
    for images in (codes,reflected):
        for _ in range(outer):
            np.minimum(smaller,images,out=smaller)
            np.minimum(smaller,(count-1)^images,out=smaller)
            images = (images>>3)|((images&7)<<(3*(outer-1)))
    return np.asarray(UNSPLIT,dtype=np.int8)[digits[smaller==codes]]


def profile_words(outer,n_limit,l_limit):
    """Normalize the role pattern by outer rotation and total inversion before signs."""
    roles = [[],[],[]]
    for i in UNSPLIT:
        _,v,d,_ = TYPES[i]
        roles[2 if v else int(d!=0)].append(i)
    for pattern in product(range(3),repeat=outer):
        n,l = pattern.count(2),pattern.count(1)
        if n>n_limit or l>l_limit:
            continue
        reverse = pattern[::-1]
        if any(p[s:]+p[:s]<pattern for p in (pattern,reverse) for s in range(outer)):
            continue
        choices = [np.asarray(roles[r],dtype=np.int8) for r in pattern]
        choices[0] = choices[0][choices[0]<8]
        count = int(np.prod([len(c) for c in choices]))
        numbers = np.arange(count,dtype=np.int32)
        words = np.empty((count,outer),dtype=np.int8)
        for x in range(outer-1,-1,-1):
            numbers,digit = np.divmod(numbers,len(choices[x]))
            words[:,x] = choices[x][digit]
        yield words


def signatures(outer,inner,sector,stopped):
    batches = (canonical_words(outer,inner),) if outer==7 else profile_words(outer,*sector)
    data_blocks,word_blocks = [],[]
    style = (outer*inner)%4
    for words in batches:
        if stopped():
            return None
        profiles = np.asarray(TYPES,dtype=np.int16)[words]
        n = np.square(profiles[:,:,1]).sum(axis=1)
        l = (np.square(profiles[:,:,2]).sum(axis=1)-n)//4
        paf = shift_correlations(words,outer,inner)
        if np.any(paf%4!=style):
            raise ValueError("fibre signature has the wrong modulo-four residue")
        coordinates = ((paf-style)//4)%128
        data,witnesses = np.unique(np.column_stack((n,l,coordinates)).astype(np.int16),axis=0,return_index=True)
        data_blocks.append(data)
        word_blocks.append(words[witnesses])
    if len(data_blocks)==1:
        return data_blocks[0],word_blocks[0]
    data,witnesses = np.unique(np.concatenate(data_blocks),axis=0,return_index=True)
    return data,np.concatenate(word_blocks)[witnesses]


def partition(data,outer,target_n,target_l,pivot,stopped):
    keys = (data[:,0].astype(np.int32)*(outer+1)+data[:,1])*128+data[:,2+pivot]
    order = np.argsort(keys)
    values = keys[order]
    spans = np.split(order,np.flatnonzero(values[1:]!=values[:-1])+1)
    groups = []
    for subset in spans:
        n,l,v = (int(data[subset[0],k]) for k in (0,1,2+pivot))
        groups.append((n,l,v,subset))
    possible = {(n,l) for n,l,_,_ in groups}
    shapes = {(a+c,b+d) for a,b in possible for c,d in possible}
    buckets,counts = defaultdict(list),defaultdict(int)
    for left,right in combinations_with_replacement(range(len(groups)),2):
        if left==right and stopped():
            return None
        n,l,v,x = groups[left]
        nn,ll,vv,y = groups[right]
        if (target_n-n-nn,target_l-l-ll) not in shapes:
            continue
        key = n+nn,l+ll,(v+vv)%128
        same = left==right
        buckets[key].append((x,y,same))
        counts[key] += len(x)*(len(x)+1)//2 if same else len(x)*len(y)
    return buckets,counts


def search(outer,inner,sector,previous,seconds,stop_file,symbolic):
    end = monotonic()+seconds
    n_total,l_total = sector
    order = 4*outer*inner
    initial = {"order":order,"group":[outer,inner],"modulus":512,"point":None,
               "sector":list(sector),"completed_buckets":0,"full_vector_checks":0}

    def stopped():
        return monotonic()>=end or (stop_file is not None and stop_file.exists())

    # Every word subtracts the same residue before dividing its PAF by four.
    residue = (-(outer*inner%4))%128
    computed = signatures(outer,inner,sector,stopped)
    if computed is None:
        return {**(previous or initial),"status":"UNKNOWN","setup_interrupted":True}
    data,words = computed
    use = (data[:,0]<=n_total)&(data[:,1]<=l_total)
    data,words = data[use],words[use]
    values = data[:,2:]
    ranked = sorted(range(values.shape[1]),key=lambda j:-len(np.unique(values[:,j])))
    pivot = ranked[0]
    projection = ranked[1:9]
    grouped = partition(data,outer,n_total,l_total,pivot,stopped)
    if grouped is None:
        return {**(previous or initial),"status":"UNKNOWN","setup_interrupted":True}
    blocks,counts = grouped

    def complement(key):
        a,b,v = key
        return n_total-a,l_total-b,(residue-v)%128

    candidates = [key for key in sorted(counts) if complement(key) in counts and key<=complement(key)]
    result = (previous if previous and "total_buckets" in previous else None) or {
        **initial,"distinct_signatures":len(data),"pivot":pivot,"total_buckets":len(candidates)
    }
    result.pop("setup_interrupted",None)
    if (result["order"]!=order or result["sector"]!=list(sector) or result["distinct_signatures"]!=len(data)
            or result["pivot"]!=pivot or result["total_buckets"]!=len(candidates)):
        raise ValueError("incompatible bucket checkpoint")
    encoded = np.zeros(len(words),dtype=np.uint64)
    for lane,col in enumerate(projection):
        encoded |= values[:,col].astype(np.uint64)<<(8*lane)
    mask = np.uint64(sum(127<<(8*lane) for lane in range(len(projection))))
    guarded = np.uint64(sum((128+residue)<<(8*lane) for lane in range(len(projection))))
    index_type = np.uint32 if len(words)<=65_536 else np.uint64

    for i in range(result["completed_buckets"],len(candidates)):
        key = candidates[i]
        other = complement(key)
        if counts[key]>counts[other]:
            key,other = other,key
        if stopped():
            return {**result,"status":"UNKNOWN"}
        keys = np.empty(counts[key],dtype=np.uint64)
        ids = np.empty(counts[key],dtype=index_type)
        written = 0
        for chunk,indices in paired_chunks(blocks[key],encoded,mask):
            if stopped():
                return {**result,"status":"UNKNOWN"}
            end_slot = written+len(chunk)
            keys[written:end_slot],ids[written:end_slot] = chunk,indices
            written = end_slot
        if written!=len(keys):
            raise ValueError("pair bucket did not contain its counted entries")
        perm = np.argsort(keys)
        keys,ids = keys[perm],ids[perm]
        for chunk,indices in paired_chunks(blocks[other],encoded,mask):
            if stopped():
                return {**result,"status":"UNKNOWN"}
            wanted = (guarded-chunk)&mask
            low = np.searchsorted(keys,wanted)
            high = np.searchsorted(keys,wanted,side="right")
            for j in np.flatnonzero(low<high):
                a,b = np.divmod(ids[low[j]:high[j]],len(words))
                c,d = divmod(int(indices[j]),len(words))
                valid = np.flatnonzero(np.all((values[a]+values[b]+values[c]+values[d])%128==residue,axis=1))
                result["full_vector_checks"] += len(a)
                if len(valid):
                    j = valid[0]
                    types = words[[int(a[j]),int(b[j]),c,d]].tolist()
                    if not check_unsplit_template(outer,inner,types,512):
                        raise ValueError("the complementary pairs fail the symbolic replay")
                    if symbolic:
                        return {**result,"status":"PROVED","types":types}
                    signs = fibre_library(inner)[types].reshape(4,-1)
                    return {**result,"status":"FEASIBLE","types":types,**verify(signs,(outer,inner),512)}
        result["completed_buckets"] = i+1
    return {**result,"status":"INFEASIBLE"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outer",type=int,choices=(7,9,11),default=7)
    parser.add_argument("--inner",type=int,default=283)
    parser.add_argument("--sector",type=int,nargs=2,required=True)
    parser.add_argument("--seconds",type=float,default=2100)
    parser.add_argument("--symbolic",action="store_true")
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--stop-file",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    power = prime_power(args.inner)
    if args.inner%2!=1 or not power or (power[1]!=1 and not args.symbolic):
        parser.error("full replay uses an odd prime inner order, and symbolic replay accepts odd prime powers")
    if tuple(args.sector) not in set(admissible_sectors(args.outer,args.inner)):
        parser.error("choose an admissible opposite-class and origin-defect sector")
    prior = json.loads(args.output.read_bytes()) if args.resume and args.output.exists() else None
    if prior and (prior["group"]!=[args.outer,args.inner] or prior["sector"]!=args.sector):
        parser.error("the checkpoint is for a different group or sector")
    if prior and prior["status"] in ("FEASIBLE","PROVED","INFEASIBLE"):
        print(json.dumps({k:v for k,v in prior.items() if k not in ("types","full_matrix")}),flush=True)
        return
    started = monotonic()
    result = search(args.outer,args.inner,args.sector,prior,args.seconds,args.stop_file,args.symbolic)
    result["elapsed_seconds"] = monotonic()-started
    temporary = args.output.with_suffix(".tmp")
    temporary.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    temporary.replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ("types","full_matrix")}),flush=True)


if __name__=="__main__":
    main()
