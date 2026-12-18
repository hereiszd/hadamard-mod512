"""Align distinct GS quadruples by flips and permutation, preserving multiplicities."""
import json,sys
from itertools import product
from math import prod
from pathlib import Path
from multigroup_profiles import key,align

def read(name):
    if name.startswith('p'):
        d=json.loads(Path(f'results/product_groups_20261218/product_group_{name}_20261218.json').read_bytes())
        q=prod(d['factors'])
        return q,d['factors']+d['polys'],d['indices'],d['masks'],d['weights'],prod(i+1 for i in d['indices'])
    d=json.loads(Path(f'results/large_cycle_{name}_20261218.jsonl').read_bytes().splitlines()[-1])
    q=d['p']
    return q,d['generator'],d['d'],d['masks'],[i*((q-1)//d['d']) for i in d['weights']],d['d']+1

def combine(n,args):
    opts=[]
    for token in args:
        copies,name=token.split('*')
        q,g,d,masks,w,width=read(name)
        variants={}
        for flips in product((0,1),repeat=4):
            v=[q-i if f else i for i,f in zip(w,flips)]
            if (sum(v)-n//4)%128:continue
            x=[m^((2**width-1)*f) for m,f in zip(masks,flips)]
            variants[key(v)]=(int(copies),q,g,d,tuple(x[i] for i in align(v)))
        opts.append(variants)
    k=min(set.intersection(*(set(v) for v in opts)))
    out=tuple(v[k] for v in opts)
    assert sum(c*q for c,q,*_ in out)*4==n
    return out

if __name__=='__main__':
    n=int(sys.argv[1])
    print(n,combine(n,sys.argv[2:]))
