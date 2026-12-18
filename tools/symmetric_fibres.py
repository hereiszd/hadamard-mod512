"""Symmetric quadratic fibres in an unbordered Goethals-Seidel array."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from itertools import product
import json
from pathlib import Path
import numpy as np
from fingerprint_match import Matcher
from search_paley_two_rank4 import primitive_root


def arr(b,domain):
    h=b//2
    x=np.array(list(product(domain,repeat=h+1)),dtype=np.int32)
    return np.hstack((x,x[:,1:][:,::-1]))


def paf(w):
    b=w.shape[1]
    return np.stack([(w*np.roll(w,i,axis=1)).sum(1) for i in range(b//2+1)],axis=1)


def unique_s(b):
    # Williamson quadruples up to word signs, permutation and common multiplication.
    s=arr(b,[1,-1])
    s=s[s[:,0]==1]
    h=paf(s)
    coef=np.random.default_rng(3).integers(-(2**51),2**51,b//2,dtype=np.int64)
    c=h[:,1:]@coef
    pairs=defaultdict(list)
    for i,x in enumerate(c):
        for j,y in enumerate(c[i:],i):
            pairs[x+y].append((i,j))
    mul=[(np.arange(b)*i)%b for i in range(1,b//2+1)]
    def canonical(g):
        return tuple(sorted(tuple(a) for a in g))
    for key,items in pairs.items():
        for i,j in items:
            for k,l in pairs.get(-key,()):
                if j>k or h[[i,j,k,l],1:].sum(0).any():continue
                g=s[[i,j,k,l]]
                if all(canonical(g)<=canonical(g[:,p]) for p in mul):
                    yield g


def scan(b,s,matcher):
    v=arr(b,(0,-1,1))
    pv=paf(v)
    x=np.stack([v@np.stack([np.roll(y,i) for i in range(b//2+1)]).T for y in s])
    weight=np.random.default_rng(934).integers(0,2**64,2*(b//2),dtype=np.uint64)
    codes=[np.column_stack((pv[:,1:],u[:,1:])).astype(np.uint64)@weight for u in x]
    hits,cnt=matcher.search(codes,0)
    for ids in hits:
        target=pv[list(ids)].sum(0)
        rel=sum(a[j] for a,j in zip(x,ids))
        if target[1:].any() or rel[1:].any():continue
        w=int(target[0])
        D=(w-int(rel[0]))//2
        yield w,D,v[list(ids)]


def pair_a(v,matcher):
    b=v.shape[1]
    acts=[]
    for w in v:
        t=np.where(w[:b//2+1]==0)[0]
        a=np.zeros((2**max(0,len(t)-1),b),np.int32)
        if len(t):
            a[:,t[0]]=1
            a[:,t[1:]]=1-2*((np.arange(len(a))[:,None]>>np.arange(len(t)-1))&1)
            a[:,b//2+1:]=a[:,1:b//2+1][:,::-1]
        acts.append(a)
    coef=np.random.default_rng(982).integers(0,2**64,b//2,dtype=np.uint64)
    keys=[paf(a)[:,1:].astype(np.uint64)@coef for a in acts]
    hits,cnt=matcher.search(keys,0)
    for ids in hits:
        a=np.array([w[t] for w,t in zip(acts,ids)])
        if not paf(a).sum(0)[1:].any():return a


def certificate(s,v,a,q):
    b=s.shape[1]
    g=primitive_root(q)
    x=np.stack((s,v+a,v-a),axis=2)
    assert (abs(x)==1).all()
    masks=[sum(1<<i for i,t in enumerate(u.ravel()) if t<0) for u in x]
    label=[0]+[1 if pow(t,(q-1)//2,q)==1 else 2 for t in range(1,q)]
    t=np.arange(b*q)
    w=x[:,t%b,np.array(label)[t%q]].astype(np.int8)
    hist=Counter(int((w*np.roll(w,k,axis=1)).sum()) for k in range(1,b*q))
    assert all(k%512==0 for k in hist)
    return dict(order=4*b*q,q=q,index=2,generator=g,layers=b,masks=masks,paf=sorted(hist.items()),
                status="FOUND")


def study(b,primes,matcher):
    assert b in (11,13,17)
    assert all(q%4==3 and all(q%i for i in range(2,int(q**0.5)+1)) for q in primes)
    for j,s in enumerate(unique_s(b)):
        for w,D,v in scan(b,s,matcher):
            for q in sorted(primes):
                if ((q+1)*w-4*D-4*b)%512:continue
                a=pair_a(v,matcher)
                if a is None:continue
                r=certificate(s,v,a,q)
                r.update(representative=j,N=w,D=D)
                print(r,flush=True)
                out=Path("results")/f"symmetric_fibres_{4*b*q}_i2_20261218.jsonl"
                if not out.exists():
                    out.write_text(json.dumps(r,separators=(',',':'))+"\n",encoding="utf-8",newline="\n")
                else:assert json.loads(out.read_bytes())["masks"]==r["masks"]
                primes.remove(q)
                if not primes:return
        print("completed representative",j,flush=True)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("b",type=int)
    parser.add_argument("q",type=int,nargs="+")
    parser.add_argument("--exe",type=Path,required=True)
    args=parser.parse_args()
    with Matcher(args.exe) as matcher:
        study(args.b,set(args.q),matcher)
