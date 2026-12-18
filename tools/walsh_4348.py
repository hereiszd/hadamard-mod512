"""Search the twelve-row frame on C2^2 x F271 in four Walsh coordinates.
The zero mode must have correlation 512 away from 0. Each other mode has -4.
The columns of H4/2 are inverted by a four-way parity constraint.
"""
from argparse import ArgumentParser
from functools import cache,lru_cache
from itertools import combinations, combinations_with_replacement, product
import json
import math
from pathlib import Path
from time import monotonic
import numpy as np

from six_lifts import matrices
from fingerprint_match import Matcher

Q=271
D=10
WALSH=np.array([[(-1)**((i&j).bit_count()) for j in range(4)] for i in range(4)],dtype=np.int16)
ROOT=Path("results")
MULT=np.random.default_rng(4348).integers(0,2**64,6,dtype=np.uint64)


def variants(total):
    for r in product(range(11),repeat=4):
        z=10-sum(r)
        if z<0:continue
        if sum(k*t for k,t in zip((-2,-1,1,2),r))!=total:continue
        cost=sum(k*k*t for k,t in zip((-2,-1,1,2),r))
        num=math.factorial(10)//(math.factorial(z)*math.prod(math.factorial(t) for t in r))
        yield cost,r,num


def profiles():
    x=list(variants(4))
    y=list(variants(12))
    for a in combinations_with_replacement(x,3):
        for b in y:
            t=(*a,b)
            if sum(r[0] for r in t)!=40:continue
            yield t


def choices(shape):
    yield (1,1,1,-2)
    yield (-1,-1,2,-1)
    for j in range(3):
        if j and shape[j]==shape[j-1]:continue
        yield tuple(-2 if i==j else (1 if i<3 else -1) for i in range(4))


def paf(u):
    return np.column_stack([((u@A)*u).sum(1,dtype=np.int32) for A in matrices(Q,D)[:6]])


def multiset(counts,values):
    # Materialize distinct length-10 permutations without a factorial-sized list.
    if len(counts)==1:return np.full((1,counts[0]),values[0],dtype=np.int16)
    n=sum(counts)
    incl=np.array(list(combinations(range(n),counts[0])),dtype=np.int32)
    rest=np.ones((len(incl),n),bool)
    rest[np.arange(len(incl))[:,None],incl]=False
    suffix=multiset(counts[1:],values[1:])
    u=np.full((len(incl),len(suffix),n),values[0],dtype=np.int16)
    u[np.broadcast_to(rest[:,None,:],u.shape)]=np.tile(suffix.ravel(),len(incl))
    return u.reshape(len(incl)*len(suffix),n)


@lru_cache(maxsize=40)
def principal(shape,origin,rotate):
    u=multiset((*shape,10-sum(shape)),(-2,-1,1,2,0))
    radix=5**np.arange(D)
    val=u@radix
    for j in (range(1,D) if rotate else [5]):
        mask=val<=np.roll(u,j,axis=1)@radix
        val=val[mask]
        u=u[mask]
    u=np.column_stack((np.full(len(u),origin),u)).astype(np.int16)
    h=paf(u)
    return u,h,h.astype(np.uint64)@MULT


@lru_cache(maxsize=512)
def nonprincipal(odd,empty,origin):
    # The central value is 1 for three words, zero for the other.
    a=[j for j in range(10) if odd>>j&1]
    b=[j for j in range(10) if empty>>j&1]
    aa=np.array(list(product((1,-1),repeat=len(a))),np.int16)
    bb=np.array(list(product((0,-2,2),repeat=len(b))),np.int16)
    i,j=np.where((aa.sum(1)[:,None]+bb.sum(1))==0)
    u=np.zeros((len(i),11),np.int16)
    u[:,0]=origin
    u[:,np.array(a,dtype=int)+1]=aa[i]
    u[:,np.array(b,dtype=int)+1]=bb[j]
    h=paf(u)
    return u,h,h.astype(np.uint64)@MULT


def candidates(cats,goal,matcher):
    fp=goal.astype(np.uint64)@MULT
    hits,work=matcher.search([x[2] for x in cats],fp)
    if not hits:return np.empty((0,4,11),np.int16),work
    p=np.array(hits).T
    ok=(sum(x[1][i] for x,i in zip(cats,p))==goal).all(1)
    return np.stack([x[0][i[ok]] for x,i in zip(cats,p)],axis=1),work


def xor3(vals,target):
    order=vals.argsort()
    u=vals[order]
    for start in range(0,len(u),max(1,200000//len(u))):
        z=u[start:start+max(1,200000//len(u))]
        wanted=(z[:,None]^u^target).ravel()
        i=u.searchsorted(wanted)
        ok=np.flatnonzero(u[i.clip(max=len(u)-1)]==wanted)
        if len(ok):
            j=ok[0]
            x,y=divmod(j,len(u))
            return order[[start+x,y,i[j]]]


def join(f,matcher):
    scale=np.where(abs(f[:,0])==1,-f[:,0],1)
    bits=1<<np.arange(10)
    odd=(f[:,1:]%2)@bits
    empty=(f[:,1:]==0)@bits
    cats=[nonprincipal(o,e,int(abs(a)==1)) for o,e,a in zip(odd,empty,f[:,0])]
    other,work=candidates(cats,np.array([1083]+[-4]*5),matcher)
    if not len(other):return None,0,work
    radix=1<<np.arange(40,dtype=np.int64)
    # Each empty cell needs one |2|. Their total number across the three
    # channels is fixed by the energy, so odd parity ensures exactly one.
    t=f[:,1:]*scale[:,None]
    target=(((abs(t)==1)&(t>0))|(t==0)).ravel()@radix
    codes=other[:,:,1:].reshape(-1,40)
    packed=((codes==-1)|(abs(codes)==2))@radix
    uniq,ids=np.unique(packed,return_index=True)
    v=xor3(uniq,target)
    if v is None:return None,len(uniq),work
    g=other[ids[v]]
    g[2]*=scale[:,None]
    w=np.stack([f,*g],axis=1)
    y=WALSH@w
    assert (abs(y)==2).all()
    return y//2,len(uniq),work


def recover(w):
    # Match the compressed 1916 frame by individual word signs and translations.
    from search_hanson_border import read_border,check_compressed
    q,g,c,d,blocks,z,digest=read_border(1916)
    out=[]
    pool=list(w)
    for u in z:
        found=False
        for i,x in enumerate(pool):
            for shift,sg in product(range(4),(1,-1)):
                t=x[np.arange(4)^shift]*sg
                line=t[:,0]+27*t[:,1:].sum(1)
                if len(set(line-u))==1:
                    found=True
                    break
            if found:break
        assert found
        out.append(t)
        pool.pop(i)
    a=np.stack(out)
    comp=a[:,:,0]+27*a[:,:,1:].sum(2)
    check_compressed(comp,blocks,q,271,512)
    hist=sum(np.stack([((row@A)*row[np.arange(4)^k]).sum() for A in matrices(Q,D)
                      for k in range(4)]) for row in a).reshape(11,4)
    assert hist[0].tolist()==[4336,4,4,4] and (hist[1:]==[500,516,516,516]).all()
    masks=[sum(1<<i for i,u in enumerate(x.ravel()) if u<0) for x in a]
    return dict(order=4348,frame=1916,border_source_sha256=digest,group=[2,2,271],
                index=10,masks=masks,layer_sums=comp.tolist(),status="FOUND")


def study(path,matcher):
    start=monotonic()
    rows=list(map(json.loads,path.read_bytes().splitlines())) if path.exists() else []
    if any(r["status"]=="FOUND" for r in rows):return
    profiles_sorted=sorted(profiles(),key=lambda p:math.prod(u[-1] for u in p))
    done={(x["profile"],tuple(x["centre"])) for x in rows}
    for k,prof in enumerate(profiles_sorted):
        shape=tuple(a[1] for a in prof)
        fixed=max(range(4),key=lambda j:prof[j][2])
        for s in choices(shape):
            if (k,s) in done:continue
            cats=[principal(r,h,j==fixed) for j,(r,h) in enumerate(zip(shape,s))]
            hits,count=candidates(cats,np.array([1087]+[512]*5),matcher)
            item=dict(profile=k,shape=shape,centre=s,principal_hits=len(hits),pairs=count,checked=0,
                      nonprincipal_hits=0,nonprincipal_pairs=0,status="NO_HIT")
            seen=set()
            for f in hits:
                # Equal centres can be permuted, and x -> -x can be
                # applied to any whole word.
                key=tuple(sorted(map(tuple,f.tolist())))
                if key in seen:continue
                seen.add(key)
                y,t,c=join(f,matcher)
                item["checked"]+=1
                item["nonprincipal_hits"]+=t
                item["nonprincipal_pairs"]+=c
                if y is not None:
                    item.update(recover(y))
                    break
            with path.open("a",encoding="utf-8",newline="\n") as out:
                out.write(json.dumps(item,separators=(",",":"))+"\n")
            if len(hits) or k%5==0:print(item,round(monotonic()-start,2),flush=True)
            if item["status"]=="FOUND":return


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--exe",type=Path,required=True)
    ap.add_argument("--path",type=Path,default=ROOT/"walsh_4348_1916_i10_20261218.jsonl")
    args=ap.parse_args()
    with Matcher(args.exe) as matcher:study(args.path,matcher)
