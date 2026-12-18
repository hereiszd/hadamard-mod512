"""Four Walsh components on C2^2 x F827. Search with
all angular columns odd and one odd origin, using exact modular PAF.
"""
from functools import cache
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import numpy as np
from six_lifts import matrices

q,d=827,14
h=(q-1)//d
limit=(1<<d)-1
steps=np.arange(d)
coef=(np.uint64(1)<<(8*np.arange(7,dtype=np.uint64)))
pad=np.uint64(0x80808080808080)
L=np.arange(1<<d)
Lchi=sum(1<<i for i in range(1,d,2))
def rot(u,j):
    return ((u<<j)&limit)|(u>>(d-j))


@cache
def paf(z):
    u=np.column_stack((np.full(len(L),z),1-2*((L[:,None]>>steps)&1))).astype(np.int32)
    return np.column_stack([((u@A)*u).sum(1,dtype=np.int32) for A in matrices(q,d)[1:8]])


@cache
def cat(z,principal,fix,modulus):
    y=L
    if principal:y=y[np.bitwise_count(y)==7]
    if not z:y=y[(y&1)==0]
    if fix:
        y=y[np.logical_and.reduce([y<=rot(y,k) for k in range(1,14)])]
    vals=paf(z)[y]
    assert (vals%2==1).all()
    codes=(((vals-1)//2)%(modulus//2)).astype(np.uint64)@coef
    sig,j=np.unique(codes,return_index=True)
    return y[j],sig


def solve(principal,modulus=256):
    assert modulus in (128,256)
    mask=np.uint64(modulus//2-1)*coef.sum()
    a,b,c,e=[cat(x,principal,j==0,modulus) for j,x in enumerate([1,0 if principal else 2,0,0])]
    print('sizes',principal,*[len(v[0]) for v in (a,b,c,e)],flush=True)
    i,j=np.triu_indices(len(c[1]))
    raw=(c[1][i]+c[1][j])&mask
    order=raw.argsort()
    left=raw[order]
    del raw
    counts=Counter()
    out=[]
    for start in range(0,len(a[1]),100):
        x=a[1][start:start+100]
        u=((x[:,None]+b[1])&mask).ravel()
        k=(-4 if principal else -2)
        target=(pad+np.uint64(k%(modulus//2))*coef.sum()-u)&mask
        if abs(k)%2:raise ValueError()
        # (sum P_i -4)/2, required sum -4 for principal and 0 for all others.
        jj=left.searchsorted(target)
        good=np.flatnonzero(left[jj%len(left)]==target)
        for loc in good:
            p,r=divmod(int(loc),len(b[1]))
            begin=jj[loc]
            end=left.searchsorted(target[loc],side='right')
            for z in order[begin:end]:
                ids=[a[0][start+p],b[0][r],c[0][i[z]],e[0][j[z]]]
                rawp=sum(paf(t)[ix] for t,ix in zip([1,0 if principal else 2,0,0],ids))
                vals=rawp+4*principal
                assert (vals%modulus==0).all()
                counts[tuple(sorted(vals//modulus))]+=1
                out.append([*ids,*list(vals//modulus)])
    out=np.array(out,dtype=np.int32).reshape(-1,11)
    print('solutions',principal,len(out),counts.most_common(5),flush=True)
    tag="m128_" if modulus==128 else ""
    np.savez_compressed(Path('results')/f'walsh_13236_{tag}channels_{int(principal)}.npz',solutions=out)
    return out


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument('--modulus',type=int,choices=[128,256],default=256)
    args=parser.parse_args()
    solve(True,args.modulus)
    solve(False,args.modulus)
