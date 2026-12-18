"""Exact Gram positivity filters for C6 x prime, index 2 or 4."""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import argparse
import math
import json
import numpy as np
from six_layers import targets
from coset_rigidity import forms
from search_paley_two_rank4 import primitive_root


@cache
def waves(q,d,scale=4096):
    # Integer real and imaginary test vectors, zero-sum exactly.
    g=primitive_root(q)
    a,b=[[round(scale*f(2*math.pi*t/q)) for t in range(q)] for f in (math.cos,math.sin)]
    a[0]-=sum(a)
    b[0]-=sum(b)
    norm=sum(x*x+y*y for x,y in zip(a,b))
    assert norm*q<2**61
    u,v=np.array(a,dtype=np.int64),np.array(b,dtype=np.int64)
    re,im=[0]*d,[0]*d
    for k in range(q-1):
        t=pow(g,k,q)
        s,w=np.roll(u,t),np.roll(v,t)
        re[k%d]+=int(s@u+w@v)
        im[k%d]+=int(s@v-w@u)
    assert sum(re)==-norm and sum(im)==0
    return norm,re,im


@cache
def diagonal(q,d,total):
    L=d//2
    C=F(24*q+4,512)
    g,norm,M=forms(q,L)
    if L==1:
        return ((total,total),) if total<=C else ()
    assert L==2 and M[0][0]!=M[0][1]
    # Each entry of R+4 is bounded absolutely by n.
    out=[]
    for x in range(-int(C),int(C)+1):
        a=(x,total-x)
        if all(norm*C+sum(i*j for i,j in zip(row,a))>=0 for row in M):
            out.append(a+a)
    return out


def variation(q,d,t):
    return F(q*(d*sum(k*k for k in t)-sum(t)**2),d*d)


@cache
def options(q,d,e,B,symmetric,cap):
    # Plancherel on nonprincipal prime frequencies. Multiplicity h=(q-1)/d.
    # Average squared modulus = (e-B/d)^2 + (q/d)*sum((z_j-B/d)^2).
    limit=cap-(e-F(B,d))**2
    if limit<0:return ()
    k=d//2 if symmetric else d
    if symmetric and B%2:return ()
    budget=math.isqrt(int(limit*d**3/q))
    domain=range(math.ceil(F(B-budget,d)),math.floor(F(B+budget,d))+1)
    out=[]
    for p in product(domain,repeat=k-1):
        z=p+((B//2 if symmetric else B)-sum(p),)
        if symmetric:z=z+z
        if variation(q,d,z)<=limit:out.append(z)
    return out


@cache
def coefficients(q,d,e,z):
    norm,re,im=waves(q,d)
    def part(v,k):
        return sum(y*v[(k+j)%d] for j,y in enumerate(z))
    return tuple((norm*e+part(re,k),part(im,k)) for k in range(d))


def test(q,d,e,z):
    # Fourier basis on C6 is exact; real parts lie in Q(sqrt(3)).
    terms=[coefficients(q,d,u,v) for u,v in zip(e,z)]
    norm=waves(q,d)[0]
    for (a,b),(x,y),(r,s),(f,g) in zip(*terms):
        assert b==g==0
        a+=F((24*q+4)*norm,512)
        if a+2*x+2*r+f<0 or a-2*x+2*r-f<0:return False
        for c,h in ((a+x-r-f,y+s),(a-x-r+f,y-s)):
            if c<0 or c*c<3*h*h:return False
    return True


def allowed(q,d,sig):
    T=sig[:4]
    h=(q-1)//d
    n=24*q+4
    C=F(n,512)
    mapping=targets(q,d)
    e=(0,)+tuple(mapping[x][1] for x in sig[5:])
    B=tuple((t+4*q-n*(j==0)-512*e[j])//(512*h) for j,t in enumerate(T))
    assert B[0]%2==0 and B[3]%2==0
    count=0
    out=[]
    for a in diagonal(q,d,B[0]//2):
        limit=(C-F(B[0],d))**2+variation(q,d,a)
        args=[options(q,d,e[k],B[k],k==3,limit) for k in range(1,4)]
        for abc in product(*args):
            z=(a,*abc)
            count+=1
            if test(q,d,e,z):
                out.append(z)
    return e,B,count,tuple(out)


def study(q,d,save):
    n=24*q+4
    base=Path("results")/f"six_layers_{n}_i{d}.npz"
    tab=np.load(base)["table"]
    groups=Counter(map(tuple,tab[:,4:].tolist()))
    rows=[]
    for sig,v in sorted(groups.items()):
        e,B,count,out=allowed(q,d,sig)
        rows.append(dict(signature=sig,profiles=v,central=e,totals=B,plancherel=count,passed=out))
    result=dict(order=n,index=d,scope="C6 x Fq, exact line sums 2,0,0,0",groups=len(rows),
                profiles=len(tab),surviving_signatures=sum(bool(t["passed"]) for t in rows),
                surviving_profiles=sum(t["profiles"] for t in rows if t["passed"]),
                surviving_targets=sum(len(t["passed"]) for t in rows))
    print(result,flush=True)
    if save:
        data=dict(**result,results=rows)
        base.with_name(f"six_spectral_{n}_i{d}.json").write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8',newline='\n')


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("q",type=int,nargs="+")
    ap.add_argument("--d",type=int,default=4)
    ap.add_argument("--save",action="store_true")
    args=ap.parse_args()
    for q in args.q:study(q,args.d,args.save)
