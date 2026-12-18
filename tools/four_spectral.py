"""Nonprincipal-frequency necessary conditions for the four-layer search."""
from functools import cache
from collections import Counter
from fractions import Fraction as F
from itertools import product
import math
import json
from pathlib import Path
import numpy as np
from four_layers import centres
from six_spectral import variation,waves,coefficients
from coset_rigidity import forms,inverse

@cache
def diagonal(q,d,B):
    l=d//2
    g,norm,M=forms(q,l)
    C=F(16*q+4,512)
    assert B%2==0
    W=inverse(M)
    total=norm*(l*C-B//2)
    if total<0:return ()
    lo=min(min(w) for w in W)
    hi=max(max(w) for w in W)
    span=range(math.ceil(C+total*lo),math.floor(C+total*hi)+1)
    out=[]
    for zz in product(span,repeat=l-1):
        z=zz+(B//2-sum(zz),)
        if z[-1] not in span:continue
        if all(norm*C+sum(t*x for t,x in zip(row,z))>=0 for row in M):
            out.append(z+z)
    return tuple(out)


@cache
def options(q,d,e,B,symmetric,cap):
    limit=cap-(e-F(B,d))**2
    if limit<0:return ()
    k=d//2 if symmetric else d
    if symmetric and B%2:return ()
    scale=2 if symmetric else 1
    budget=int(limit*d**3/(q*scale))
    out=[]
    def visit(start,rem,left):
        if len(start)==k-1:
            if (rem*d-B)**2<=left:out.append((start+(rem,))*scale)
            return
        u=math.isqrt(left)
        for x in range((B-u+d-1)//d,(B+u)//d+1):
            cost=left-(x*d-B)**2
            n=k-len(start)-1
            if (d*(rem-x)-n*B)**2<=n*cost:
                visit(start+(x,),rem-x,cost)
    visit((),B//scale,budget)
    return tuple(out)


def allowed(q,d,klein,sig):
    m=4 if klein else 3
    h=(q-1)//d
    n=16*q+4
    C=F(n,512)
    e=(0,)+tuple(centres(q,d)[x][1] for x in sig[m+1:])
    B=tuple((t+4*q-n*(j==0)-512*e[j])//(512*h) for j,t in enumerate(sig[:m]))
    norm=waves(q,d)[0]
    radius=n*norm
    out=[]
    passed=0
    for a in diagonal(q,d,B[0]):
        limit=(C-F(B[0],d))**2+variation(q,d,a)
        args=[options(q,d,e[k],B[k],klein or k==2,limit) for k in range(1,m)]
        values=[tuple((radius+512*r,0) for r,s in coefficients(q,d,0,a))]
        values+=[[tuple((512*r,512*s) for r,s in coefficients(q,d,e[j],v)) for v in subset]
                 for j,subset in enumerate(args,1)]
        for idx in product(*(range(len(x)) for x in args)):
            passed+=1
            if klein:
                ok=all(min(A+B1+B2+B3,A+B1-B2-B3,A-B1+B2-B3,A-B1-B2+B3)>=0
                       for (A,_),(B1,_),(B2,_),(B3,_) in zip(values[0],*(v[k] for v,k in zip(values[1:],idx))))
            else:
                ok=all(A+Y>=2*abs(X) and A-Y>=2*abs(W)
                       for (A,_),(X,W),(Y,_) in zip(values[0],values[1][idx[0]],values[2][idx[1]]))
            if ok:out.append((a,*(v[k] for v,k in zip(args,idx))))
    return e,B,passed,out


def study(q,d,klein,save):
    n=16*q+4
    name=f"{n}_i{d}_k{int(klein)}"
    prof=np.load(Path("results")/f"four_layers_{name}.npz")["table"]
    count=Counter(map(tuple,prof[:,5:].tolist()))
    rows=[]
    for sig,v in sorted(count.items()):
        e,B,checked,out=allowed(q,d,klein,sig)
        rows.append(dict(signature=sig,profiles=v,central=e,totals=B,plancherel=checked,passed=out))
    rec=dict(order=n,prime=q,index=d,klein=klein,groups=len(rows),profiles=len(prof),
             surviving_signatures=sum(bool(t["passed"]) for t in rows),
             surviving_profiles=sum(t["profiles"] for t in rows if t["passed"]),
             surviving_targets=sum(len(t["passed"]) for t in rows))
    print(rec,flush=True)
    if save:
        path=Path("results")/f"four_spectral_{name}.json"
        path.write_text(json.dumps(dict(**rec,results=rows),separators=(',',':'))+'\n',encoding='utf-8',newline='\n')


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("q",type=int,nargs="+")
    ap.add_argument("--d",type=int,default=6)
    ap.add_argument("--save",action="store_true")
    args=ap.parse_args()
    for q in args.q:
        for klein in (False,True):study(q,args.d,klein,args.save)
