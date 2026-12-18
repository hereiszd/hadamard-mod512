"""Finite obstruction for the 1916 frame on C2^2 x C2 x F_p.

The angular index is 6, (p-1)/6 odd, and the four line sums per
word must be the frame sums plus one common integer. Covers all
sextic class assignments with these restrictions, including smaller
indices dividing 6. Spectral inequalities use integer test vectors.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt
from pathlib import Path
import json
import numpy as np
from coset_rigidity import forms

H=np.array([[(-1)**((i&j).bit_count()) for j in range(4)] for i in range(4)],np.int32)
C=np.array([[3,1,1,1],[1,1,1,3],[9,11,9,9],[5,5,5,5]])
OUT=Path("results/walsh_double_obstruction_20261218.json")


@cache
def waves(p):
    _,D,M=forms(p,3)
    return D,np.array(M,dtype=np.int64)


@cache
def lags(p,n,base,step,mode):
    # P(0)=n, P(d)=base+step*y_j on inverse pairs of sextic classes.
    # Cauchy gives |P(d)|<=n. The three quadratic forms are integer.
    D,M=waves(p)
    lo=-((n+base)//step)
    hi=(n-base)//step
    assert 4*max(n,1)*max(abs(M).max(),D)<2**62
    y=np.array(list(product(range(lo,hi+1),repeat=3)),np.int32)
    h=(p-1)//6
    if mode=="nonprincipal":y=y[y.sum(1)==0]
    x=base+step*y
    v=n+2*h*x.sum(1)
    good=(v>=0)&((n*D+x@M>=0).all(1))
    return x[good],v[good]


def means(a,energy,step):
    # Per-word sum over the six angular columns in one Walsh channel.
    # Every such row consumes at least sum^2/6 units of energy.
    l=min(24,isqrt(6*energy))
    l=l//step*step
    w=np.array(list(product(range(-l,l+1,step),repeat=4)),dtype=np.int32)
    return w[(w*w).sum(1)<=6*energy]


def main_channel(p,k,j):
    # k of the first three centre words have three nonzeros in V.
    # j=1 if the fourth centre word has four nonzeros.
    h=(p-1)//6
    a=np.array([-3]*k+[1]*(3-k)+[4*j])
    # L is the number of nonzeros of V across 4 words x 4 layers x 6 cosets.
    L=(48+(2-2*(k+2*j))*pow(h,-1,128))%128
    if L>96 or L<36:return
    e=4*L-3*48
    n=int(a@a+h*e)
    assert (n-8*p-3)%512==0
    vals=means(a,e,4)
    lag_sum=((a+h*vals)**2).sum(1)-n
    ok=lag_sum%(1024*h)==0
    if not ok.any():return
    return L,a,n,vals[ok]//4


def neg_centres(k,j):
    # In each 3-singleton centre, the complementary triple has one
    # Walsh coefficient of magnitude 3. The last centre may be a spike.
    for r in product(range(4),repeat=3-k):
        for l in ([None] if j else [None,0,1,2,3]):
            yield tuple(tuple([1]*k+[3 if t==x else 1 for x in r]+
                              [(0 if j else 2) if l is None else 4*int(t==l)])
                        for t in range(4))


@cache
def admissible(p,a,e):
    h=(p-1)//6
    n=sum(x*x for x in a)+h*e
    # P_W(d) is divisible by 128. The sum over its three classes
    # is divisible by 256 by summing the matching V channel.
    z,t=lags(p,n,0,128,"negative")
    take=z.sum(1)%256==0
    z,t=z[take],t[take]
    vals=means(a,e,2)
    norm=((vals*h+a)**2).sum(1)
    return [(tuple(map(int,m)),tuple(map(int,r))) for m,u in zip(vals,norm) for r in z[t==u]]


def final_branch(a,n,vals):
    # The only remaining centre pattern. Translate each of the first
    # three words so the exceptional position is 0, and choose the
    # individual C2 swaps so each W_i(0) has its single +1 at t=0.
    # Translating and negating the last word makes its W spectrum
    # (-2,2,2,2). Its V centre is zero.
    assert list(a)==[-3,-3,-3,0] and n==2043
    u=admissible(127,(1,1,1,2),36)
    assert len(u)==18
    # At 127 the three nonprincipal V PAFs at every nonzero field
    # shift equal -8 exactly. Hence the matching W PAFs are 0 mod 256.
    assert all(all(x%256==0 for x in t) for m,t in u)
    indices=np.indices((len(u),)*4).reshape(4,-1).T
    b=np.array([m for m,t in u],np.int32)[indices]
    b[:,0,3]*=-1
    z=np.array([t for m,t in u],np.int32)[indices]
    x=H@b
    ok=(x%4==0).all((1,2))
    x,z=x[ok]//4,z[ok]
    # Sum/difference on the extra C2 forces sum P_V and sum P_W
    # to differ by the same offset 0 or 512 modulo 1024.
    lag,target=lags(127,n,0,512,"main")
    remain=0
    for v in vals:
        for t in lag[target==int((a+84*v)@(a+84*v))]:
            hit=((abs(x)+abs(v)<=6)&((x-v)%2==0)).all((1,2))
            hit&=(((H@z)-t)%1024==0).all((1,2))
            remain+=int(hit.sum())
    assert remain==0
    return dict(principal_means=len(vals),negative_per_channel=len(u),tuples=len(b),
                integral=len(x),compatible=remain)


def check(p):
    assert p in (127,223,271)
    assert (abs(C@H)[:,1:]==np.array([[2],[2],[2],[0]])).all()
    h=(p-1)//6
    assert h>4 and h%2==1
    # V_1,V_2,V_3: energy E=48 mod 256. E=304 is too
    # large since the other two consume 48 each, 4*96<400.
    z,t=lags(p,8*p-5,-8,128,"nonprincipal")
    if p==127:assert z.tolist()==[[-8]*3]
    count=Counter()
    detail=[]
    for k,j in product(range(4),range(2)):
        v=main_channel(p,k,j)
        if v is None:continue
        L,a,n,vals=v
        if p==127:
            # V_1,V_2,V_3 have unshifted nonzero PAFs, so P_V0 is 0 mod 512.
            _,target=lags(p,n,0,512,"main")
            vals=vals[np.isin(((a+(4*h)*vals)**2).sum(1),target)]
            if not len(vals):continue
        for centres in neg_centres(k,j):
            count["origin_patterns"]+=1
            energies=tuple((8*p+3-sum(x*x for x in row))*pow(h,-1,256)%256 for row in centres)
            # In the current cases there is no room for adding 256.
            total=4*(96-L)
            assert total<256
            if sum(energies)!=total:continue
            count["energy"]+=1
            if any(not admissible(p,row,e) for row,e in sorted(zip(centres,energies),key=lambda b:b[1])):continue
            count["power_and_line_sums"]+=1
            assert p==127 and k==3 and j==0 and energies==(36,)*4
            detail.append(final_branch(a,n,vals))
    return dict(order=32*p+12,frame=1916,group=[2,2,2,p],index=6,restriction="exact frame sums plus one offset per word",
                test_norm=waves(p)[0],test_weights=waves(p)[1][0].tolist(),v_lags=z.tolist(),
                pattern_counts=count,final_checks=detail,status="EXCLUDED_IN_FAMILY")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("run without -O")
    import sys
    report=[check(p) for p in (127,223,271)]
    out=json.dumps(report,indent=2)+"\n"
    if "--write" in sys.argv:OUT.write_text(out,encoding="utf-8",newline="\n")
    else:assert out.encode()==OUT.read_bytes()
    for r in report:print(r["order"],r["pattern_counts"],r["final_checks"])
