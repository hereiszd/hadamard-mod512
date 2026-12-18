"""Exact positivity certificates for the 4-row border, on C2 x C_q.
An integer test polynomial is enough. No cosine evaluation is used as an inequality.
"""
from fractions import Fraction as F
from math import isqrt,ceil,floor,cos,pi
from pathlib import Path
from itertools import product, combinations_with_replacement
from collections import Counter
import json
import numpy as np
from parent_9004 import receipt
from search_paley_two_rank4 import primitive_root

OUT=Path("results/coset_rigidity_20261218.json")
CASES=[(431,10),(509,4),(659,14),(743,14),(809,8),(953,8),(1013,4),(1019,2),(1049,8)]


def inverse(a):
    n=len(a)
    eye=[[int(i==j) for j in range(n)] for i in range(n)]
    b=[[F(x) for x in v+u] for v,u in zip(a,eye)]
    for i in range(n):
        j=next(j for j in range(i,n) if b[j][i])
        b[j],b[i]=b[i],b[j]
        b[i]=[x/b[i][i] for x in b[i]]
        for k in range(n):
            if k!=i:
                b[k]=[x-b[k][i]*y for x,y in zip(b[k],b[i])]
    assert [v[:n] for v in b]==eye
    return [v[n:] for v in b]


def forms(q,L):
    assert q>2 and all(q%i for i in range(2,isqrt(q)+1))
    assert (q-1)%(2*L)==0
    g=primitive_root(q)
    v=[round(2048*cos(2*pi*i/q)) for i in range(q)]
    v[0]-=sum(v)
    assert not sum(v)
    norm=sum(x*x for x in v)
    assert norm*q<2**62
    data=np.array(v,dtype=np.int64)
    row=[0]*L
    for k in range(q-1):
        row[k%L]+=int(data@np.roll(data,pow(g,k,q)))
    M=[[row[(i+j)%L] for j in range(L)] for i in range(L)]
    assert sum(row)==-norm and norm>0
    return g,norm,M


def classify(q,L,n):
    # M*1 = -norm*1. For e=n*norm*1+512*M*k >= 0, recover k
    # from e using the exact inverse. Reduce the integer mean by subtracting
    # floor(sum(k)/L) provided that sum(k) is nonnegative.
    g,norm,M=forms(q,L)
    mat=inverse(M)
    low=min(min(v) for v in mat)
    high=max(max(v) for v in mat)
    counts=[]
    for m in range(L):
        total=norm*(L*n-512*m)
        assert total>0
        lo,hi=ceil((n+low*total)/512),floor((n+high*total)/512)
        def vectors(left,target):
            if left==0:
                if target==0:yield ()
                return
            for x in range(max(lo,target-(left-1)*hi),min(hi,target-(left-1)*lo)+1):
                for rest in vectors(left-1,target-x):
                    yield (x,*rest)
        candidates=0
        nonconstant=[]
        for k in vectors(L,m):
            candidates+=1
            if any(n*norm+512*sum(x*y for x,y in zip(row,k))<0 for row in M):
                continue
            if len(set(k))>1:nonconstant.append(k)
        counts.append(dict(total=m,interval=[lo,hi],integer_vectors=candidates,nonconstant=nonconstant))
    return dict(q=q,classes=L,n=n,generator=g,norm=norm,form=M[0],slices=counts,
                rigid=not any(v["nonconstant"] for v in counts))


def assignments(q,d):
    # One layer has 1 + d*h entries, origin of weight 1. A word's
    # two layer negative populations are r and s. total word sum = 2*q-2*(r+s).
    h=(q-1)//d
    populations=[i+j*h for i in range(2) for j in range(d+1)]
    def lines(t):
        return [(q-r-s,s-r) for r in populations for s in populations
                if r<=s and (2*(q-r-s)-t)%128==0]
    x,y=lines(2),lines(0)
    def cross(k):
        # Test both mixed Gram blocks exactly with sums mod 512.
        from replay_border_cyclotomic import E,F,K
        a,b,c,d=(2*z[0] for z in k)
        w=np.array([[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]],dtype=np.int64)
        return (not ((K@F.T+E@w.T)%512).any(),not ((K.T@E+F.T@w)%512).any())
    def distance(k):
        base=upper=0
        for s,a in k:
            u,b=divmod((q-s-a)//2,h)
            v,c=divmod((q-s+a)//2,h)
            assert b<2 and c<2
            base+=abs(b-c)+h*abs(u-v)
            upper+=abs(b-c)+h*min(u+v,2*d-u-v)
        return any((x-2*q-1)%128==0 for x in range(base,upper+1,2*h))
    counts=[Counter(),Counter()]
    profiles=[[],[]]
    # Enumerate full ordered words whenever there could be more than one total.
    # Permuting equal zero sums does not change either test.
    same=all(t==0 for t,_ in y)
    for first in x:
        tails=combinations_with_replacement(y,3) if same else product(y,repeat=3)
        for tail in tails:
            k=(first,*tail)
            gram=cross(k)
            aa=2*sum(v*v+w*w for v,w in k)-8*q+4*(q-1)
            assert aa > -1024*h
            for j in range(2):
                if gram[j]:
                    counts[j]["mixed"]+=1
                    if aa%(1024*h)==0:
                        counts[j]["orbit_sums"]+=1
                    if aa%(512*(q-1))==0:
                        counts[j]["constant_sums"]+=1
                        if distance(k):
                            counts[j]["with_distance"]+=1
                            profiles[j].append((k,aa//(512*(q-1))))
    return dict(zero_totals_unordered=same,rows=counts[0],columns=counts[1],
                row_profiles=profiles[0],column_profiles=profiles[1])


def main():
    data=[]
    for q,d in CASES:
        a=classify(q,d//2,8*q+4)
        assert a["rigid"]
        info=assignments(q,d)
        a["layers"]=info
        a["rows_excluded"]=not info["row_profiles"]
        a["columns_excluded"]=not info["column_profiles"]
        print(q,info["rows"],info["columns"],flush=True)
        data.append(a)
    receipt(OUT,data)


if __name__=="__main__":main()
