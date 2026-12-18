"""Locate compatible lengths for multigroup Goethals-Seidel arrays.

This enumerates necessary average-correlation equations, not actual words.
For each matching key print one decomposition and its weight profiles.
A group may be repeated. A match is not a matrix certificate.
"""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations_with_replacement,product
from math import comb,log,pi
import json
from reduction import prime_power


def key(weights):
    # Diagonal condition fixes the sum mod 256. All three balanced
    # Hadamard contrasts vanish mod 256 on the difference iff all
    # entries of the difference are equal mod 128, to either 0 or 64.
    return (sum(weights)%256,)+min(tuple(sorted((x+c)%128 for x in weights)) for c in (0,64))


def align(weights):
    # Return the permutation associated to the canonical key.
    return [j for x,j in min(tuple(sorted(((x+c)%128,j) for j,x in enumerate(weights))) for c in (0,64))]


@cache
def pairs(d):
    return list(combinations_with_replacement(range(d+1),2))


def profiles(q,d,m):
    h=(q-1)//d
    div=128*d
    val=[i*(q-i*h) for i in range(d+1)]
    by=defaultdict(list)
    for a,b in pairs(d):
        by[(val[a]+val[b])%div].append((a,b))
    for k,left in by.items():
        right=by.get((m*d-k)%div)
        if right:
            for a,b in left:
                for i,j in right:
                    if b<=i:yield a,b,i,j


def valid(q,d,m):
    h=(q-1)//d
    for u in profiles(q,d,m):
        keys=set()
        for v in product(*((h*i,q-h*i) for i in u)):
            if (sum(v)-m)%128==0:keys.add(key(v))
        for k in sorted(keys):yield k,u


def score(q,d,u):
    # Heuristic only, for prioritising the search. Centered Gaussian
    # approximation in the zero-sum hyperplane of distinct shift values.
    h=(q-1)//d
    L=d if h%2==0 else d//2
    s2=sum(q*(x/d*(1-x/d))**2 for x in u)
    return sum(log(max(1,comb(d,x)*L/d)) for x in u)-.5*log(L)-.5*(L-1)*log(max(1,2*pi*s2))


def decompose(keys,m):
    if len(keys)==1:
        q,=keys
        return {q:m//q} if m%q==0 else None
    prev={0:0}
    for q in sorted(keys):
        for i in range(m-q+1):
            if i in prev and i+q not in prev:prev[i+q]=q
        if m in prev:
            used=Counter()
            while m:
                q=prev[m]
                used[q]+=1
                m-=q
            return dict(sorted(used.items()))


def search(orders,bound,even=False,minimum=None):
    assert all(n%8==4 and n>0 for n in orders)
    targets=sorted({n//4%128 for n in orders})
    for m0 in targets:
        groups=defaultdict(lambda:defaultdict(list))
        cases=[n for n in sorted(orders) if n//4%128==m0]
        for q in range(3,max(cases)//4,2):
            if not prime_power(q):continue
            for d in range(2,min(bound+1,q),2):
                if (q-1)%d or (not even and (q-1)//d%2==0):continue
                for k,u in valid(q,d,m0):
                    est=score(q,d,u)
                    if minimum is not None and est<minimum:continue
                    groups[k][q].append((d,u,round(est,2)))
        for n in cases:
            for k,opts in sorted(groups.items()):
                used=decompose([q for q in opts if q<n//4],n//4)
                if not used:continue
                yield dict(order=n,key=k,counts=used,profiles={q:opts[q] for q in opts if q<n//4})


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("orders",type=int,nargs="+")
    ap.add_argument("--bound",type=int,default=46)
    ap.add_argument("--even",action="store_true",help="also allow even multiplicative subgroup sizes")
    ap.add_argument("--min-log",type=float,help="optional heuristic lower bound on estimated log count")
    args=ap.parse_args()
    for r in search(args.orders,args.bound,args.even,args.min_log):
        print(json.dumps(r,separators=(",",":")),flush=True)
