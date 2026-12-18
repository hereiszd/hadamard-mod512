"""Necessary projection tests on product-field multiplicative orbits."""
from functools import cache
from math import isqrt,comb,log2,pi
from itertools import product
import json,sys
@cache
def projection(r,p,a,b,k,g):
    h,j=(r-1)//a,(p-1)//b
    # sum_i (r R_i - k)^2 <= r*(r-1)*g for each word
    bound=r*(r-1)*g
    vals=[i*j+e for i in range(b+1) for e in (0,1)]
    start={(v,(r*v-k)**2) for v in vals if (r*v-k)**2<=bound and (k-v)%h==0}
    add=[(h*v,h*(r*v-k)**2) for v in vals if h*(r*v-k)**2<=bound]
    for t in range(a):
        start={(x+y,s+z) for x,s in start for y,z in add if s+z<=bound and x+y<=k<=x+y+(a-t-1)*h*p}
    return {s for x,s in start if x==k}
def possible(r,p,a,b,w,g):
    if (p-1)==b:return True
    cand=sorted((projection(r,p,a,b,min(k,r*p-k),g) for k in w),key=len)
    if not cand[0]:return False
    x,y,z,t=cand
    B=r*(r-1)*g
    lhs={B-i-j for i in x for j in t}
    return any(i+j in lhs for i in y for j in z)
@cache
def dims(r,p,limit):
    for_a=[]
    for a in range(1,min(r,limit)):
        if (r-1)%a or (r-1)//a%2==0:continue
        for b in range(1,min(limit,p)):
            if (p-1)%b or (p-1)//b%2==0 or (a+1)*(b+1)>limit:continue
            h=(r-1)//a;j=(p-1)//b
            t=[1]
            for mul,count in [(1,1),(h,a),(j,b),(h*j,a*b)]:
                for i in range(count):
                    t=[x+y for x,y in zip(t+[0]*mul,[0]*mul+t)]
            for_a.append((a,b,t))
    return for_a
def screen(lines,limit):
    for line in lines:
        try:n,l,d,u,e,A,B,q,w,g,parts=json.loads(line)
        except ValueError:continue
        if e<-5:continue
        for r,p in parts:
            for a,b,t in dims(r,p,limit):
                if not all(t[k] for k in w):continue
                scores=[round(log2(t[k]),1) for k in w]
                D=(a+1)*(b+1)
                L=D-1-((D-1)-(a if r%2==0 else 0)-(b if p%2==0 else 0)-(a*b if r%2==p%2==0 else 0))//2
                sig=q*sum((x/q*(1-x/q))**2 for x in w)
                est=sum(scores)-.5*(L-1)*log2(2*pi*sig)
                if est<-12:continue
                if possible(r,p,a,b,w,g) and possible(p,r,b,a,w,g):
                    yield (n,round(est,1),l,d,u,e,A,B,q,w,g,r,p,a,b,L,scores)
if __name__=='__main__':
    for z in screen(open(sys.argv[1]),int(sys.argv[2])):print(json.dumps(z),flush=True)
