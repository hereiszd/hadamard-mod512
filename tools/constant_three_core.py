"""Unbordered C3 x F_q, index ten. Match exact constant PAFs on both q-shift types."""
from functools import lru_cache,cache
from argparse import ArgumentParser
import numpy as np
from pathlib import Path
from time import time
import json
from six_lifts import matrices
from fingerprint_match import Matcher
from search_paley_two_rank4 import primitive_root
from itertools import permutations
from collections import Counter,defaultdict
from math import comb,prod,isqrt
def wds(q,d,j):
 h=(q-1)//d
 out=[]
 for a in range(-d//2,d//2+1):
  for b in range(-d//2,d//2+1):
   for c in range(b,d//2+1):
    if j and a>b:continue
    x,y,z=(1 if j else -1)+2*h*a,1+2*h*b,1+2*h*c
    t0=x*x+y*y+z*z
    t1=x*y+y*z+z*x
    cost=prod(comb(d,d//2+i) for i in (a,b,c))
    if b==c:cost=cost//2+1
    if j and a==b==c:cost=cost//3+1
    out.append(((a,b,c),t0,t1,cost))
 return out
def find(q,d):
 x,y=wds(q,d,1),wds(q,d,0)
 t=512*(q-1)
 pairs=defaultdict(list)
 for i,a in enumerate(y):
  for j in range(i,len(y)):
   b=y[j]
   pairs[(a[1]+b[1])%t,(a[2]+b[2])%t].append((i,j))
 cnt=Counter();r=[]
 for a in x:
  for i,b in enumerate(y):
   for k,l in pairs[(12*q-a[1]-b[1])%t,(-a[2]-b[2])%t]:
    if i>k:continue
    u=(a,b,y[k],y[l])
    A=(sum(v[1] for v in u)-12*q)//t
    B=sum(v[2] for v in u)//t
    c=sorted(v[-1] for v in u)
    work=c[1]*c[2]+c[0]*c[3]//d
    cnt[A,B]+=1
    r.append((work,c,A,B,[v[0] for v in u]))
 return r

@cache
def table(q,d):
    assert q%4==3 and d in (6,10) and (q-1)%d==0 and all(q%j for j in range(2,isqrt(q)+1))
    rng=np.random.default_rng(63491)
    u=rng.integers(0,2**64,(2,d+1),dtype=np.uint64)
    f=matrices(q,d).astype(np.uint64)
    H=(u@f.reshape(d+1,-1)).reshape(2,d+1,d+1)
    values=(1-2*((np.arange(2<<(d),dtype=np.int32)[:,None]>>np.arange(d+1,dtype=np.int32))&1)).astype(np.uint64)
    own=((values@H[0])*values).sum(1,dtype=np.uint64)
    cross=(values@H[1])@values[::2].T
    outgoing=(values[::2]@H[1])@values.T
    return own,cross,outgoing,u


@cache
def digits(d,pop):
    v=np.arange(1<<d,dtype=np.int32)
    a=v[np.bitwise_count(v)==pop]
    rot=np.stack([((a<<i)&((1<<d)-1))|(a>>(d-i)) for i in range(d)])
    return a,a[rot.min(0)==a]


def orientation(case,index):
    a,b,c=case
    if index==0 and a==b:return (0,1)
    if b==c:return (1,2)
    return None


@cache
def size(d,case,first,fix):
    rows=[digits(d,d//2-v) for v in case]
    cost=prod(len(x[0]) for x in rows)
    if fix:
        k=min(range(3),key=lambda i:len(rows[i][1])/len(rows[i][0]))
        return cost//len(rows[k][0])*len(rows[k][1]),k
    if orientation(case,first):cost=cost//2+1
    if not first and len(set(case))==1:cost=cost//3+1
    return cost,-1


@lru_cache(maxsize=100)
def catalogue(q,d,case,other,fix):
    n,anchor=size(d,case,other,fix)
    packs=[digits(d,d//2-v)[k==anchor] for k,v in enumerate(case)]
    own,cross,back,u=table(q,d)
    pages=[]
    for i in range(0,len(packs[0]),max(1,150000//(len(packs[1])*len(packs[2])))):
        x=packs[0][i:i+max(1,150000//(len(packs[1])*len(packs[2])))]
        a,b,c=[v.ravel() for v in np.meshgrid(x,packs[1],packs[2],indexing="ij")]
        if not fix:
            swap=orientation(case,other)
            if swap:
                left,right=[(a,b,c)[t] for t in swap]
                inv=((right<<(d//2))&((1<<d)-1))|(right>>(d//2))
                ok=left<=inv
                # For three equal populations, only cyclic minimization is needed.
                if not other and len(set(case))==1:ok=(a<=b)&(a<=c)
                a,b,c=a[ok],b[ok],c[ok]
        x=2*a+other
        v=own[x]+own[2*b]+own[2*c]+cross[x,b]+cross[2*b,c]+back[c,x]
        mask=x.astype(np.uint64)+((2*b).astype(np.uint64)<<(d+1))+((2*c).astype(np.uint64)<<(2*d+2))
        pages.append((v,mask))
    return tuple(np.concatenate(rows) for rows in zip(*pages))


def prepare(d,cases):
    def work(t):
        a,b,c,e=[size(d,cases[j],int(j!=0),i==3)[0] for i,j in enumerate(t)]
        return a*b+c*e
    perm=min(permutations(range(4)),key=work)
    return work(perm),perm


def verify(q,d,sol,A,B):
    g=primitive_root(q)
    lab={pow(g,i,q):1+i%d for i in range(q-1)}
    lab[0]=0
    w=np.array([[1-2*((m>>((d+1)*(i%3)+lab[i%q]))&1) for i in range(3*q)] for m in sol],np.int8)
    hist=Counter()
    for i in range(1,3*q):
        v=int((w*np.roll(w,i,axis=1)).sum())
        target=512*((A if i%3==0 else B) if i%q else 0)
        if v!=target:return None
        hist[v]+=1
    return sorted(hist.items())


def run(q,d,exe,low,high,zero,limit,path,stop):
    existing=list(map(json.loads,path.read_bytes().splitlines())) if path.exists() else []
    if any(r["status"]=="FOUND" for r in existing):return
    done={tuple(map(tuple,r["layers"])) for r in existing}
    allrows=[]
    for _,_,A,B,cases in find(q,d):
        if not low<=A<=high or (zero and B):continue
        rows=tuple(cases)
        if rows in done:continue
        work,perm=prepare(d,rows)
        if work<=limit:allrows.append((work,A,B,rows,perm))
    print(q,len(allrows),"estimated",sum(x[0] for x in allrows),flush=True)
    u=table(q,d)[3]
    with Matcher(exe) as m:
        for j,(work,A,B,rows,perm) in enumerate(sorted(allrows)):
            if time()>=stop:return
            cats=[catalogue(q,d,rows[i],int(i!=0),i==perm[3]) for i in range(4)]
            target=np.full((2,d+1),0,dtype=np.int64)
            target[0,0]=12*q
            target[0,1:]=512*A
            target[1,1:]=512*B
            fp=(target.astype(np.uint64)*u).sum(dtype=np.uint64)
            hits,count=m.search([c[0] for c in cats],fp)
            row=dict(q=q,p=3*q,index=d,order=12*q,A=A,B=B,layers=rows,fix=perm[3],
                     sizes=[len(c[0]) for c in cats],pairs=count,status="EXCLUDED")
            for hit in hits:
                sol=[int(c[1][h]) for c,h in zip(cats,hit)]
                paf=verify(q,d,sol,A,B)
                if paf is not None:
                    row.update(status="FOUND",generator=primitive_root(q),masks=sol,paf=paf)
                    break
            with path.open("a",encoding="utf-8",newline="\n") as f:
                f.write(json.dumps(row,separators=(",",":"))+"\n")
            if j%100==0 or row["status"]=="FOUND":print(j,row,flush=True)
            if row["status"]=="FOUND":return


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("q",type=int)
    ap.add_argument("--d",type=int,default=10)
    ap.add_argument("--low",type=int,default=12)
    ap.add_argument("--high",type=int,default=22)
    ap.add_argument("--zero",action="store_true")
    ap.add_argument("--limit",type=int,default=250000000)
    ap.add_argument("--path",type=Path,required=True)
    ap.add_argument("--exe",required=True)
    ap.add_argument("--stop",type=int,default=2**40)
    run(**vars(ap.parse_args()))
