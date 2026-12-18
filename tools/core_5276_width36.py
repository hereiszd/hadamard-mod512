"""Search C10 times F131 with a width-36 border at the level of
the four core sequences. Require a lift of the exact F3 equations,
P_v and P_a divisible by four. At least two support words of period
dividing two. Independent simultaneous t,x reflection on any row
preserves both the zero skew condition and the symmetric conditions.
"""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
from itertools import product,combinations_with_replacement
from collections import defaultdict,Counter
import numpy as np
def paf(z):
    return tuple(np.sum(z*np.roll(z,r)) for r in range(1,6))
def reps(f=False):
    cat=[]
    for signs in product([1,-1],repeat=9 if f else 10):
        z=np.array((3,)+signs if f else signs)
        if f:
            if tuple(z[1:])<tuple(z[:0:-1]):continue
        elif tuple(z)!=max(tuple(np.roll(z[::r]*s,t)) for t in range(10) for r in (1,-1) for s in (1,-1)):continue
        cat.append(z)
    return np.array(cat)
A=reps(True);B=reps()
Pa=np.array(list(map(paf,A)));Pb=np.array(list(map(paf,B)))
d=defaultdict(list)
for k,l in combinations_with_replacement(range(len(B)),2):d[tuple(Pb[k]+Pb[l])].append((k,l))
U=[(i,j,k,l) for i,P in enumerate(Pa) for j,Q in enumerate(Pb) for k,l in d[tuple(12-P-Q)] if j<=k]
def row(ids):return np.vstack((A[ids[0]],B[list(ids[1:])]))

idx=np.arange(10)
bits=(np.arange(1024)[:,None]>>idx)&1
wt=bits.sum(1)
special=np.array([0,341,682,1023])
lin=np.random.default_rng(5276).integers(0,2**64,10,dtype=np.uint64)
def batch(z):
    return np.column_stack([(z*np.roll(z,r,axis=1)).sum(1) for r in range(6)])

@lru_cache(maxsize=144)
def variants(u):
    z=np.array(u)
    c=np.sign(z)
    v=c*bits
    y=z-3*v
    pv,py=batch(v),batch(y)
    assert (py%3==batch(z[None,:])%3).all()
    # Store unreduced sums to avoid carry in mod4 arithmetic.
    cond=np.column_stack((pv%4,(py//3)%4)).astype(np.int16)
    base=(4**np.arange(12))
    return v,y,pv,py,cond,base

def energy(y,neg):
    return (y@((-1)**idx if neg else np.ones(10,int)))**2

def pairs(idtuple):
    u=row(idtuple)
    cats=[variants(tuple(z)) for z in u]
    const=sum((cats[i][3][0]%3 for i in range(4)))
    assert (const%3==0).all()
    goal=np.r_[np.zeros(6,int),-const//3]
    def maskset(i,small,par):
        s=special if small else np.arange(1024)
        return s[(wt[s]%2==par)&((i!=0)|(s%2==1))]
    prior=set()
    for i,j in combinations(range(4),2):
        k,l=sorted(set(range(4))-{i,j})
        for par in range(2):
            def side(a,b):
                x=maskset(a,True,par)
                r=maskset(b,False,par)
                z=np.column_stack((np.repeat(x,len(r)),np.tile(r,len(x))))
                t=cats[a][4][z[:,0]]+cats[b][4][z[:,1]]
                return z,t
            z,t=side(i,k)
            q,p=side(j,l)
            base=cats[0][-1]
            need=((goal-t)%4)@base
            code=(p%4)@base
            order=code.argsort()
            m=code[order]
            lo,hi=m.searchsorted(need),m.searchsorted(need,side='right')
            count=hi-lo
            if not count.any():continue
            left=np.repeat(np.arange(len(z)),count)
            right=order[lo[left]+np.arange(len(left))-(count.cumsum()-count)[left]]
            ids=np.column_stack((z[left],q[right]))[:,np.argsort([i,k,j,l])]
            # At total power 156 every real character must have nonnegative residual.
            for sign in (0,1):
                total=sum(energy(c[1],sign)[b] for c,b in zip(cats,ids.T))
                ids=ids[(total<=156)&((156-total)%3==0)]
            for masks in ids:
                key=tuple(map(int,masks))
                if key in prior:continue
                prior.add(key)
                yield key

@lru_cache(maxsize=256)
def signs(y):
    v=np.array(y)
    s=np.flatnonzero(abs(v)==1)
    x=np.zeros((1<<len(s),10),int)
    x[:,s]=1-2*bits[:len(x),:len(s)]
    skew=x@np.stack([np.roll(v,r)-np.roll(v,-r) for r in range(1,5)],axis=1)
    c=np.column_stack((batch(x),skew))
    where=np.unique(c,axis=0,return_index=True)[1]
    return x[where],c[where],c[where].astype(np.uint64)@lin

def solve(z,masks):
    v=np.sign(z)*bits[list(masks)]
    y=z-3*v
    assert not (batch(v).sum(0)%4).any()
    py=batch(y).sum(0)
    assert not (py%12).any()
    target=np.r_[(np.array([156,0,0,0,0,0])-py)//3,np.zeros(4,int)]
    cats=[signs(tuple(a)) for a in y]
    t=target.astype(np.uint64)@lin
    i,j,k,l=sorted(range(4),key=lambda h:len(cats[h][0]))
    def side(i,j):
        return (cats[i][2][:,None]+cats[j][2]).ravel()
    left=side(i,l)
    right=t-side(j,k)
    if len(left)>len(right):left,right=right,left;i,l,j,k=j,k,i,l
    order=left.argsort()
    vals=left[order]
    pos=vals.searchsorted(right)
    for h in np.flatnonzero(vals[pos%len(vals)]==right):
        for p in order[pos[h]:vals.searchsorted(right[h],side='right')]:
            ix=[0,0,0,0]
            ix[i],ix[l]=divmod(p,len(cats[l][0]))
            ix[j],ix[k]=divmod(h,len(cats[k][0]))
            if np.array_equal(sum(a[1][b] for a,b in zip(cats,ix)),target):
                a=np.array([t[0][j] for t,j in zip(cats,ix)])
                return v,a

if __name__=="__main__":
    path=Path('results/core_5276_width36_20261218.jsonl')
    start=0 if not path.exists() else len(path.read_bytes().splitlines())
    for ix,ids in enumerate(U):
        if ix<start:continue
        z=row(ids)
        scope=dict(quotient=10,prime=131,order=5276,rep=ix,U=z.tolist())
        counter=Counter()
        examples={}
        for masks in pairs(ids):
            w=int(wt[list(masks)].sum())
            counter[w]+=1
            if w in examples:continue
            ans=solve(z,masks)
            if ans is not None:
                v,a=ans
                examples[w]=dict(v=v.tolist(),a=a.tolist())
        rec=dict(**scope,profiles=dict(counter),witnesses=examples)
        if examples or ix%10==0:print(ix,counter,list(examples),flush=True)
        with path.open('a',encoding='utf-8',newline='\n') as f:
            f.write(json.dumps(rec,separators=(',',':'))+'\n')
