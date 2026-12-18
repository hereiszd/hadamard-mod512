"""Check the 1916 frame on C2^2 x F7 x F47 with independent quadratic classes.

Restrict the nonprincipal Walsh sums to (1,1,1,0). For every shift their
correlations must hit -4 (or 4q-1 at zero) modulo 128. The three quotients
by 128 must have the same parity. Join only compatible supports, then recover
the principal component on the cells still free. No statement about other
line sums, kernels or borders follows from a negative result.
"""
from functools import lru_cache
from pathlib import Path
import argparse
import json
import numpy as np

ROOT=Path("results")
CACHE=ROOT/"walsh_5276_nonprincipal_i2.npz"
REPORT=ROOT/"walsh_5276_1916_i2_20261218.json"


def field(q):
    g=next(t for t in range(1,q) if len({pow(t,j,q) for j in range(q-1)})==q-1)
    labels=np.zeros(q,np.int32)
    for k in range(q-1):labels[pow(g,k,q)]=1+k%2
    pos=np.array([np.where(labels==i)[0][0] for i in range(3)])
    w=np.bincount(labels)
    mats=np.array([np.bincount(3*labels+np.roll(labels,-t),minlength=9).reshape(3,3) for t in pos])
    return w,mats,labels[-pos]


@lru_cache(maxsize=1)
def tab():
    w,m,v=field(7)
    W,M,V=field(47)
    inverse=(3*v[:,None]+V).ravel()
    return np.kron(w,W),np.kron(m,M)[inverse>=np.arange(9)],inverse


def choices(w,goal):
    states=[((),0)]
    bound=sum(2*w)
    order=np.argsort(-w)
    for i in order:
        bound-=2*w[i]
        states=[(v+(t,),s+t*w[i]) for v,s in states for t in range(-2,3) if abs(s+t*w[i]-goal)<=bound]
    arr=np.array([v for v,s in states],np.int32)[:,np.argsort(order)]
    assert (arr@w==goal).all()
    return arr


def nonprincipal():
    w,M,V=tab()
    q=int(sum(w))
    p=np.full(len(M),-4)
    p[0]=4*q-1
    k=np.arange(len(M)-1)*8
    cats=[]
    for t in (1,0):
        u=choices(w,t)
        pm=(u%2)@(1<<np.arange(len(w)))
        ri=(u[:,V]%2)@(1<<np.arange(len(w)))
        use=pm<=ri
        if t==0:use&=(u@(5**np.arange(len(w)))>=0)
        u=u[use]
        z=np.column_stack([((u@A)*u).sum(1) for A in M]).astype(np.int64)
        keys=((z[:,1:]%128)<<k).sum(1)
        cats.append((u,z,keys,pm[use]))
    mask=int(sum(127<<x for x in k))
    targ=int(sum((128-4)<<x for x in k))
    x,y=cats
    n=len(x[0])
    N=len(y[0])
    i,j=np.where(x[3][:,None]<=x[3])
    code=(x[2][i]+x[2][j])&mask
    order=code.argsort()
    i,j,code=i[order],j[order],code[order]
    ans=[]
    for start in range(0,n,120):
        # Subtract each 7-bit residue from 128+124 in separate 8-bit slots.
        rev=((targ+mask+mask//127-((x[2][start:start+120,None]+y[2])&mask))&mask).ravel()
        uv,ind=np.unique(rev,return_inverse=True)
        lo=code.searchsorted(uv)[ind]
        hi=code.searchsorted(uv,side="right")[ind]
        ok=np.where(lo<hi)[0]
        diff=hi[ok]-lo[ok]
        z=np.repeat(ok,diff)
        ix=np.arange(len(z))+np.repeat(lo[ok]-np.cumsum(diff)+diff,diff)
        u,v,r,s=i[ix],j[ix],start+z//N,z%N
        good=x[3][v]<=x[3][r]
        if good.any():ans.append(np.column_stack((u,v,r,s))[good])
    rows=np.vstack(ans)
    z=x[1][rows[:,:3]].sum(1)+y[1][rows[:,3]]
    assert ((z-p)%128==0).all()
    par=((z-p)//128%2)@(1<<np.arange(len(p)))
    sig=np.column_stack((x[3][rows[:,:3]],y[3][rows[:,3]]))@(1<<(len(w)*np.arange(4)))
    key=(sig<<len(p))+par
    arr=np.concatenate((x[0][rows[:,:3]],y[0][rows[:,3:]]),axis=1).astype(np.int8)
    use=(np.abs(arr.reshape(len(rows),-1))==2)@(1<<np.arange(len(w)*4))
    return key,use,arr,z,M


def triples(key,use):
    perm=key.argsort()
    groups=np.split(perm,np.flatnonzero(np.diff(key[perm]))+1)
    for g in groups:
        if len(g)<3 and not (use[g]==0).any():continue
        m=use[g]
        ok=(m[:,None]&m)==0
        for i,j in zip(*np.where(np.triu(ok))):
            for k in np.where(ok[i,j:]&ok[j,j:])[0]:
                yield g[[i,j,k+j]]


@lru_cache(maxsize=100000)
def funcs(row):
    # Value 2 denotes a free sign on a two. Zero denotes a forced zero.
    w=np.array(row,dtype=np.int32)
    i=np.flatnonzero(w==2)
    a=np.tile(w,(1<<len(i),1))
    a[:,i]=2-4*((np.arange(1<<len(i))[:,None]>>np.arange(len(i)))&1)
    corr=np.column_stack([((a@A)*a).sum(1) for A in tab()[1][1:]])%512
    return a,corr


def winner(f,goal):
    opts=[funcs(tuple(r.tolist())) for r in f]
    a,b,c,d=sorted(range(4),key=lambda i:len(opts[i][0]))
    x=(opts[a][1][:,None,:]+opts[d][1])%512
    y=(goal-opts[b][1][:,None,:]-opts[c][1])%512
    bits=1<<(9*np.arange(x.shape[-1]))
    xx=x.reshape(-1,len(bits))@bits
    yy=y.reshape(-1,len(bits))@bits
    hit,i,j=np.intersect1d(xx,yy,return_indices=True)
    if not len(hit):return
    idx=[0]*4
    idx[a],idx[d]=divmod(i[0],len(opts[d][1]))
    idx[b],idx[c]=divmod(j[0],len(opts[c][1]))
    return np.stack([o[0][k] for o,k in zip(opts,idx)])


def test(key,use,arr,z,M):
    assert np.array_equal(M,tab()[1])
    # Keep the signs on odd cells and absolute values on even cells.
    cod=np.where(arr%2,arr,abs(arr))
    _,ix=np.unique(np.hstack((cod.reshape(len(cod),-1),z%512)),axis=0,return_index=True)
    seen=set()
    ct=0
    r=dict(order=5276,group=[2,2,7,47],frame=1916,indices=[2,2],nonprincipal_sums=[1,1,1,0],
           nonprincipal_rows=len(key),representatives=len(ix),status="NO_HIT")
    for trio in triples(key[ix],use[ix]):
        ids=ix[trio]
        x=arr[ids]
        f=(-np.prod(x,axis=0)).astype(np.int8)
        f[(x==0).all(0)]=2
        goal=(-12-z[ids,1:].sum(0))%512
        ct+=1
        code=f.tobytes()+goal.tobytes()
        if code in seen:continue
        seen.add(code)
        sol=winner(f,goal)
        if sol is not None:
            r.update(status="CANDIDATE",principal=sol.tolist(),others=x.tolist())
            break
    return dict(**r,triples=ct,principal_targets=len(seen))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--reuse",action="store_true")
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    if args.reuse:
        x=np.load(CACHE)
        data=[x[n] for n in ("key","use","arr","z","M")]
    else:
        data=nonprincipal()
        if args.write:np.savez_compressed(CACHE,**dict(zip(("key","use","arr","z","M"),data)))
    report=test(*data)
    print(report)
    if args.write:
        REPORT.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")
    else:assert json.loads(REPORT.read_bytes())==report
