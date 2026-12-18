"""Relax 1916 frame Walsh sums by multiples of 256 (or 128 for screening).
On each of the four layers a balanced length-four sign vector is a signed
nontrivial Walsh character. The two mixed blocks are unchanged by increments
of 256 in any nonprincipal Walsh sum. Smaller increments need extra checks.
"""
from pathlib import Path
from argparse import ArgumentParser
import json
from time import monotonic
import numpy as np
from walsh_5276 import tab,choices,funcs,winner,ROOT


def patterns(t,mod):
    w,M,V=tab()
    ls=[choices(w,k) for k in range(t-mod*(658//mod),659,mod) if abs(k)<=658]
    u=np.vstack([x for x in ls if len(x)])
    pm=(u%2)@(1<<np.arange(len(w)))
    ri=(u[:,V]%2)@(1<<np.arange(len(w)))
    use=pm<=ri
    if t==0:use&=(u@(5**np.arange(len(w)))>=0)
    u=u[use]
    z=np.column_stack([((u@A)*u).sum(1) for A in M]).astype(np.int32)
    keys=((z[:,1:]%128)<<(8*np.arange(len(M)-1))).sum(1)
    order=pm[use].argsort(kind="stable")
    return u[order].astype(np.int8),z[order],keys[order],pm[use][order]


def compatible(x,y):
    n,N=len(x[0]),len(y[0])
    print('words',n,N,flush=True)
    unit=0x01010101
    mask=127*unit
    goal=(128+124)*unit
    span=np.arange(n)
    lo=x[3].searchsorted(x[3])
    num=np.cumsum(n-lo)
    book=np.empty(num[-1],np.int64)
    for i,k in enumerate(lo):
        book[num[i]-n+k:num[i]]=(((x[2][i]+x[2][k:])&mask)<<32)+(i<<16)+span[k:]
    book.sort()
    print('pairs',len(book),flush=True)
    rows=[]
    for start in range(0,n,128):
        z=(goal-((x[2][start:start+128,None]+y[2])&mask))&mask
        ix=np.argsort(z.ravel())
        query=(z.ravel()[ix]<<32)
        i=book.searchsorted(query)
        k=np.flatnonzero((book[np.minimum(i,len(book)-1)]>>32)==(query>>32))
        a=i[k]
        diff=book.searchsorted(query[k]+(1<<32))-a
        b=book[np.arange(sum(diff))+np.repeat(a+diff-np.cumsum(diff),diff)]
        u,v=(b>>16)&65535,b&65535
        r,s=divmod(np.repeat(ix[k],diff),N)
        r+=start
        good=x[3][v]<=x[3][r]
        if good.any():rows.append(np.column_stack((u,v,r,s))[good].astype(np.uint16))
    return np.vstack(rows),len(book)


def catalogue(mod):
    x,y=patterns(1,mod),patterns(0,mod)
    t=monotonic()
    rows,count=compatible(x,y)
    print('assembled',len(rows),round(monotonic()-t,2),flush=True)
    u=rows[:,:3]
    v=rows[:,3]
    p=np.array([1315,-4,-4,-4,-4])
    z=x[1][u].sum(1,dtype=np.int32)+y[1][v]
    assert ((z-p)%128==0).all()
    par=((z-p)//128%2)@(1<<np.arange(len(p)))
    sig=np.column_stack((x[3][u],y[3][v]))@(1<<(9*np.arange(4)))
    key=(sig<<len(p))+par
    arr=np.concatenate((x[0][u],y[0][v,None,:]),axis=1)
    use=(np.abs(arr.reshape(len(rows),-1))==2)@(1<<np.arange(36))
    return dict(key=key,use=use,arr=arr,z=z,words=[len(x[0]),len(y[0])],pairs=count)


def paths(mod):
    prefix=f"walsh_5276_m{mod}_i2_20261218"
    return ROOT/(prefix+".npz"), ROOT/(prefix+".json")


def unique(A):
 key,use=A['key'],A['use']
 a=A['arr']
 z=A['z']
 signs=(a.reshape(len(a),-1)==-1)@(1<<np.arange(36))
 hi=(((z[:,1:]+4)//256)%2)@(1<<np.arange(4))
 val=signs+(hi<<36)
 ix=np.lexsort((val,use,key))
 change=np.flatnonzero((np.diff(val[ix])!=0)|(np.diff(use[ix])!=0)|(np.diff(key[ix])!=0))+1
 ix=ix[np.r_[0,change]]
 return key[ix],use[ix],val[ix],ix

def examine(mod):
    cache,report=paths(mod)
    A=np.load(cache)
    key,use,val,ix=unique(A)
    arr=A["arr"]
    z=A["z"]
    group=np.r_[0,np.flatnonzero(np.diff(key))+1,len(key)]
    radix=np.arange(36)
    checked=0
    seen=set()
    M=(1<<36)-1
    r=dict(order=5276,frame=1916,group=[2,2,7,47],indices=[2,2],nonprincipal_residues=[1,1,1,0],
           line_modulus=mod,words=A["words"].tolist(),pairs=int(A["pairs"]),nonprincipal_rows=len(arr),
           representatives=len(ix),status="NO_HIT")
    for j,start in enumerate(group[:-1]):
        stop=group[j+1]
        if stop-start<3 and np.all(use[start:stop]):continue
        u=use[start:stop].tolist()
        w=val[start:stop].tolist()
        odd=int(key[start])>>5
        par=(int(key[start])>>1)&15
        for a,x in enumerate(u):
            for b in range(a,len(u)):
                if x&u[b]:continue
                y=x|u[b]
                for c in range(b,len(u)):
                    if y&u[c]:continue
                    checked+=1
                    code=w[a]^w[b]^w[c]
                    free=M^(odd|y|u[c])
                    memo=(odd,free,code,par)
                    if memo in seen:continue
                    seen.add(memo)
                    f=((odd>>radix)&1)*(2*((code>>radix)&1)-1)+2*((free>>radix)&1)
                    goal=(-128*(3*((par>>np.arange(4))&1)+2*(((code>>36)>>np.arange(4))&1)))%512
                    f=f.reshape(4,9)
                    ids=ix[[start+a,start+b,start+c]]
                    assert np.array_equal((-12-z[ids,1:].sum(0))%512,goal)
                    sol=winner(f,goal)
                    if sol is not None:
                        r.update(status="CANDIDATE",principal=sol.tolist(),others=arr[ids].tolist())
                        print("candidate",r,flush=True)
                        return dict(**r,triples=checked,principal_targets=len(seen))
    r.update(triples=checked,principal_targets=len(seen))
    print(r,flush=True)
    return r


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("mod",type=int,choices=[128,256,1024])
    args=ap.parse_args()
    cache,report=paths(args.mod)
    if not cache.exists():
        np.savez_compressed(cache,**catalogue(args.mod))
    r=examine(args.mod)
    report.write_text(json.dumps(r,indent=2)+"\n",encoding="utf-8",newline="\n")
