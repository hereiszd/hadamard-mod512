"""C6 x prime, width-20 public border with common angular weight per word."""
from functools import cache
from itertools import product
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import json,math

from six_lifts import matrices,options,prune,FOURIER
from six_spectral import waves
from search_paley_two_rank4 import primitive_root
from fingerprint_match import Matcher

ROOT=Path("results")
HASH=np.random.default_rng(8396).integers(0,2**64,60,dtype=np.uint64)


def data(frame):
    from search_hanson_border import read_border,check_compressed
    quotient,_,_,_,blocks,z,digest=read_border(frame)
    idx=np.arange(6) if frame==1388 else np.array([3*(i%2)+i%3 for i in range(6)])
    orig=z[:,idx]
    s=orig-orig.min(1)[:,None]-1
    s[0]=1
    assert (abs(s)==1).all()
    return s,idx,blocks,quotient,digest


@cache
def features(q,d):
    norm,re,im=waves(q,d,128)
    cols=[]
    for t in range(d):
        c=np.array([norm]+[re[(t+i)%d] for i in range(d)],np.int64)
        b=np.array([0]+[im[(t+i)%d] for i in range(d)],np.int64)
        for k in range(4):
            h=250*FOURIER[:,k,None]*c
            if k in (0,3):cols.append(h.ravel())
            else:
                w=433*np.array([0,1,1 if k==1 else -1,0],np.int64)[:,None]*b
                cols.extend([(h+w).ravel(),(h-w).ravel()])
    forms=np.unique(cols,axis=0).T.copy()
    assert int(abs(forms).sum(0).max())*(24*q+20)<2**62
    return forms


def vec(q,d,z):
    x=z.reshape(-1,4*(d+1)).astype(np.int64)
    power=x@features(q,d)
    assert (power>=0).all()
    return np.column_stack((x,power)),x.astype(np.uint64)@HASH[:x.shape[1]]


def lifted(q,d,s,v):
    g=options(d,v)
    num=len(g)**6
    inds=np.indices((len(g),)*6,dtype=np.int32).reshape(6,-1)
    w=np.empty((num,6,d+1),np.int32)
    w[:,:,0]=s
    w[:,:,1:]=g[inds.T]
    corr=np.empty((num,4,d+1),np.int32)
    for j,A in enumerate(matrices(q,d)):
        y=w@A
        for k in range(4):corr[:,k,j]=(y*np.roll(w,k,axis=1)).sum((1,2))
    code=corr.reshape(num,-1).view('V'+str(4*4*(d+1))).ravel()
    ii=np.unique(code,return_index=True)[1]
    a,b=vec(q,d,corr[ii])
    return w[ii].astype(np.int8),a,b,corr[ii]


def study(q,d,frame,matcher):
    from search_hanson_border import check_compressed
    n=24*q+20
    path=ROOT/f"wide_six_{n}_f{frame}_i{d}_20261218.jsonl"
    if path.exists():return
    s,idx,blocks,quotient,digest=data(frame)
    assert d==4 and q==349
    v=(-1,0,0,0)
    z=s+2*((q-1)//d)*np.array(v)[:,None]
    check_compressed(z[:,np.argsort(idx)],blocks,quotient,q,512)
    target=4+np.full((4,d+1),512,np.int64)
    target[:,0]=4
    target[0,:]-=24
    target[0,0]=24*q
    a,b=vec(q,d,target)
    cats=[lifted(q,d,x,j) for x,j in zip(s,v)]
    ids=prune(cats,a[0])
    rec=dict(order=n,q=q,frame=frame,index=d,generator=primitive_root(q),group=[6,q],
             centres=s.tolist(),v=v,layer_map=idx.tolist(),target=target.tolist(),
             border_source_sha256=digest,catalogues=[len(cat[0]) for cat in cats],status="NO_HIT")
    if ids is not None:
        largest=int(np.argmax(list(map(len,ids))))
        c=cats[largest]
        ig=ids[largest]
        w=c[3][ig]
        ok=np.ones(len(w),bool)
        for i in range(1,d):
            new=w.copy()
            new[:,:,1:]=np.roll(w[:,:,1:],i,axis=2)
            ok&=c[2][ig]<=new.reshape(len(new),-1).astype(np.uint64)@HASH[:4*(d+1)]
        ids[largest]=ig[ok]
        rec.update(retained=list(map(len,ids)))
        print(n,frame,rec['retained'],flush=True)
        hits,cnt=matcher.search([a[2][i] for a,i in zip(cats,ids)],b[0])
        rec.update(pairs=cnt)
        for t in hits:
            ix=[i[j] for i,j in zip(ids,t)]
            if not np.array_equal(sum(a[3][j] for a,j in zip(cats,ix)),target):continue
            sol=[a[0][j] for a,j in zip(cats,ix)]
            masks=[sum(1<<i for i,x in enumerate(u.ravel()) if x<0) for u in sol]
            rec.update(masks=masks,status="FOUND")
            break
    print(rec,flush=True)
    path.write_text(json.dumps(rec,separators=(",",":"))+"\n",encoding="utf-8",newline="\n")
    return rec["status"]=="FOUND"


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--exe",type=Path,required=True)
    args=ap.parse_args()
    with Matcher(args.exe) as m:
        for f in [1388,2396]:
            if study(349,4,f,m):break
