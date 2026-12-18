"""C11 times F359. The angular constant part has just three negative impulses."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import product
import json
import numpy as np
from symmetric_fibres import certificate
from fingerprint_match import Matcher


def paf(x):
    return np.column_stack([(x*np.roll(x,i,axis=1)).sum(1) for i in range(1,6)])


def seeds(h):
    x=np.array(list(product((1,-1),repeat=11)),np.int32)
    shift=np.arange(11)
    val=2**shift
    y=x[(x@val>=x[:,(-shift)%11]@val)&(x[:,0]>0)]
    W=[y[y.sum(1)==v] for v in (-3,1,5)]
    z=x[x.sum(1)==3]
    z=z[np.logical_and.reduce([(z@val)>=z[:,(k+sg*shift)%11]@val for sg in (1,-1) for k in range(11)])]
    W.append(z)
    V=[np.column_stack((paf(a),a[:,1:6]+a[:,10:5:-1] if j<3 else np.zeros((len(a),5),int))) for j,a in enumerate(W)]
    # Use an exact meet in the middle rather than a solver status.
    X=(V[0][:,None]+V[3]).reshape(-1,10)
    Y=(V[1][:,None]+V[2]).reshape(-1,10)
    t=X.astype(np.uint64)@h
    key=-Y.astype(np.uint64)@h
    idx=t.argsort()
    L=t[idx].searchsorted(key)
    H=t[idx].searchsorted(key,side="right")
    for k in np.flatnonzero(H>L):
        for j in idx[L[k]:H[k]]:
            a,b=divmod(j,len(W[3]))
            c,d=divmod(k,len(W[2]))
            if (X[j]+Y[k]).any():continue
            yield np.array([W[0][a],W[1][c],W[2][d],W[3][b]])


def main(exe):
    h=np.random.default_rng(359).integers(0,2**64,10,dtype=np.uint64)
    S=list(seeds(h))
    print("seeds",len(S),flush=True)
    v=np.zeros((4,11),np.int32)
    v[:3,0]=-1
    U=np.array(list(product((1,-1),repeat=10)),np.int32)
    U=np.column_stack((np.zeros(len(U),int),U))
    X=np.array(list(product((1,-1),repeat=11)),np.int32)
    X=X[np.isin(abs(X.sum(1)),[1,3,5])]
    W=[U,U,U,X]
    g=paf(U)
    G=[g,g,g,paf(X)]
    work=0
    out=Path("results/sparse_fibres_15796_i2_20261218.jsonl")
    with Matcher(exe) as m:
        for i,s in enumerate(S):
            t=s-v
            B=[w@np.stack([np.roll(b,k)-np.roll(b,-k) for k in range(1,6)]).T for b,w in zip(t,W)]
            val=[np.column_stack((a,b)) for a,b in zip(G,B)]
            got,c=m.search([z.astype(np.uint64)@h for z in val],0)
            work+=c
            for ids in got:
                if sum(z[j] for z,j in zip(val,ids)).any():continue
                a=np.array([w[j] for w,j in zip(W,ids)])
                rec=certificate(s,v,a,359)
                rec.update(seed_number=i,seeds=len(S),s=s.tolist(),v=v.tolist(),a=a.tolist(),pairs=work)
                print(rec,flush=True)
                out.write_text(json.dumps(rec,separators=(",",":"))+"\n",encoding="utf-8",newline="\n")
                return
            if (i+1)%200==0:print(i+1,work,flush=True)
    rec=dict(order=15796,group=[11,359],index=2,impulses=v.tolist(),status="NO_HIT",seeds=len(S),pairs=work)
    print(rec,flush=True)
    out.write_text(json.dumps(rec,separators=(",",":"))+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--exe",type=Path,required=True)
    main(ap.parse_args().exe)
