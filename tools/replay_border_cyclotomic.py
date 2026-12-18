"""Verify the four-row border by CRT and integer inner products independently of the solver."""
import argparse
import json
from collections import Counter
from math import isqrt, gcd
from pathlib import Path
import numpy as np
from replay_cyclotomic_mod512 import read_found, matrix, verify, receipt

K=2*np.eye(4,dtype=np.int8)-np.ones((4,4),dtype=np.int8)
E=np.array([[1,1,1,1],[1,-1,1,-1],[1,-1,-1,1],[1,1,-1,-1]],dtype=np.int8)
F=np.array([[1,1,1,1],[-1,1,1,-1],[-1,-1,1,1],[-1,1,-1,1]],dtype=np.int8)


def border_record(path):
    rows = list(map(json.loads, path.read_bytes().splitlines()))
    if any(t.get("found") for t in rows):
        row, = (t for t in rows if t.get("found"))
        q,d=row["prime"],row["index"]
        a=np.array(row["found"])
        assert a.shape==(4,6,d+1) and (abs(a)==1).all()
        masks=[sum(1<<i for i,x in enumerate(w.ravel()) if x<0) for w in a]
        paf=sorted({-4} | {512*z-4 for v in row["cosets"] for z in v})
        return dict(order=24*q+4,layers=6,q=q,index=d,masks=masks,paf=paf)
    return read_found(path)


def build(path):
    r=border_record(path)
    q,d=r["q"],r["index"]
    layers=r.get("layers",2)
    length=layers*q
    assert q>2 and not any(q%j==0 for j in range(2,isqrt(q)+1))
    assert d>0 and (q-1)%d==0 and gcd(layers,q)==1 and r["order"]==4*length+4
    assert len(r["masks"])==4 and all(0<=m<1<<(layers*(d+1)) for m in r["masks"])
    g=next(j for j in range(2,q) if len({pow(j,k,q) for k in range(q-1)})==q-1)
    label={pow(g,k,q):1+k%d for k in range(q-1)}
    label[0]=0
    # CRT t -> (t mod layers, t mod q).
    w=np.array([[1-2*((m>>((t%layers)*(d+1)+label[t%q]))&1) for t in range(length)]
                for m in r["masks"]],dtype=np.int8)
    sums=w.sum(1)
    assert (sums%512).tolist()==[2,0,0,0]
    hist=Counter(int((w*np.roll(w,t,axis=1)).sum()) for t in range(1,length))
    assert sorted(hist)==r["paf"] and all((k+4)%512==0 for k in hist)
    assert np.all(K@K.T==4*np.eye(4)) and np.all(E@E.T==4*np.eye(4)) and np.all(F@F.T==4*np.eye(4))
    assert not (K@F.T+2*E).any() and not (K.T@E+2*F.T).any()
    data=dict(source=path.as_posix(),order=4*length+4,q=q,generator=g,index=d,masks=r["masks"],sums=sums.tolist(),
              paf_counts=[[k,hist[k]] for k in sorted(hist)],modulus=512)
    if layers!=2:data["layers"]=layers
    a=np.block([[K,np.repeat(E,length,axis=1)],[np.repeat(F,length,axis=0),matrix(w)]])
    return data,a


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("path",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--packed",type=Path)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    data,a=build(args.path)
    print(data,flush=True)
    data["full_matrix"]=verify(a,args.packed)
    receipt(data,args.out,args.write)
