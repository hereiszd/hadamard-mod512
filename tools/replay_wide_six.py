"""Reconstruct the 8396 sign matrix from its six-layer search result and public frame."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from search_hanson_border import read_border,check_compressed,array,compress,group_tables
from search_paley_two_rank4 import primitive_root
from replay_cyclotomic_mod512 import verify,receipt

RAW=Path("results/wide_six_8396_f1388_i4_20261218.jsonl")
OUT=Path("results/wide_six_8396_verified_20261218.json")


def rebuild():
    r,=[row for row in map(json.loads,RAW.read_bytes().splitlines()) if row["status"]=="FOUND"]
    assert r["order"]==8396 and r["index"]==4 and r["group"]==[6,349]
    quotient,_,_,_,blocks,_,digest=read_border(r["frame"])
    assert quotient==(6,) and digest==r["border_source_sha256"] and r["frame"]==1388
    q,d=349,4
    g=primitive_root(q)
    label={pow(g,i,q):1+i%d for i in range(q-1)}
    label[0]=0
    assert len(label)==q and len(r["masks"])==4 and all(0<=m<2**30 for m in r["masks"])
    w=np.array([[1-2*((m>>(5*t+label[x]))&1) for t in range(6) for x in range(q)]
                for m in r["masks"]],dtype=np.int8)
    t=np.arange(q*6)//q
    z=compress(w,t,6)
    assert (z==np.array(r["centres"])+174*np.array(r["v"])[:,None]).all()
    check_compressed(z,blocks,quotient,q,512)
    plus,inv=group_tables((6,q))
    count={}
    for side,shifts in (("rows",plus),("columns",plus[inv])):
        c=np.einsum("ksx,kx->s",w[:,shifts],w,dtype=np.int64)
        assert c[0]==8376 and np.array_equal(c[1:],(4-24*(t==0)+512*(np.arange(len(t))%q!=0))[1:])
        count[side]=[list(k) for k in sorted(Counter(c[1:].tolist()).items())]
    K,E,F=[a.astype(np.int8) for a in blocks]
    matrix=np.block([[K,np.repeat(E,q,1)],[np.repeat(F,q,0),array(w,plus,inv)]])
    def pack(a):
        return [np.packbits(row<0,bitorder="big").tobytes().hex()[:(len(row)+3)//4] for row in a]
    doc=dict(order=8396,modulus=512,group=r["group"],q=q,generator=g,index=d,masks=r["masks"],
             source=RAW.as_posix(),frame_order=1388,frame_source_sha256=digest,layer_sums=z.tolist(),
             K=pack(K),E=pack(E),FT=pack(F.T),correlations=count)
    return doc,matrix


if __name__=="__main__":
    if not __debug__:raise RuntimeError("run without -O")
    ap=ArgumentParser()
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    doc,mat=rebuild()
    print(doc,flush=True)
    from packed_gram import verify_packed
    doc["full_matrix"]=verify_packed(np.packbits(mat<0,axis=1,bitorder="little"),len(mat))
    receipt(doc,OUT,args.write)
