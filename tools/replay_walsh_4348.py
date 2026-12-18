"""Reconstruct the 4348 sign matrix from its Walsh search result and public frame."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from search_hanson_border import read_border,check_compressed,array,compress,group_tables
from search_paley_two_rank4 import primitive_root
from replay_cyclotomic_mod512 import verify,receipt

RAW=Path("results/walsh_4348_1916_i10_20261218.jsonl")
OUT=Path("results/walsh_4348_verified_20261218.json")


def rebuild():
    r,=[row for row in map(json.loads,RAW.read_bytes().splitlines()) if row["status"]=="FOUND"]
    assert r["order"]==4348 and r["index"]==10 and r["group"]==[2,2,271]
    quotient,_,_,_,blocks,_,digest=read_border(r["frame"])
    assert quotient==(2,2) and digest==r["border_source_sha256"] and r["frame"]==1916
    q,d=271,10
    g=primitive_root(q)
    label={pow(g,i,q):1+i%d for i in range(q-1)}
    label[0]=0
    assert len(label)==q and len(r["masks"])==4 and all(0<=m<2**44 for m in r["masks"])
    w=np.array([[1-2*((m>>(11*t+label[x]))&1) for t in range(4) for x in range(q)]
                for m in r["masks"]],dtype=np.int8)
    t=np.arange(q*4)//q
    z=compress(w,t,4)
    assert z.tolist()==r["layer_sums"]
    check_compressed(z,blocks,quotient,q,512)
    plus,inv=group_tables((2,2,q))
    count={}
    for side,shifts in (("rows",plus),("columns",plus[inv])):
        c=np.einsum("ksx,kx->s",w[:,shifts],w,dtype=np.int64)
        assert c[0]==4336 and np.array_equal(c[1:],(4-16*(t==0)+512*(np.arange(len(t))%q!=0))[1:])
        count[side]=[list(k) for k in sorted(Counter(c[1:].tolist()).items())]
    K,E,F=[a.astype(np.int8) for a in blocks]
    matrix=np.block([[K,np.repeat(E,q,1)],[np.repeat(F,q,0),array(w,plus,inv)]])
    def pack(a):
        return [np.packbits(row<0,bitorder="big").tobytes().hex()[:(len(row)+3)//4] for row in a]
    doc=dict(order=4348,modulus=512,group=r["group"],q=q,generator=g,index=d,masks=r["masks"],
             source=RAW.as_posix(),frame_order=1916,frame_source_sha256=digest,layer_sums=z.tolist(),
             K=pack(K),E=pack(E),FT=pack(F.T),correlations=count)
    return doc,matrix


if __name__=="__main__":
    if not __debug__:raise RuntimeError("run without -O")
    ap=ArgumentParser()
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    doc,mat=rebuild()
    print(doc,flush=True)
    doc["full_matrix"]=verify(mat)
    receipt(doc,OUT,args.write)
