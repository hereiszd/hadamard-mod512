"""Rebuild the 3073-term patch for residue 316 using cyclic CRT and verify all pairs."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json
import numpy as np
from packed_gram import verify_packed
from replay_cyclotomic_mod512 import array_rows
from replay_direct_inflations import replay, seed_descriptor, seed_rows, CORNERS

OUT=Path("results/extend_2876_15164_20261218.json")


def construction():
    return dict(order=15164, seed_order=2876, rank=4, p=3073, group=[7,439],
                field_orders=[7,439], index=None, coset_indices=[2,6], modulus=512,
                masks=[693674,510720,1222528,728704], seed=seed_descriptor(2876),
                corner=dict(rows=[0,1,2,3], columns=[14,17,2,16], column_signs=[-1]*4))


def labels(p,d):
    g=next(a for a in range(2,p) if len({pow(a,j,p) for j in range(p-1)})==p-1)
    out=np.zeros(p,int)
    for j in range(p-1):out[pow(g,j,p)]=1+j%d
    return out


def structure():
    case=construction()
    case["structured_gram"]=replay(case)
    t=np.arange(3073)
    ix=7*labels(7,2)[t%7]+labels(439,6)[t%439]
    w=(1-2*((np.array(case["masks"])[:,None]>>ix)&1)).astype(np.int8)
    assert (w[:,0]==1).all() and (w.sum(1)==1).all()
    hist=Counter(int((w*np.roll(w,j,axis=1)).sum()) for j in range(1,3073))
    assert all((k-4+316)%512==0 for k in hist)
    case["cyclic_paf"]=[[k,hist[k]] for k in sorted(hist)]
    return case,w


def expand(case,w):
    h=seed_rows(2876,case["seed"],np.arange(2876)).astype(np.int8)
    cols=case["corner"]["columns"]
    h=h[:,cols+sorted(set(range(2876))-set(cols))]
    h[:,:4]*=-1
    assert np.array_equal(h[:4,:4],CORNERS[4])
    r,p,n=12292,3073,15164
    data=np.empty((n,(n+7)//8),np.uint8)
    for start in range(0,r,96):
        j=np.arange(start,min(r,start+96))
        val=np.hstack((array_rows(w,j),h[j//p,4:]))
        data[j]=np.packbits(val<0,axis=1,bitorder="little")
    for start in range(4,2876,96):
        z=h[start:start+96]
        val=np.hstack((z[:,:4].repeat(p,axis=1),z[:,4:]))
        data[r+start-4:r+start-4+len(z)]=np.packbits(val<0,axis=1,bitorder="little")
    return verify_packed(data,n)


if __name__=="__main__":
    if not __debug__:raise RuntimeError("run without -O")
    ap=ArgumentParser()
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    c,w=structure()
    print(c["cyclic_paf"],flush=True)
    c["full_matrix"]=expand(c,w)
    if args.write:OUT.write_text(json.dumps(c,indent=2)+"\n",encoding="utf-8")
    else:assert c==json.loads(OUT.read_bytes())
