"""Construct order 21292 from the four origin positions of the cyclic GS certificate."""
from pathlib import Path
import argparse
import json
import numpy as np

from replay_cyclotomic_mod512 import read_found, words, check_shifts, matrix, array_rows, verify, receipt

SOURCE=Path("results/cyclo_9004_i18_20261217.jsonl")
OUT=Path("results/extend_9004_21292_20261217.json")
PATCH={"coset_indices":[2,2],"group":[7,439],"index":None,"masks":[58,58,58,510],"p":3073}
K=np.array([[1,-1,-1,-1],[1,1,-1,1],[1,1,1,-1],[1,-1,1,1]],dtype=np.int8)


def character_class(x,p):
    return 0 if x==0 else (1 if pow(x,(p-1)//2,p)==1 else 2)


def template():
    # The CRT identification here uses the cyclic order rather than lexicographic order.
    p=PATCH["p"]
    labels=np.array([3*character_class(t%7,7)+character_class(t%439,439) for t in range(p)])
    w=1-2*((np.array(PATCH["masks"])[:,None]>>labels)&1)
    assert np.all(w[:,0]==1)
    return w.astype(np.int8)


def structure():
    g,w=words(read_found(SOURCE))
    assert g==7 and check_shifts(w)==[[1024,2250]]
    v=template()
    p=PATCH["p"]
    sums=v.sum(axis=1)
    assert p%512==1 and np.all((sums-1)%256==0) and (sums-1).sum()%512==0
    paf=[int((v*np.roll(v,j,axis=1)).sum()) for j in range(1,p)]
    assert all((k+9004-4)%512==0 for k in paf)
    checks=dict(shifts=len(paf),within_block_residues=sorted(set(k%512 for k in paf)),
                cross_block_residue=0,gram_diagonal=4*p,constant_check=True)
    return dict(order=21292,seed=9004,step=4*(p-1),corner_locations=[0,2251,4502,6753],
                patch=PATCH,sums=sums.tolist(),paf=sorted(set(paf)),rows=checks,columns=checks)


def expand():
    g,w=words(read_found(SOURCE))
    h=matrix(w)
    loc=np.arange(4)*2251
    idx=np.concatenate((loc,np.delete(np.arange(9004),loc)))
    h=h[np.ix_(idx,idx)]
    assert np.array_equal(h[:4,:4],K)
    v=template()
    p=v.shape[1]
    n=4*p
    a=np.empty((21292,21292),dtype=np.int8)
    for j in range(0,n,96):
        a[j:min(j+96,n),:n]=array_rows(v,np.arange(j,min(j+96,n)))
    for j in range(4):
        a[j*p:(j+1)*p,n:]=h[j,4:]
        a[n:,j*p:(j+1)*p]=h[4:,j,None]
    a[n:,n:]=h[4:,4:]
    return a


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--write",action="store_true")
    ap.add_argument("--packed",type=Path)
    ap.add_argument("--structure-only",action="store_true")
    args=ap.parse_args()
    result=structure()
    print(result,flush=True)
    if not args.structure_only:
        result["full_matrix"]=verify(expand(),args.packed)
        receipt(result,OUT,args.write)
