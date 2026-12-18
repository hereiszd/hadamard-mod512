"""Independent replay from exponent masks, including every row/column pair of the GS matrix."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import isqrt, gcd
from pathlib import Path
import numpy as np


def read_found(path):
    rows=[json.loads(s) for s in path.read_bytes().splitlines()]
    cert,=[r for r in rows if r["status"]=="FOUND"]
    if "index" not in cert:
        cert["index"]=cert["d"]
    return cert


def words(cert):
    p,index=cert["p"],cert["index"]
    assert p>2 and all(p%d for d in range(2,isqrt(p)+1)) and (p-1)%index==0
    g=next(a for a in range(2,p) if len({pow(a,k,p) for k in range(p-1)})==p-1)
    assert len(cert["masks"])==4
    w=np.ones((4,p),dtype=np.int8)
    for j,m in enumerate(cert["masks"]):
        assert not m&1 and 0<=m<2**(index+1)
        for k in range(p-1):
            if m>>(1+k%index)&1:
                w[j,pow(g,k,p)]=-1
    return g,w


def check_shifts(w):
    # Python integer rotations, no search routines or subgroup reduction.
    p=w.shape[1]
    support=[sum(1<<i for i,a in enumerate(row) if a<0) for row in w]
    full=(1<<p)-1
    def corr(t):
        return 4*p-2*sum((x^(((x<<t)&full)|(x>>(p-t)))).bit_count() for x in support)
    hist=Counter(corr(t) for t in range(1,p))
    assert corr(0)==4*p and all(x%512==0 for x in hist)
    return [[k,hist[k]] for k in sorted(hist)]


def array_rows(w,rows):
    # Blocks encoded by signed 1-based word number; negative off-diagonal argument
    # above/below the first row and column, positive for the transposed words.
    p=w.shape[1]
    R=np.array([[1,-2,-3,-4],[2,1,-4,3],[3,4,1,-2],[4,-3,2,1]])
    block,i=np.divmod(rows[:,None],p)
    j=np.arange(p)
    dest=np.empty((len(rows),4*p),dtype=np.int8)
    for k in range(4):
        spec=R[block,k]
        idx=np.where(block==k,j-i,np.where((block==0)|(k==0),-i-j,i+j))%p
        dest[:,k*p:(k+1)*p]=np.sign(spec)*w[abs(spec)-1,idx]
    return dest


def matrix(w):
    n=4*w.shape[1]
    out=np.empty((n,n),dtype=np.int8)
    for start in range(0,n,96):
        out[start:start+96]=array_rows(w,np.arange(start,min(n,start+96)))
    return out


def pack(matrix):
    n=len(matrix)
    assert matrix.shape==(n,n)
    packed=np.empty((n,(n+7)//8),dtype=np.uint8)
    for i in range(0,n,256):
        v=matrix[i:i+256]
        assert ((v==1)|(v==-1)).all()
        packed[i:i+256]=np.packbits(v<0,axis=1,bitorder="little")
    return packed


def gram(packed,n):
    v=[int.from_bytes(r,"little") for r in packed]
    assert len(v)==n and max(v)<1<<n
    hist=Counter()
    for i,x in enumerate(v):
        for j in range(i):
            hist[n-2*(v[j]^x).bit_count()]+=1
    count=sum(hist.values())
    assert count==n*(n-1)//2 and all(k%512==0 for k in hist)
    return dict(diagonal=n,pairs_checked=count,off_diagonal=[[k,hist[k]] for k in sorted(hist)],
                gcd=gcd(*hist),bad_pairs_mod512=0,mod512=True)


def verify(matrix,save=None):
    result=dict(order=len(matrix),encoding="row-major, negative=1, LSB first, zero-pad each row")
    for side,x in (("rows",matrix),("columns",matrix.T)):
        data=pack(x)
        result["sha256_packed_"+side]=sha256(data).hexdigest()
        if save and side=="rows":
            Path(save).write_bytes(data.tobytes())
        result[side]=gram(data,len(x))
        print(side,result[side],flush=True)
    return result


def replay(path,save=None):
    cert=read_found(path)
    g,w=words(cert)
    paf=check_shifts(w)
    assert paf==cert["autocorrelations"]
    result=dict(source=path.as_posix(),order=4*cert["p"],prime=cert["p"],index=cert["index"],
                generator=g,masks=cert["masks"],modulus=512,status="PROVED",
                sums=w.sum(axis=1).tolist(),off_zero_autocorrelations=[i for i,_ in paf],
                correlation_counts=paf)
    print(result,flush=True)
    result["full_matrix"]=verify(matrix(w),save)
    return result


def receipt(data,path,write):
    if write:
        path.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8",newline="\n")
    else:
        assert json.loads(path.read_bytes())==data


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("path",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--packed",type=Path)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    receipt(replay(args.path,args.packed),args.out,args.write)
