"""Optional packed all-pairs verifier and streaming construction for large GS arrays."""
from collections import Counter
from hashlib import sha256
from math import gcd
import os
from pathlib import Path
import subprocess
import numpy as np


def histogram(packed,n,threads):
    assert packed.shape==(n,(n+7)//8) and packed.dtype==np.uint8
    if not threads:
        v=[int.from_bytes(r,"little") for r in packed]
        assert max(v)<1<<n
        hist=Counter()
        for i,x in enumerate(v):
            for j in range(i):
                hist[n-2*(v[j]^x).bit_count()]+=1
        return hist
    cmd=["pwsh","-NoProfile","-NonInteractive","-File",str(Path(__file__).with_suffix(".ps1")),str(n),str(threads)]
    p=subprocess.run(cmd,input=memoryview(packed).cast("B"),stdout=subprocess.PIPE,check=True)
    return Counter({int(x):int(y) for x,y in (line.split() for line in p.stdout.splitlines())})


def validate(packed,n,threads):
    hist=histogram(packed,n,threads)
    count=sum(hist.values())
    assert count==n*(n-1)//2 and all(-n<=k<=n and k%512==0 and hist[k]>0 for k in hist)
    return dict(diagonal=n,pairs_checked=count,off_diagonal=[[k,hist[k]] for k in sorted(hist)],
                gcd=gcd(*hist),bad_pairs_mod512=0,mod512=True)


def transpose(data,n):
    out=np.empty_like(data)
    for i in range(0,n,256):
        chunk=np.unpackbits(data[i:i+256],axis=1,count=n,bitorder="little")
        out[:,i//8:i//8+32]=np.packbits(chunk.T,axis=1,bitorder="little")
    return out


def verify_packed(data,n):
    assert data.shape==(n,(n+7)//8)
    result=dict(order=n,encoding="row-major, negative=1, LSB first, zero-pad each row")
    threads=int(os.environ.get("MOLDET_REPLAY_THREADS","0"))
    for side in ("rows","columns"):
        if side=="columns":data=transpose(data,n)
        result["sha256_packed_"+side]=sha256(data).hexdigest()
        result[side]=validate(data,n,threads)
        print(n,side,result[side],flush=True)
    return result


def pack_gs(words):
    from replay_cyclotomic_mod512 import array_rows
    n=4*words.shape[1]
    out=np.empty((n,(n+7)//8),dtype=np.uint8)
    for i in range(0,n,96):
        arr=array_rows(words,np.arange(i,min(i+96,n)))
        assert ((arr==1)|(arr==-1)).all()
        out[i:i+len(arr)]=np.packbits(arr<0,axis=1,bitorder="little")
    return out


if __name__=="__main__":
    rng=np.random.default_rng(217)
    for n in (172,385,1024):
        a=rng.integers(0,2,(n,n),dtype=np.uint8)
        x=np.packbits(a,axis=1,bitorder="little")
        assert np.array_equal(transpose(x,n),np.packbits(a.T,axis=1,bitorder="little"))
        expected=histogram(x,n,0)
        assert expected==histogram(x,n,3)
    print("bit counts agree including non-byte-aligned rows")
