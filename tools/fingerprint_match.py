"""Additive fingerprints for four exact integer vectors. Use full comparison on every hit."""
from itertools import product
from math import ceil,log2
import struct
import subprocess
import numpy as np


class Matcher:
    def __init__(self,exe):
        self.process=subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    def close(self):
        if self.process.poll() is None:
            self.process.stdin.write(struct.pack("<i",-1))
            self.process.stdin.close()
        if self.process.wait()!=0:raise RuntimeError("fingerprint matcher failed")
    def __enter__(self):return self
    def __exit__(self,*args):self.close()

    def search(self,keys,target):
        a,b,c,d=sorted(range(4),key=lambda i:len(keys[i]))
        perm=(a,d,b,c)
        work=min(len(keys[a])*len(keys[d]),len(keys[b])*len(keys[c]))
        if not work:return [],0
        bits=max(0,ceil(log2(work/70000)))
        # Subtract a fixed element per list to detect common low zero bits.
        adjusted=[np.asarray(arr,dtype=np.uint64)-np.uint64(arr[0]) for arr in keys]
        offset=(int(target)-sum(int(arr[0]) for arr in keys))%2**64
        z=0
        for u in adjusted:z|=int(np.bitwise_or.reduce(u))
        shift=(z&-z).bit_length()-1 if z else 0
        # Ignore common zero bits only for partitioning. Retain the full hash.
        if offset%2**shift:return [],0
        if bits>16 or bits+shift>64:raise ValueError("use smaller pair lists")
        f=self.process.stdin
        f.write(struct.pack("<iiQ",bits,shift,offset))
        for i in perm:
            f.write(struct.pack("<i",len(adjusted[i])))
            f.write(adjusted[i].astype("<u8",copy=False).tobytes())
        f.flush()
        found=[]
        while True:
            s=self.process.stdout.readline().split()
            if not s:raise RuntimeError("fingerprint subprocess stopped")
            if s[0]==b"checked":return found,int(s[1])
            if s[0]!=b"candidate":raise RuntimeError(s)
            ids=[0]*4
            for i,j in zip(perm,s[1:],strict=True):ids[i]=int(j)
            found.append(tuple(ids))


def check(exe):
    rng=np.random.default_rng(1218)
    with Matcher(exe) as m:
        for k in range(8):
            v=[rng.integers(0,2**64,n,dtype=np.uint64) for n in (4,8,9,5)]
            if k%2:v=[x%5 for x in v]
            t=sum(int(x[-1]) for x in v)%2**64
            hits,_=m.search(v,t)
            expected=[p for p in product(*map(lambda t:range(len(t)),v))
                      if sum(int(x[i]) for x,i in zip(v,p))%2**64==t]
            assert sorted(hits)==expected
        v=[64*rng.integers(0,2**58,n,dtype=np.uint64) for n in (511,1209,412,771)]
        t=sum(int(x[-1]) for x in v)%2**64
        hits,work=m.search(v,t)
        assert hits==[(510,1208,411,770)] and work>0
        assert m.search(v,t^1)==([],0)
    print("all fingerprint checks passed")


if __name__=="__main__":
    import sys
    check(sys.argv[1])
