"""Four-layer signatures with a streamed check of cyclic two-layer border lifts."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path
import subprocess
from time import monotonic,time

import numpy as np
from border_cyclotomic import necklaces,rotated,profiles,action
from cyclotomic_four import packed
from search_2876 import words_for


def solve(q,d,which,profile,cat,exe,bits,start,end,chunk,nmax,seed,save):
    _,units,t=profile
    i,m,x,*y=t
    kinds=[(i,m,x)]+[(1,d,v) for v in y]
    cats=[cat(*k) for k in kinds]
    counts=[len(c[0]) for c in cats]
    L=d//2
    def sizes(perm):
        a,b,c,e=(counts[k] for k in perm)
        return a*b*L*L,c*e*L
    perm=min(permutations(range(4)),key=lambda p:(sum(sizes(p)),min(sizes(p)),-counts[p[3]]))
    work=sizes(perm)
    if min(work)>(1<<bits)*4000000:
        raise ValueError("reduce --nmax or use more buckets")
    n=8*q+4
    row=dict(order=n,index=d,q=q,which=which,profile=t,units=units,counts=counts,
             all_counts=[c[-1] for c in cats],permutation=perm,work=work,bits=bits,nmax=nmax,seed=seed)
    print("prefix",which,start,end,"counts",counts,"pairs",work,flush=True)
    # The original 4 line sums are exactly (2,0,0,0). Summing all nonzero
    # R(t)+4 gives 0. Noncentral inverse cosets have multiplicity 2*h,
    # so one such lag is redundant if the central swap is exactly -4.
    # At d<=14 the change of sign count at swap is 3+h*z with z<=56.
    # Since h odd, its residue mod 128 fixes z uniquely to 2*d.
    assert i==0 and m==d and d<=14
    with subprocess.Popen([exe,str(bits),str(start),str(end),str(chunk)],
                          stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for j,k in enumerate(perm):
            a,b,v,_=cats[k]
            rotations=1 if j==3 else L
            proc.stdin.write((len(a)*rotations).to_bytes(4,"little"))
            for r in range(rotations):
                masks,z=rotated(d,kinds[k][0],a,b,v,r)
                data=packed(masks,z,2*q+1 if not j else 0)
                proc.stdin.write(memoryview(data).cast("B"))
                del data,z,masks
        proc.stdin.close()
        while True:
            r=proc.stdout.readline().decode('ascii').split()
            if not r or r[0]!="chunk":break
            k=int(r[1])
            assert k==start+chunk and k<end
            save(dict(row,start=start,end=k,pairs=int(r[2]),status="PARTIAL"))
            start=k
        assert proc.wait()==0 and r
    if r[0]=="found":
        masks=[0]*4
        for j,k in enumerate(perm):masks[k]=int(r[j+1])
        lab,_=action(q,d)
        w=words_for(masks,lab.ravel()).reshape(4,2,q)
        assert w.sum((1,2)).tolist()==[2,0,0,0]
        paf=[int((w*np.roll(w,(a,b),axis=(1,2))).sum()) for a in range(2) for b in range(q) if a or b]
        assert all((s+4)%512==0 for s in paf)
        save(dict(row,start=start,end=end,status="FOUND",masks=masks,paf=sorted(set(paf))))
        return True
    assert r[0]=="empty"
    save(dict(row,start=start,end=end,pairs=int(r[1]),status="PARTIAL"))
    return False


def run(q,d,which,exe,bits,end,chunk,nmax,seed,path,stop):
    cases=profiles(q,d)
    assert 0<=bits<=14
    end=end or 1<<bits
    assert 0<end<=1<<bits
    @lru_cache(maxsize=4)
    def cat(i,m,x):
        return necklaces(q,d,i,m,x,nmax,seed)
    existing=[json.loads(line) for line in path.read_bytes().splitlines()] if path.exists() else []
    ts=monotonic()
    def save(r):
        with path.open("a",encoding="utf-8",newline="\n") as f:
            f.write(json.dumps(r,separators=(",",":"))+"\n")
        print(r["which"],r["start"],r["end"],r["status"],r.get("masks"),round(monotonic()-ts,2),flush=True)
    for k in which:
        start=0
        for r in existing:
            assert (r["q"],r["index"],r["bits"],r["nmax"],r["seed"])==(q,d,bits,nmax,seed)
            if r["status"]=="FOUND":return
            if r["which"]==k:
                assert start==r["start"] and list(cases[k][2])==r["profile"]
                start=r["end"]
        if time()>=stop:break
        if start>=end:continue
        if solve(q,d,k,cases[k],cat,exe,bits,start,end,chunk,nmax,seed,save):break


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("q",type=int)
    ap.add_argument("d",type=int)
    ap.add_argument("--which",nargs="+",type=int,required=True)
    ap.add_argument("--exe",required=True)
    ap.add_argument("--bits",type=int,default=14)
    ap.add_argument("--end",type=int)
    ap.add_argument("--chunk",type=int,default=128)
    ap.add_argument("--nmax",type=int,default=0)
    ap.add_argument("--seed",type=int,default=1218)
    ap.add_argument("--path",type=Path,required=True)
    ap.add_argument("--stop",type=int,default=2**40)
    run(**vars(ap.parse_args()))
