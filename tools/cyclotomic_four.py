"""Cyclic sign GS words of prime order p, even index 2L with -1 in class L.
For normalized words of weight k=m*h put v_t=|D intersect (D+t)|-k.
Sum of correlations at t is 4(p+sum v_t), so we match modulo 128.
One of L coordinates is redundant given the sum of the overlaps.
"""
import argparse
from collections import Counter
from functools import cache
from itertools import permutations, combinations_with_replacement
import json
import math
from pathlib import Path
import subprocess
import time
import numpy as np

from search_2876 import coset_labels, words_for
from search_paley_two_rank4 import primitive_root

DTYPE = np.dtype([("x","<u8"),("y","<u8"),("m","<i4")])


def params(p,index):
    assert p>2 and p%2 and not any(p%j==0 for j in range(2,math.isqrt(p)+1))
    assert 2<=index<=30 and index%2==0 and (p-1)%index==0
    return (p-1)//index,index//2


def total(p,index,weights):
    h,L = params(p,index)
    # Each inverse pair of cosets gives 2*h lags.
    return L*p-sum(m*(p-m*h)//2 for m in weights)


def ranking(p,index):
    h,L = params(p,index)
    out = []
    for prof in combinations_with_replacement(range(index+1),4):
        s = total(p,index,prof)
        if s%128: continue
        n = [max(1,math.comb(index,i)/2) for i in prof]
        variance = sum(p*(x/index*(1-x/index))**2 for x in prof)
        per = math.prod(n)/L/math.prod(math.factorial(x) for x in Counter(prof).values())
        cost = min(a*b+c*max(1,d/L) for a,b,c,d in permutations(n))
        # Ranking heuristic only. No exclusions based on this score.
        likelihood = per*math.sqrt(L)/(math.sqrt(2*math.pi*max(1,variance)))**(L-1)
        out.append((s%(128*L)!=0,-likelihood/cost,prof))
    return [t for _,_,t in sorted(out)]


@cache
def tables(p,index):
    labels = coset_labels(p,primitive_root(p),index)
    h,L=params(p,index)
    assert np.all((labels[1:]-labels[:0:-1])%index==L)
    u=labels.astype(np.int32)
    T=[]
    for j in range(L):
        t=int(np.flatnonzero(u==1+j)[0])
        a=u*(index+1)+np.roll(u,t)
        T.append(np.bincount(a,minlength=(index+1)**2).reshape(index+1,index+1)[1:,1:])
    return labels,np.array(T,dtype=np.int32)


def canonical(index,m):
    limit=(1<<index)-1
    weight=min(m,index-m)
    data=[]
    for start in range(0,limit+1,1<<20):
        x=np.arange(start,min(start+(1<<20),limit+1),dtype=np.int32)
        x=x[np.bitwise_count(x)==weight]
        if m>index-m:
            x=limit^x
        for j in range(1,index):
            y=((x<<j)&limit)|(x>>(index-j))
            x=x[x<=y]
            if not len(x):break
        if x.size:data.append(x)
    return np.concatenate(data)


def catalog(p,index,m,nmax=0,seed=0):
    h,L=params(p,index)
    labels,T=tables(p,index)
    masks=canonical(index,m)
    nc=len(masks)
    if nmax and nc>nmax:
        masks=np.random.default_rng(seed+m).choice(masks,nmax,replace=False)
    scores=[]
    for j in range(0,len(masks),25000):
        x=(masks[j:j+25000,None]>>np.arange(index,dtype=np.int32))&1
        y=np.column_stack([((x@A)*x).sum(1,dtype=np.int32)-m*h for A in T])
        assert np.all(y.sum(1)==-m*(p-m*h)//2)
        scores.append(y)
    return masks,np.vstack(scores),nc


def packed(masks,v,add):
    L=v.shape[1]
    out=np.empty(len(v),dtype=DTYPE)
    coef=np.random.default_rng(321).integers(0,128,(L-1,2),dtype=np.int32)
    for i in range(0,len(v),50000):
        dest=out[i:i+50000]
        u=(v[i:i+50000,:-1]+add)&127
        w=np.zeros((len(u),16),dtype=np.uint8)
        w[:,2:L+1]=u
        w[:,:2]=(u@coef)&127
        dest['x'],dest['y']=w.view('<u8').T
        dest['m']=masks[i:i+50000]
    return out


def run_case(p,index,profile,exe,getcat,requested_bits=None,start=0,steps=None,chunk=0,record=None):
    h,L=params(p,index)
    s=total(p,index,profile)
    assert s%128==0
    cats=[getcat(m) for m in profile]
    def workload(perm):
        a,b,c,d=(len(cats[i][0]) for i in perm)
        return a*L*b*L+c*L*d
    perm=min(permutations(range(4)),key=workload)
    work=workload(perm)
    bits=requested_bits if requested_bits is not None else min(14,max(0,math.ceil(math.log2(max(work/1500000,1)))))
    end=1<<bits
    if steps is not None:end=min(end,start+steps)
    assert 0<=start<end
    row=dict(p=p,index=index,profile=list(profile),total_units=s//128,permutation=perm,
             catalogues=[(len(c[0]),c[2]) for c in cats],bits=bits,start=start,end=end,work=work)
    with subprocess.Popen([str(exe),str(bits),str(start),str(end),str(chunk)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for j,a in enumerate(perm):
            masks,v,_=cats[a]
            # Rotation by L is inversion, so L rotations suffice. Fix the last word.
            rotations=1 if j==3 else L
            proc.stdin.write((len(masks)*rotations).to_bytes(4,"little"))
            for k in range(rotations):
                r=((masks<<k)&((1<<index)-1))|(masks>>(index-k))
                z=packed(r,np.roll(v,k,axis=1),p if not j else 0)
                proc.stdin.write(memoryview(z).cast("B"))
                del r,z
        proc.stdin.close()
        while True:
            result=proc.stdout.readline().decode("ascii").split()
            if not result or result[0]!="chunk":break
            k=int(result[1])
            assert start<k<end and k==start+chunk
            record(dict(row,status="PARTIAL",end=k,pairs=int(result[2])))
            start=k
            row["start"]=k
        assert proc.wait()==0 and result
    if result[0]=="found":
        chosen=[2*int(x) for x in result[1:]]
        assert [x.bit_count() for x in chosen]==[profile[i] for i in perm]
        words=words_for(chosen,tables(p,index)[0])
        paf=[int((words*np.roll(words,j,axis=1)).sum()) for j in range(1,p)]
        assert len(chosen)==4 and all(k%512==0 for k in paf)
        row.update(masks=chosen,autocorrelations=sorted(Counter(paf).items()),status="FOUND")
    else:
        assert result[0]=="empty"
        complete=all(a==b for a,b in row["catalogues"]) and start==0 and end==1<<bits
        row.update(status="EXCLUDED" if complete else "PARTIAL",pairs=int(result[1]))
    return row


def run(p,index,exe,path,profile,limit,nmax,seed,bits,start,steps,stop,omit_sparse,constant,chunk):
    choices=ranking(p,index)
    if profile:
        assert tuple(profile) in choices
        choices=[tuple(profile)]
    if omit_sparse is not None:
        choices=[t for t in choices if max(min(m,index-m) for m in t)>omit_sparse]
    if constant:
        choices=[t for t in choices if total(p,index,t)%(64*index)==0]
    if limit:choices=choices[:limit]
    @cache
    def getcat(m):
        return catalog(p,index,m,nmax,seed)
    previous=[json.loads(line) for line in path.read_bytes().splitlines()] if path.exists() else []
    done=set()
    for r in previous:
        assert (r["p"],r["index"],r["nmax"],r["seed"])==(p,index,nmax,seed)
        if r["status"]=="FOUND":return
        if r["status"]=="EXCLUDED" or (r["start"]==start and r["end"]==min(1<<r["bits"],start+(steps or (1<<r["bits"]))) and bits in (None,r["bits"])):
            done.add(tuple(r["profile"]))
    print('selected',len(choices),'done',len(done),flush=True)
    t0=time.monotonic()
    def record(row):
        row.update(nmax=nmax,seed=seed)
        with path.open("a",encoding="utf-8",newline="\n") as f:
            f.write(json.dumps(row,separators=(",",":"))+"\n")
        print(row["profile"],row["start"],row["end"],row['status'],row.get("pairs"),row.get('masks'),round(time.monotonic()-t0,1),flush=True)
    for profile in choices:
        if time.time()>=stop:break
        if profile in done:continue
        offset=start
        if chunk:
            assert bits is not None and not steps
            for r in previous:
                if tuple(r["profile"])==profile and r["bits"]==bits and r["start"]==offset:
                    offset=r["end"]
            if offset==1<<bits:continue
        row=run_case(p,index,profile,exe,getcat,bits,offset,steps,chunk,record)
        record(row)
        if row['status']=="FOUND":return


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument('p',type=int)
    ap.add_argument('index',type=int)
    ap.add_argument('--exe',required=True)
    ap.add_argument('--path',required=True,type=Path)
    ap.add_argument('--profile',nargs=4,type=int)
    ap.add_argument('--limit',type=int)
    ap.add_argument('--nmax',type=int,default=0)
    ap.add_argument('--seed',type=int,default=321)
    ap.add_argument('--bits',type=int,choices=range(15))
    ap.add_argument('--start',type=int,default=0)
    ap.add_argument('--steps',type=int)
    ap.add_argument('--chunk',type=int,default=0)
    ap.add_argument('--stop',type=int,default=2**40)
    ap.add_argument('--omit-sparse',type=int)
    ap.add_argument('--constant',action="store_true")
    run(**vars(ap.parse_args()))
