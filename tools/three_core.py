"""Three-layer unbordered GS cores on C3 x Fq, even index, odd multiplier order."""
from argparse import ArgumentParser
from itertools import permutations
from collections import Counter
from pathlib import Path
from time import time
import subprocess
from math import isqrt,ceil,log2
import json
import numpy as np
from cyclotomic_four import packed
from six_lifts import matrices


def canonical(d):
    width=d+1
    limit=(1<<(3*width))-1
    def rot(v,k):
        m=v>>1
        return (v&1)+2*(((m<<k)&((1<<d)-1))|(m>>(d-k)))
    def join(A,B,C):
        return A+(B<<width)+(C<<(2*width))
    def images(x,k,s):
        a,b,c=[rot((x>>(j*width))&((1<<width)-1),k) for j in range(3)]
        if s:b,c=c,b
        for u in (join(a,b,c),join(b,c,a),join(c,a,b)):
            yield u
            yield u^limit
    v=np.arange((limit+1)//2,dtype=np.int32)
    for k,s in ((0,False),(d//2,True)):
        v=v[np.minimum.reduce(list(images(v,k,s)))>=v]
    fix=np.ones(len(v),bool)
    for k in range(d):
        for s in (False,True):
            fix&=np.minimum.reduce(list(images(v,k,s)))>=v
    return v,fix


def catalogue(q,d):
    h=(q-1)//d
    assert q%4==3 and h%2 and h*d==q-1 and d in (2,6)
    assert not any(q%k==0 for k in range(2,isqrt(q)+1))
    v,fix=canonical(d)
    pages=[]
    for b in range(0,len(v),20000):
        x=(1-2*((v[b:b+20000,None]>>np.arange(3*(d+1),dtype=np.int32))&1)).reshape(-1,3,d+1)
        u=(x[:,:,0]+h*x[:,:,1:].sum(2)).astype(np.int64)
        c=(x[:,:,0]*np.roll(x[:,:,0],1,axis=1)).sum(1)
        k=(abs(x[:,:,1:].sum(1))==3).sum(1)
        t0=(u*u).sum(1)
        t1=(u*np.roll(u,1,axis=1)).sum(1)
        assert ((t0-3)%(8*h)==0).all() and ((t1-c)%(4*h)==0).all()
        scores=[k,(t0-3)//(8*h),(t1-c)//(4*h)-k]
        for i,f in enumerate(matrices(q,d)):
            a=x@f
            for s in range(2):
                if not s and (not i or i>d//2):continue
                R=(a*np.roll(x,s,axis=1)).sum((1,2))
                assert ((R-3*q)%4==0).all()
                if not i:assert (R==c+h*(4*k-d)).all()
                scores.append((R-3*q)//4)
        pages.append(np.column_stack((c,*scores)).astype(np.int32))
    t=np.vstack(pages)
    return v,t,fix


def solve(q,d,j,k,v,t,fix,exe,save,start,stop):
    # j homogeneous central columns, k homogeneous angular columns.
    h=(q-1)//d
    assert (j-1+h*(k-d))%128==0
    neg=np.flatnonzero((t[:,1]<=k)&(t[:,1]>=k-3*d))
    groups={}
    for key in (0,1):
        for fixed in (False,True):
            u=neg[((t[neg,0]==3)==key)&(fix[neg] if fixed else True)]
            z=t[u,1:]&127
            codes=z.astype(np.uint8).view('V'+str(z.shape[1])).ravel()
            a=np.unique(codes,return_index=True)[1]
            groups[key,fixed]=(v[u[a]],z[a])
    def cost(p):
        a,b,c,e=[len(groups[y,i==3][0]) for i,y in enumerate(p)]
        return a*b+c*e
    seq=min(permutations([1]*j+[0]*(4-j)),key=cost)
    work=cost(seq)
    bits=min(14,max(0,ceil(log2(max(work/600000,1)))))
    end=1<<bits
    cats=[groups[x,i==3] for i,x in enumerate(seq)]
    args=dict(q=q,prime=q,p=3*q,index=d,order=12*q,centres=j,angular=k,sort=seq,bits=bits,
              sizes=[len(u) for u,z in cats],work=work)
    print(args,start,flush=True)
    if start==end:return False
    if not all(args["sizes"]):
        save(dict(**args,status="PARTIAL",start=start,end=end,pairs=0))
        return False
    goal=np.array([-k,-(3*d//2),d]+[3*q]*(1+3*d//2),dtype=np.int32)
    with subprocess.Popen([exe,str(bits),str(start),str(end),"512"],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for i,(u,z) in enumerate(cats):
            y=z+goal if not i else z
            zpacked=packed(u,np.column_stack((y,y[:,0])),0)
            proc.stdin.write(len(u).to_bytes(4,"little"))
            proc.stdin.write(zpacked.tobytes())
        proc.stdin.close()
        while True:
            r=proc.stdout.readline().decode('ascii').split()
            if not r or r[0]!="chunk":break
            nxt=int(r[1])
            save(dict(**args,status="PARTIAL",start=start,end=nxt,pairs=int(r[2])))
            start=nxt
            if time()>=stop:
                proc.terminate()
                return True
        assert proc.wait()==0 and r
    if r[0]=="found":
        masks=list(map(int,r[1:]))
        from search_paley_two_rank4 import primitive_root
        g=primitive_root(q)
        e={pow(g,i,q):i%d+1 for i in range(q-1)}
        e[0]=0
        w=np.array([[1-2*((m>>((i%3)*(d+1)+e[i%q]))&1) for i in range(3*q)] for m in masks],dtype=np.int8)
        hist=Counter(int((w*np.roll(w,t,axis=1)).sum()) for t in range(1,3*q))
        assert all(x%512==0 for x in hist)
        save(dict(**args,status="FOUND",start=start,end=end,masks=masks,generator=g,paf=sorted(hist.items())))
        print("found",q,masks,hist,flush=True)
        return True
    assert r[0]=="empty"
    save(dict(**args,status="PARTIAL",start=start,end=end,pairs=int(r[1])))
    return False


def run(q,d,exe,stop):
    h=(q-1)//d
    path=Path(f"results/three_core_{12*q}_i{d}_20261218.jsonl")
    existing=[json.loads(s) for s in path.read_bytes().splitlines()] if path.exists() else []
    if any(x["status"]=="FOUND" for x in existing):return
    def save(row):
        with path.open("a",encoding="utf-8",newline="\n") as f:f.write(json.dumps(row,separators=(",",":"))+"\n")
    cat=catalogue(q,d)
    print("catalogue",q,len(cat[0]),flush=True)
    for j in range(5):
        for k in range(4*d+1):
            if (j-1+h*(k-d))%128:continue
            start=0
            for r in existing:
                if r["centres"]!=j or r["angular"]!=k:continue
                assert r["start"]==start and r["q"]==q and r["index"]==d
                start=r["end"]
            if time()>=stop or solve(q,d,j,k,*cat,exe,save,start,stop):return


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("q",nargs="+",type=int)
    ap.add_argument("--d",type=int,default=6)
    ap.add_argument("--exe",required=True)
    ap.add_argument("--stop",type=int,default=2**40)
    args=ap.parse_args()
    for q in args.q:
        if time()>=args.stop:break
        run(q,args.d,args.exe,args.stop)
