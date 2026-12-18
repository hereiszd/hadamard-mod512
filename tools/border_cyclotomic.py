"""Two-layer cyclic four-word test on C2 x F_q, exact subgroup restriction."""
from functools import cache
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import argparse
import json
import subprocess
import math
import numpy as np

from cyclotomic_four import packed
from search_2876 import coset_labels, words_for
from search_paley_two_rank4 import primitive_root


def profiles(q,d):
    h=(q-1)//d
    assert d%2==0 and d<=14 and h*d==q-1 and h%2
    assert q>2 and not any(q%j==0 for j in range(2,math.isqrt(q)+1))
    kinds=[]
    for target in (2,0):
        # First origin positive if the centres differ. Signs may be normalized
        # for total zero. The two layers can be exchanged without affecting PAF.
        opts=[]
        for i in range(3):
            for m in range(2*d+1):
                if (2*q-2*(i+m*h)-target)%512:continue
                opts.append((i,m))
        kinds.append(opts)
    assert kinds[1]==[(1,d)] and all(i in (0,2) and m%2==0 for i,m in kinds[0])
    result=[]
    for i,m in kinds[0]:
        # x counts nonzero weight in layer 0. Normalize x <= m-x for word 1.
        s=q-i-m*h
        for x in range(max(m-d,0),m//2+1):
            for y in combinations_with_replacement(range(d+1),3):
                delta=[h*(m-2*x)]+[1+h*(d-2*t) for t in y]
                sq=sum(v*v for v in delta)
                # The sum of R(0,t)+4 over t != 0 is a multiple of 512*d_orbit.
                aa=2*(s*s+sq)-8*q+4*(q-1)
                if aa%(1024*h):continue
                # The (1,0) lag is determined by pointwise layer differences.
                low=abs(m-2*x)+sum(abs(d-2*t) for t in y)
                high=min(m,2*d-m)+sum(2*min(t,d-t) for t in y)
                if not any((3+z*h-(2*q+1))%128==0 for z in range(low,high+1,2)):
                    continue
                units=aa//(1024*h)
                result.append((units%(d//2)!=0,units,(i,m,x,*y)))
    return sorted(result)


@cache
def action(q,d):
    c=coset_labels(q,primitive_root(q),d).astype(np.int32)
    lab=c[None,:]+(d+1)*np.arange(2,dtype=np.int32)[:,None]
    width=2*d+2
    lags = [(1,0)]+[(a,int(np.flatnonzero(c==j)[0])) for a in range(2) for j in range(1,1+d//2)]
    forms=[]
    for shift in lags:
        m=width*lab+np.roll(lab,shift,axis=(0,1))
        forms.append(np.bincount(m.ravel(),minlength=width**2).reshape(width,width))
    return lab, np.array(forms,dtype=np.int32)


def catalogue(q,d,i,m,x):
    lab,T=action(q,d)
    allm=np.arange(1<<d,dtype=np.int32)
    weight=np.bitwise_count(allm)
    low=allm[weight==x]
    high=allm[weight==m-x]
    assert len(low)*len(high)<=15000000
    first=(low[:,None]<<1)+int(i==2)
    second=((high[None,:]<<1)+int(i>0))<<(d+1)
    val=(first+second).ravel()
    # Invert each word independently. If i=1 and m=d, exchange and negate.
    def rotate(a,k):
        u=(a>>1)&((1<<d)-1)
        return (a&1)+2*(((u<<k)&((1<<d)-1))|(u>>(d-k)))
    def mul(a,k):
        return rotate(a,k)+(rotate(a>>(d+1),k)<<(d+1))
    other=mul(val,d//2)
    keep=val<=other
    if i==1 or x==m-x:
        def swap(a):
            b=(a>>(d+1))+((a&((1<<(d+1))-1))<<(d+1))
            return b^((1<<(2*d+2))-1) if i==1 else b
        keep &= (val<=swap(val)) & (val<=swap(other))
    v=val[keep]
    fixed=np.ones(len(v),dtype=bool)
    for k in range(1,d):
        z=mul(v,k)
        fixed &= v<=z
        if i==1 or x==m-x:fixed &= v<=swap(z)
    scores=[]
    for j in range(0,len(v),20000):
        a=(v[j:j+20000,None]>>np.arange(2*d+2,dtype=np.int32))&1
        scores.append(np.column_stack([((a@f)*a).sum(1,dtype=np.int32)-i-m*((q-1)//d) for f in T]))
    return v,np.vstack(scores),fixed


def necklaces(q,d,i,m,x,max_fixed=0,seed=0):
    """Canonicalize simultaneous rotation before evaluating the quadratic forms."""
    lab,T=action(q,d)
    allm=np.arange(1<<d,dtype=np.int32)
    weights=np.bitwise_count(allm)
    low=allm[weights==x]
    high=allm[weights==m-x]
    exchange=(i==1 and m==d) or (i!=1 and x==m-x)
    flip=(1<<d)-1 if i==1 else 0
    rot=[((allm<<k)&((1<<d)-1)) | (allm>>(d-k)) for k in range(d)]
    def join(a,b):
        return (a<<1)+int(i==2)+(((b<<1)+int(i>0))<<(d+1))
    # Order by the high mask first; only its minimal rotations need be tried.
    candidates=high[np.minimum.reduce([r[high] for r in rot])==high]
    a=np.tile(low,len(candidates))
    b=np.repeat(candidates,len(low))
    keep=np.ones(len(a),dtype=bool)
    for k in range(d):
        u,v=rot[k][a],rot[k][b]
        keep &= (v>b)|((v==b)&(u>=a))
        if exchange:
            u,v=v^flip,u^flip
            keep &= (v>b)|((v==b)&(u>=a))
    a,b=a[keep],b[keep]
    total=len(a)
    if max_fixed and max_fixed<total:
        rng=np.random.default_rng([seed,i,m,x])
        idx=rng.choice(total,max_fixed,replace=False)
        a,b=a[idx],b[idx]
    v=join(a,b)
    scores=[]
    for j in range(0,len(v),20000):
        u=(v[j:j+20000,None]>>np.arange(2*d+2,dtype=np.int32))&1
        scores.append(np.column_stack([((u@f)*u).sum(1,dtype=np.int32)-i-m*((q-1)//d) for f in T]))
    return a,b,np.vstack(scores),total


def rotated(d,i,a,b,v,k):
    def shift(x):
        return ((x<<k)&((1<<d)-1))|(x>>(d-k))
    masks=(shift(a)<<1)+int(i==2)+(((shift(b)<<1)+int(i>0))<<(d+1))
    w=np.empty_like(v)
    w[:,0]=v[:,0]
    w[:,1:]=np.roll(v[:,1:].reshape(-1,2,d//2),k,axis=2).reshape(-1,d)
    return masks,w


def match(q,d,t,exe,cat):
    i,m,x,*y=t
    cats=[cat(i,m,x)]+[cat(1,d,a) for a in y]
    def cost(perm):
        a,b,c,e=perm
        n=[len(k[0]) for k in cats]
        return n[a]*n[b]+n[c]*int(cats[e][2].sum())
    perm=min(permutations(range(4)),key=cost)
    work=cost(perm)
    bits=max(0,min(14,math.ceil(math.log2(work/1500000))))
    row=dict(profile=t,work=work,bits=bits,permutation=perm,
             counts=[[len(v),int(f.sum())] for v,s,f in cats])
    with subprocess.Popen([exe,str(bits),"0",str(1<<bits)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for j,k in enumerate(perm):
            v,u,f=cats[k]
            if j==3:v,u=v[f],u[f]
            # Keep every lag, the packer always omits the final column.
            a=packed(v,np.column_stack((u,u[:,0])),2*q+1 if not j else 0)
            proc.stdin.write(len(a).to_bytes(4,"little"))
            proc.stdin.write(memoryview(a).cast("B"))
        proc.stdin.close()
        result=proc.stdout.read().decode("ascii").split()
        assert proc.wait()==0 and result
    if result[0]=="found":
        masks=[0]*4
        for j,k in enumerate(perm):masks[k]=int(result[j+1])
        lab,_=action(q,d)
        w=words_for(masks,lab.ravel()).reshape(4,2,q)
        assert (w.sum((1,2))%512).tolist()==[2,0,0,0]
        paf=[int((w*np.roll(w,(a,b),axis=(1,2))).sum()) for a in range(2) for b in range(q) if a or b]
        assert all((s+4)%512==0 for s in paf)
        row.update(status="FOUND",masks=masks,paf=sorted(set(paf)))
    else:
        assert result[0]=="empty"
        row.update(status="EXCLUDED",pairs=int(result[1]))
    return row


def run(q,d,exe,path):
    assert d<=12
    cats=cache(lambda i,m,x:catalogue(q,d,i,m,x))
    seen=[json.loads(line) for line in path.read_bytes().splitlines()] if path.exists() else []
    order=8*q+4
    todo=profiles(q,d)
    print(order,len(todo),flush=True)
    for j,(_,units,t) in enumerate(todo):
        if j<len(seen):
            r=seen[j]
            assert r["profile"]==list(t) and r["q"]==q and r["index"]==d
        else:
            r=match(q,d,t,exe,cats)
            r.update(order=order,index=d,q=q,units=units)
            with path.open('a',encoding='utf-8',newline='\n') as f:
                f.write(json.dumps(r,separators=(',',':'))+'\n')
            print(j,t,r["status"],r["work"],r.get("masks"),flush=True)
        if r["status"]=="FOUND":break


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("q",type=int)
    ap.add_argument("d",type=int)
    ap.add_argument("--exe",required=True)
    ap.add_argument("--path",type=Path,required=True)
    run(**vars(ap.parse_args()))
