"""C12 x F223, index 2. Seek two prescribed sets of lag components.
A and V are the Legendre coefficient and constant on nonzero elements.
Central signs are lifted with an independent, reversible cross-correlation sign.
The floating PSD filters are search heuristics. Only exact direct replays certify hits.
"""
import numpy as np
from functools import cache
from itertools import product, permutations
group=np.arange(12)
T=np.exp(2j*np.pi*np.outer(group,np.arange(7))/12)
sg=np.array(list(product((-1,1),repeat=12)),dtype=np.int16)
def prof(pair):
 k=np.arange(1,7)
 p=np.array([48]+[-4]*11)
 v=np.zeros(12,int);v[0]=28
 a=np.zeros(12,int);a[0]=20
 d=np.array([-28]+[-4]*11)
 for j in pair:
  v[j]=v[-j]=-7;a[j]=a[-j]=7;d[j]=d[-j]=14
 return np.array([p,v,a,d])
def paf(w):
 return np.stack([(w*np.roll(w,i,axis=1)).sum(1) for i in range(7)],axis=1)
@cache
def cat(pair,asum,va,aa):
 # v_alt positive, A positive. only even shifts and reversal.
 f=prof(pair)
 def filt(s,x):return sg[(sg.sum(1)==s)&(sg[:,::2].sum(1)*2==s+x)]
 x=filt(asum,va+aa);y=filt(-asum,va-aa)
 v=((x[:,None,:]+y[None,:,:])//2).reshape(-1,12)
 a=((x[:,None,:]-y[None,:,:])//2).reshape(-1,12)
 ok=np.ones(len(v),bool)
 for w,t in zip([v,a],f[1:3]):ok&=(np.abs(w@T)**2<=(t@T).real+0.0001).all(1)
 v=v[ok];a=a[ok]
 code=(2+v*2+a)@(5**group)
 ok=np.ones(len(v),bool)
 for i in range(0,12,2):
  for j in (1,-1):
   k=(i+j*group)%12
   ok&=code<=((2+v[:,k]*2+a[:,k])@(5**group))
 v=v[ok];a=a[ok]
 z=np.hstack((paf(v),paf(a)))
 return v,a,z
def cases(pair):
 for i,j,k in product((0,1,2),(2,-2),(4,-4)):
  c=[(2,4,j),(2,2,k),(2,2,0),(2,2,0)]
  c[i]=(6,*c[i][1:])
  yield tuple(c)
def match(pair,c):
 cats=[cat(pair,*t)[2] for t in c]
 tgt=prof(pair)[1:3,:7].ravel()
 coef=np.random.default_rng(43).integers(-(2**54),2**54,14,dtype=np.int64)
 ab,cd=[(u@coef)[:,None]+(v@coef) for u,v in (cats[:2],cats[2:])]
 if c[2]==c[3]:
  # Other triangles interchangeable
  cd[np.tril_indices(len(cd),-1)]=2**62
 ab=ab.ravel()
 cd=tgt@coef-cd.ravel()
 order=ab.argsort()
 x=ab[order]
 lo=x.searchsorted(cd)
 hi=x.searchsorted(cd,side="right")
 for i in np.flatnonzero(hi>lo):
  for r in range(lo[i],hi[i]):
   idx=divmod(order[r],len(cats[1]))+divmod(i,len(cats[3]))
   if np.array_equal(sum(t[j] for t,j in zip(cats,idx)),tgt):
    yield idx
@cache
def signs(x):
 return sg[((np.abs(sg.sum(1))==2) if x==2 else sg.sum(1)==0)&(sg[:,::2].sum(1)*2-sg.sum(1)==x)]
def partial(pair,c,idx,x):
 s=signs(x)
 v,a,_=cat(pair,*c)
 v=v[idx];a=a[idx]
 H=prof(pair)@T
 pv=abs(v@T)**2
 d=((s@T).conjugate()*(v@T)).real
 ps=abs(s@T)**2
 ps_rem=H[0].real-ps
 pv_rem=H[1].real-pv
 mask=(((d-H[3].real/2)**2<=ps_rem*pv_rem+.0001)&(ps_rem>=-.0001)).all(1)
 return s[mask]
def groups(c):
 assert c[0][1]==4
 for k in [1,2,3]:
  for j in [1,2,3]:
   if k!=j:
    yield tuple(2 if i==k else 4 if i==j else -4 for i in range(4))
from collections import Counter
from search_paley_two_rank4 import primitive_root
import json, struct, subprocess, argparse
from pathlib import Path
from time import monotonic

rng=np.random.default_rng(2026121812)
coef=rng.integers(0,2**64,14,dtype=np.uint64)
beta=rng.integers(0,2**64,5,dtype=np.uint64)

@cache
def expanded(pair,c,idx,x):
    s=partial(pair,c,idx,x)
    v,a,_=cat(pair,*c)
    v=v[idx]
    a=a[idx]
    d=np.stack([s@(np.roll(v,i)+np.roll(v,-i)) for i in range(7)],axis=1)
    b=np.stack([(s-v)@(np.roll(a,i)-np.roll(a,-i)) for i in range(1,6)],axis=1)
    h=np.column_stack((paf(s),d)).astype(np.uint64)@coef
    table=np.column_stack((h,b.astype(np.uint64)@beta)).astype('<u8',copy=False)
    return s,v,a,b,struct.pack('<i',len(s))+table.tobytes()

def check(pair,rows,ids):
    q=223
    g=primitive_root(q)
    ell={pow(g,k,q):1+k%2 for k in range(q-1)}
    ell[0]=0
    for mult in product((1,-1),repeat=3):
        signs=(1,*mult)
        if any(sum(row[3][i]*t for row,i,t in zip(rows,ids,signs))):continue
        words=[]
        for row,i,t in zip(rows,ids,signs):
            s=row[0][i]
            v=row[1]
            a=t*row[2]
            u=np.column_stack((s,v+a,v-a))
            if s.sum()<0:u=-u
            assert (abs(u)==1).all()
            words.append(u)
        words.sort(key=lambda a:-a[:,0].sum())
        w=np.array([[y[t%12,ell[t%q]] for t in range(12*q)] for y in words],np.int8)
        assert w.sum(1).tolist()==[2,0,0,0]
        counts=Counter(int((w*np.roll(w,i,axis=1)).sum()) for i in range(1,12*q))
        if any((k+4)%512 for k in counts):continue
        masks=[sum(1<<i for i,x in enumerate(u.ravel()) if x<0) for u in words]
        return dict(order=10708,layers=12,q=q,index=2,generator=g,masks=masks,paf=sorted(counts),paf_counts=sorted(counts.items()),status="FOUND")

def find(path,exe):
    previous=list(map(json.loads,path.read_bytes().splitlines())) if path.exists() else []
    if any(x['status']=='FOUND' for x in previous):return
    done={(tuple(x['pair']),x['special'],x['start']) for x in previous}
    start=monotonic()
    with subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        def run():
            for pair in ((1,4),(1,2)):
                target=prof(pair)[[0,3],:7].ravel().astype(np.uint64)@coef
                for c in cases(pair):
                    if c[0][2]<0 or c[1][2]<0:continue
                    special=next(i for i,x in enumerate(c) if x[0]==6)
                    matches=list(match(pair,c))
                    print(pair,c,len(matches),flush=True)
                    for k in range(0,len(matches),1500):
                        if (pair,special,k) in done:continue
                        part=matches[k:k+1500]
                        choices={}
                        jobs=[]
                        for idx in part:
                            for signs in groups(c):
                                keys=[(pair,t,i,a) for t,i,a in zip(c,idx,signs)]
                                jobs.append(tuple(choices.setdefault(key,len(choices)) for key in keys))
                        cats=[expanded(*t) for t in choices]
                        f=proc.stdin
                        f.write(struct.pack('<iQ',len(cats),int(target)))
                        for catrow in cats:f.write(catrow[-1])
                        f.write(struct.pack('<i',len(jobs)))
                        f.write(np.array(jobs,dtype='<i4').tobytes())
                        f.flush()
                        item=dict(order=10708,pair=pair,special=special,start=k,tables=len(part),jobs=len(jobs),
                                  status='NO_HIT',index=2,layers=12,q=223)
                        while True:
                            s=proc.stdout.readline().split()
                            if not s:raise RuntimeError("missing reply")
                            if s[0]==b'end':
                                item.update(pairs=int(s[1]),first_hits=int(s[2]))
                                break
                            assert s[0]==b'hit'
                            rows=[cats[i] for i in jobs[int(s[1])]]
                            solution=check(pair,rows,tuple(map(int,s[2:])))
                            if solution:item.update(solution)
                        print(item,round(monotonic()-start,2),flush=True)
                        with path.open("a",encoding="utf-8",newline="\n") as out:
                            out.write(json.dumps(item,separators=(',',':'))+"\n")
                        if item['status']=='FOUND':return
                expanded.cache_clear()
                cat.cache_clear()
        try:run()
        finally:
            proc.stdin.write(struct.pack("<i",-1))
            proc.stdin.close()
        assert not proc.wait()

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--exe",required=True)
    ap.add_argument("--path",type=Path,default=Path("results/twelve_10708_i2_20261218.jsonl"))
    find(**vars(ap.parse_args()))
