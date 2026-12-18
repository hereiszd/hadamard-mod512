"""Lift 7916 quadratic-field projection pairs, retaining orbit multiplicities."""
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import json
import numpy as np
from wide_mixed import S,tables,proj_options,variants,coordinates,pack,projected_goal,field,ROOT


@lru_cache(maxsize=24)
def catalog(p,q,i,a):
    x=variants(proj_options(p,q,i,a))
    m=field(q)[1].astype(np.int32)
    r=np.column_stack([((x@m[j])*np.roll(x,-k,axis=1)).sum((1,2),dtype=np.int64)
                       for k,j in coordinates(q)])
    z=pack(r-6*q*p*p)
    # Store inverse maps for all the words in each distinct key.
    u,rev,cnt=np.unique(z,return_inverse=True,return_counts=True)
    idx=np.argsort(rev)
    stop=np.cumsum(cnt)
    xx=x[idx]
    return u,cnt,stop,xx


def recover(cat,j):
    _,cnt,stop,x=cat
    return x[stop[j]-cnt[j]:stop[j]]


def join(p,q,offsets):
    goal,mask=projected_goal(p,q)
    sets=[catalog(p,q,i,a) for i,a in enumerate(offsets)]
    v=[c[0] for c in sets]
    i,j,k,l=sorted(range(4),key=lambda a:len(v[a]))
    if len(v[i])*len(v[l])>len(v[j])*len(v[k]):
        i,j,k,l=j,i,l,k
    scores=((v[i][:,None]+v[l])&mask).ravel()
    idx=np.argsort(scores)
    scores=scores[idx]
    hits=[]
    for start in range(0,len(v[j]),96):
        x=(goal-((v[j][start:start+96,None]+v[k])&mask))&mask
        r=x.ravel()
        b=scores.searchsorted(r)
        h=np.flatnonzero(scores[b%len(scores)]==r)
        if not len(h):continue
        lo=b[h]
        diff=scores.searchsorted(r[h],side='right')-lo
        y=idx[np.arange(sum(diff))+np.repeat(lo-np.cumsum(diff)+diff,diff)]
        z=np.repeat(h,diff)
        w=np.empty((len(y),4),np.int32)
        w[:,i],w[:,l]=divmod(y,len(v[l]))
        w[:,j],w[:,k]=divmod(z,len(v[k]))
        w[:,j]+=start
        hits.append(w)
    return sets,np.vstack(hits) if hits else np.empty((0,4),np.int32)


def prepare(offsets,p,q):
    f=ROOT/("wide_six_7916_proj_%d_"%q+"_".join(map(str,offsets))+".npz")
    if f.exists():
        hits=np.load(f)["hits"]
        sets=[catalog(p,q,i,a) for i,a in enumerate(offsets)]
    else:
        sets,hits=join(p,q,offsets)
        np.savez_compressed(f,hits=hits)
    pop=np.array([s[1][hits[:,i]] for i,s in enumerate(sets)])
    print(offsets,q,len(hits),np.prod(pop,axis=0).sum(),[len(np.unique(j)) for j in hits.T],
          [int(s[1][np.unique(j)].sum()) for s,j in zip(sets,hits.T)],flush=True)
    return sets,hits


def cases():
    return [tuple(v) for v,k in json.loads((ROOT/"wide_six_7916_mixed_20261218.json").read_bytes())["then_onto_p"]]


def margins(offsets):
    a,s=prepare(offsets,47,7)
    b,t=prepare(offsets,7,47)
    def support(c):
        # In each position the projected value at class 1 determines
        # both remaining values once the layer sum has been fixed.
        f=(np.abs(c[3][:,:,1])>1).astype(np.int64)@(1<<np.arange(6))
        return np.bitwise_or.reduceat(np.uint64(1)<<f.astype(np.uint64),c[2]-c[1])
    def compat(x,y):
        # For any permitted left mask, a right mask must avoid its support.
        ok=0
        for i in range(64):
            if (1<<i)&x:
                ok|=sum(1<<j for j in range(64) if i&j==0)
        return np.bitwise_and(y,np.uint64(ok))!=0
    sa,sb=list(map(support,a)),list(map(support,b))
    X,z,M,C=tables(7,47)
    for i,r in enumerate(offsets):
        if abs(r)==138:continue
        for val in S[i]+r:
            u=X[z==val].reshape(-1,3,3)
            assert not ((np.abs((u@[1,23,23])[:,1])>1)&(np.abs(([1,3,3]@u)[:,1])>1)).any()
    matches=[]
    for j,k in enumerate(s):
        ok=np.ones(len(t),bool)
        for i,r in enumerate(offsets):
            if abs(r)==138:continue
            ok&=compat(int(sa[i][k[i]]),sb[i][t[:,i]])
        for l in np.flatnonzero(ok):matches.append((j,int(l)))
    print("pairs",len(matches),flush=True)
    return a,b,s,t,matches


def proof():
    r=json.loads((ROOT/"wide_six_7916_mixed_20261218.json").read_bytes())
    d=json.loads(Path(r["lag_zero"]).read_bytes())
    assert r["indices"]==[2,2] and r["group"]==[6,7,47]
    assert d["centres"]==S.tolist() and len(d["survivors"])==293
    assert all(isinstance(t,int) for _,t in r["then_onto_p"])
    capped=[v for v,t in r["project_onto_q"] if isinstance(t,str)]
    assert capped==[[142,-6,6,0]]
    # This projection was too large in the first pass onto 47. The
    # opposite projection eliminates it without any pair budget.
    for v in capped:
        sets,hits=prepare(tuple(v),47,7)
        assert not len(hits)
    cases_checked=[]
    for o in cases():
        a,b,s,t,joint=margins(o)
        def freq(arr,h):
            return int(np.prod([cat[1][h[:,i]] for i,cat in enumerate(arr)],axis=0).sum())
        assert not joint
        cases_checked.append(dict(offsets=o,onto7_keys=len(s),onto47_keys=len(t),
                                  onto7_words=freq(a,s),onto47_words=freq(b,t),joint=len(joint)))
    return dict(order=7916,frame=1388,group=[6,7,47],indices=[2,2],centres=S.tolist(),
                restriction="layer sums S[i,t]+c[i] exactly, quadratic classes and zero on both fields",
                reduced_offsets=d["reduced_offsets"],lag_zero=len(d["survivors"]),
                onto47_success_or_deferred=len(r["project_onto_q"]),deferred_rejected_onto7=capped,
                both_projections=cases_checked,status="EXCLUDED_IN_FAMILY")


if __name__=="__main__":
    import sys
    if not __debug__:raise RuntimeError("run without -O")
    path=ROOT/"wide_six_7916_margins_20261218.json"
    out=json.dumps(proof(),indent=2)+"\n"
    if "--write" in sys.argv:path.write_text(out,encoding="utf-8",newline="\n")
    else:assert out.encode()==path.read_bytes()
