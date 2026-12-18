"""C3 simultaneous permutation on the last three words and Walsh coordinates.
Search the projected principal PAF of [a,c,c,c] up to rotation of 14 classes.
"""
from functools import cache
from itertools import product,combinations
from pathlib import Path
import numpy as np
from six_lifts import matrices
from walsh_13236 import q,d,h

ROOT=Path("results")
OUT=ROOT/"walsh_c3_13236_principal_20261218.npz"
M=matrices(q,d)[1:8].copy()
rad=np.uint64(1)<<(np.arange(7,dtype=np.uint64)*8)


def calc(w):
    x=w.astype(np.int32)
    return np.column_stack([((x@v)*x).sum(1,dtype=np.int32) for v in M])


def signed_positions(x,k):
    p=np.zeros((len(x),k),int)
    p[:,:]=np.flatnonzero(x.ravel()).reshape(-1,k)%14
    return p


def arrays(m,principal,batch=30000):
    """Generate sum-zero angular vectors of fixed norm, in bounded blocks."""
    for t in ([m] if principal else range(m//4+1)):
        ones=14-m if principal else m-4*t
        if ones+t>14:continue
        index=np.array(list(combinations(range(14),t)),int)
        J=np.ones((len(index),14),bool)
        J[np.arange(len(index))[:,None],index]=False
        others=np.nonzero(J)[1].reshape(len(index),14-t)
        for u in range(t+1):
            a=ones//2+t-2*u
            if not 0<=a<=ones:continue
            A=np.array(list(combinations(range(t),u)),int)
            f=np.full((len(A),t),-2,np.int8)
            f[np.arange(len(A))[:,None],A]=2
            B=np.array(list(combinations(range(14-t),ones)),int)
            C=np.array(list(combinations(range(ones),a)),int)
            s=np.full((len(C),ones),-1,np.int8)
            s[np.arange(len(C))[:,None],C]=1
            n=len(index)*len(A)*len(B)*len(C)
            for k in range(0,n,batch):
                ids=np.arange(k,min(n,k+batch))
                i,j,b,c=np.unravel_index(ids,(len(index),len(A),len(B),len(C)))
                x=np.zeros((len(i),14),np.int8)
                z=np.arange(len(i))[:,None]
                x[z,index[i]]=f[j]
                x[z,others[i[:,None],B[b]]]=s[c]
                if principal:
                    # The maximum cyclic rotation must start at a maximal letter.
                    x=x[x[:,0]==x.max(1)]
                    key=x@(5**np.arange(13,-1,-1))
                    for k1 in range(1,14):
                        y=key>=np.roll(x,k1,axis=1)@(5**np.arange(13,-1,-1))
                        x,key=x[y],key[y]
                        if not len(x):break
                else:
                    x=x[x[np.arange(len(x)),np.argmax(x!=0,axis=1)]>=0]
                if len(x):
                    assert (x.sum(1)==0).all()
                    yield np.column_stack((np.full(len(x),int(principal),np.int8),x))


def build():
    hits=[]
    stats=[]
    for m in range(14,-1,-2):
        a=np.vstack(list(arrays(m,True)))
        A=np.concatenate([calc(a[i:i+30000]) for i in range(0,len(a),30000)])
        # P_a + 3 P_c = -4 mod 128.
        t=((-4-A)%128).astype(np.uint64)@rad
        ix=t.argsort()
        t=t[ix]
        num=0
        start=len(hits)
        for c in arrays(14-m,False):
            C=calc(c)
            num+=len(c)
            other=((3*C)%128).astype(np.uint64)@rad
            j=t.searchsorted(other)
            for k in np.flatnonzero(t[j%len(t)]==other):
                for z in ix[j[k]:t.searchsorted(other[k],side='right')]:
                    R=A[z]+3*C[k]+4
                    assert (R%128==0).all()
                    hits.append([*a[z],*c[k],*(R//128)])
        stats.append([m,len(a),num,len(hits)-start])
        print(*stats[-1],flush=True)
    np.savez_compressed(OUT,stats=stats,hits=np.array(hits,int).reshape(-1,37))


if __name__=="__main__":build()
