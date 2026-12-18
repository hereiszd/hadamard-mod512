"""Quaternion word frames for a symmetric 10-coset table.
Use a reflection about the midpoint with a signed quaternion action.
"""
import numpy as np
from itertools import product
from functools import cache
from pathlib import Path
import json
from core_5276_width36 import U,row,solve,idx
K=np.array([[1,2,3,4],[-2,1,4,-3],[-3,-4,1,2],[-4,3,-2,1]])
def act(x,r):
    return x[...,abs(r)-1,:]*np.sign(r).astype(x.dtype)[...,None]

KG=FG=0
def g(x,flip=None):
    if flip is None:flip=FG
    return act(np.stack([x[...,i,(3*idx+5*(flip^(i in (1,2))))%10] for i in range(4)],axis=-2),K[1])
def k(x):
    return act(x,K[3])[...,(idx+5*KG)%10]
def sig(x):
    return -x[...,(5-idx)%10]
def prod(x,y):
    return (x*y).sum(axis=(-1,-2),dtype=np.int16)
def codes(x):
    return (x.reshape(-1,40)<0)@(1<<np.arange(40))
def flat(x):return x.reshape(-1,40).astype(np.int16)
def G(z):
    a,b,c,d=z
    i=idx[None,:]-idx[:,None]
    A=a[i];B=b[(-idx[:,None]-idx[None,:])%10]
    C=c[(-idx[:,None]-idx[None,:])%10]
    D=d[(-idx[:,None]-idx[None,:])%10]
    assert (z==z[...,(-idx)%10]).all()
    return np.block([[A,-B,-C,-D],[B,A,-D,C],[C,D,A,-B],[D,-C,B,A]])
def sample(pair=1,sz=35000):
    a=np.array([x for x in product([1,-1],repeat=10) if sum(x)==0],np.int8)
    f=(a[:,:5]==a[:,5:])@(2**np.arange(5))
    b=a[np.column_stack(np.nonzero(f[:,None]==f))]
    order=np.argsort([0,pair]+[i for i in (1,2,3) if i!=pair])
    x1=b[b[:,0,0]==1]
    x2=b
    sums=prod(x2,sig(x2))
    for value in np.unique(sums):
        p=x1[(prod(x1,sig(x1))== -value)|((prod(x1,sig(x1))+value)==40)]
        q=x2[sums==value]
        for start in range(0,len(p)*len(q),sz):
            i,j=divmod(np.arange(start,min(len(p)*len(q),start+sz)),len(q))
            x=np.concatenate([p[i],q[j]],axis=1)[:,order]

            yield x

def centered(z):
    return np.stack([np.roll(r,-next(j for j in range(5) if (r==r[(2*j-idx)%10]).all())) for r in z])
def orb(x,flag=False):
    u=[x,g(x)]
    if not flag:u.extend([sig(t) for t in u])
    return np.stack(u+[k(t) for t in u])
def enums(p):
    a=[];b=[]
    for y in sample(p):
        y=y[(y[:,0,0]==1)&(y[:,3,5*KG]==1)]
        M=g(y)
        A,B=abs(prod(y,M)),abs(prod(y,k(M)))
        z=y[((A==0)|(A==40))&((B==0)|(B==40))]
        s=prod(z,sig(z))==40
        for f,out in [(True,a),(False,b)]:
            x=z[s==f]
            best=codes(x)
            for t in orb(x,f)[1:]:
                best=np.minimum(best,np.where(t[:,0,0]==t[:,3,5*KG],codes(t*t[:,:1,:1]),2**41))
            out.append(x[codes(x)==best])
    return np.concatenate(a),np.concatenate(b)

def orbs(x,flag,fg):
    u=[x,g(x,fg)]
    if not flag:u.extend([sig(t) for t in u])
    return np.stack(u+[k(t) for t in u])
def info(p,fg):
    global FG
    FG=fg
    a,b=enums(p)
    assert ((abs(prod(a,g(a)))==40)|(abs(prod(a,k(g(a))))==40)).all()
    A=flat(a)
    C=flat(np.stack((a,k(a))))
    B=flat(b)
    ok=((B@C.T)==0).reshape(len(B),2,len(a)).all(1)
    pairs=np.triu((A@C.T==0).reshape(len(a),2,len(a)).all(1))
    f=ok.T.astype(np.int16).copy(order="C")
    ns=f@f.T
    s=np.column_stack(np.nonzero(pairs&(ns>=4)))
    print(len(a),len(b),ok.sum(),pairs.sum(),len(s),ns[pairs].max(),flush=True)
    return a,b,ok,fg,s
def check(X,Y,M):
    a,b,ok,p,S=X
    c,h,ok2,q,T=Y
    A=flat(a);C=flat(c)
    b1=flat(b)@M
    h1=flat(h)@M.T
    kk=(abs(A@M@flat(np.stack((c,k(c)))).T)==40).reshape(len(a),2,len(c)).all(1)
    if not kk.any():return 0,None
    n=0
    for i in S:
        pair=kk[i].all(0)
        if pair.sum()<2:continue
        d=np.flatnonzero(ok[:,i].all(1))
        for j in T[pair[T].all(1)]:
            e=np.flatnonzero(ok2[:,j].all(1))
            u=d[(abs(b1[d]@flat(np.stack((c[j],k(c[j])))).T)==40).all(1)]
            e=e[(abs(h1[e]@flat(np.stack((a[i],k(a[i])))).T)==40).all(1)]
            if min(len(u),len(e))<4:continue
            n+=1
            dr=flat(orbs(b[u],False,p))
            er=flat(orbs(h[e],False,q))
            cl=(abs(b1[u]@er.T)==40).reshape(len(u),8,len(e)).all(1)
            if (cl.sum(0)>=4).sum()<4 or (cl.sum(1)>=4).sum()<4:continue
            dl=(flat(b[u])@dr.T==0).reshape(len(u),8,len(u)).all(1)
            el=(flat(h[e])@er.T==0).reshape(len(e),8,len(e)).all(1)
            def rec(x,y,h,u):
                if len(x)+len(y)==8:return x,y
                if len(h)<4-len(x) or len(u)<4-len(y):return
                if len(x)<len(y) or (len(x)==len(y) and len(h)<len(u)):
                    for z in h:
                        r=rec(x+[z],y,h[(h>z)&dl[z,h]],u[cl[z,u]])
                        if r:return r
                else:
                    for z in u:
                        r=rec(x,y+[z],h[cl[h,z]],u[(u>z)&el[z,u]])
                        if r:return r
            r=rec([],[],np.arange(len(u)),np.arange(len(e)))
            if r:
                x,y=r
                D=np.vstack((flat(np.stack((a[i],k(a[i])))),flat(orbs(b[u[x]],False,p))))
                E=np.vstack((flat(np.stack((c[j],k(c[j])))),flat(orbs(h[e[y]],False,q))))
                assert (D@D.T==40*np.eye(36)).all() and (E@E.T==40*np.eye(36)).all()
                assert (abs(D@M@E.T)==40).all()
                return n,(D,E)
    return n,None

def run():
    global KG
    base=centered(row(U[124]))
    stats=[]
    for KG,p in product(range(2),(1,2)):
        Q=[info(p,f) for f in range(2)]
        print('catalogues',KG,p,[(len(a),len(b),int(ok.sum())) for a,b,ok,_,_ in Q],flush=True)
        for t in [(3,1,2,0),(1,0,3,2),(2,0,3,1)]:
            j=t[t.index(0)^p]
            if j not in (1,2) or t.index(j)==0:continue
            turns=0;number=0
            for sh,alt,flip in product(range(2),product((1,-1),repeat=2),range(2)):
                z=base.copy()
                z[0]=np.roll(z[0],sh*5)
                z[2]*=alt[0]
                z[3]*=alt[1]
                M=G(z[list(t)]).astype(np.int16)
                fd,fe=flip,flip^(t[0]!=3)
                W=np.eye(40,dtype=int).reshape(40,4,10)
                err=flat(g(W,fd))@M@flat(g(W,fe)).T-M
                assert not err.reshape(40,4,10).var(2).any()
                n,ans=check(Q[fd],Q[fe],M)
                turns+=1;number+=n
                if ans:
                    D,E=ans
                    np.savez_compressed('results/g10_hit.npz',p=p,j=j,sh=sh,alt=alt,t=t,d=D,e=E)
                    print('HIT',p,sh,alt,t,j,flush=True)
                    return
            stats.append(dict(KG=KG,p=p,t=t,j=j,turns=turns,edges=number))
            print(stats[-1],flush=True)
    Path('results/frame_5276_twist_20261218.json').write_text(json.dumps(stats,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':run()
