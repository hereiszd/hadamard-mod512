"""Exact single-corner tests for the 6+17 splice at residue 188."""
import argparse
from itertools import product, combinations, permutations, combinations_with_replacement
from pathlib import Path

import numpy as np

from research_budget import Budget, add_budget_arguments
from resume_research_queue import load, save, reproduces

def gram(a):
    return 9*a@a.T-11*(a+a.T)-11*np.eye(6,dtype=int)

def matrix_reps(budget):
    # Simultaneous monomial conjugation fixes the first row, then
    # permute singles 1..5 to sort their first column entries.
    per=np.asarray(list(permutations(range(6))))
    pending=set()
    reps=[]
    five=np.array([u for u in product((-1,0,1),repeat=6)
                   if sum(i!=0 for i in u) in (3,5) and next(x for x in u if x)==1])
    tested=0
    for n in range(6):
        budget.check()
        choices=[[(0,1,1,1,1,1)]]
        for i in range(1,6):
            choices.append([tuple([(-1 if i<=n else 1),*w[:i-1],0,*w[i-1:]])
                            for w in product((-1,1),repeat=4)])
        pairs={}
        for i,j in combinations(range(6),2):
            for h,x in enumerate(choices[i]):
                for k,y in enumerate(choices[j]):
                    pairs[i,h,j,k]=9*sum(z*w for z,w in zip(x,y))-11*(x[j]+y[i])
        def visit(seq,prior):
            nonlocal tested
            i=len(seq)
            if i==6:
                a=np.asarray([choices[j][k] for j,k in enumerate(seq)])
                for t in [a,a.T]:
                    g=gram(t)
                    if np.max(abs(g))>34 or np.min(((five@g)*five).sum(axis=1))<34:return
                tested+=1
                key=a.tobytes()
                if key in pending:return
                reps.append(a)
                for t in (a,a.T):
                    orbit=t[per[:,:,None],per[:,None,:]]
                    signs=orbit[:,0,:].copy()
                    signs[:,0]=1
                    for b in orbit*signs[:,None,:]*signs[:,:,None]:
                        pending.add(b.tobytes())
                return
            for k in range(len(choices[i])):
                row=[pairs[j,p,i,k] for j,p in enumerate(seq)]
                if any(abs(x)>34 for x in row):continue
                if all(abs(row[h]+row[j])<=34+prior[j][h] and abs(row[h]-row[j])<=34-prior[j][h]
                       for h,j in combinations(range(i),2)):
                    visit(seq+[k],prior+[row])
        visit([0],[[]])
        print("singles",n,tested,len(reps),flush=True)
    return tested,reps
SIG=np.asarray(list(product((1,-1),repeat=6)),dtype=np.int32)
LEFT,RIGHT=np.array(list(combinations_with_replacement(range(32),2))).T
H2=np.asarray([[1,1],[1,-1]])
IX,JX=np.triu_indices(6,1)

def directed(a,u,v,axis):
    # Check mixed products of one added double row against six single rows.
    g=gram(a)
    gx=g-u[:,:,None]*u[:,None,:]-v[:,:,None]*v[:,None,:]
    z=9*SIG@a.T-11*SIG
    req=z[None,:,:]-11*(u+axis*v)[:,None,:]
    keep=(abs(req)<=32).all(axis=2)
    rows,cols=keep.nonzero()
    for i,j in zip(IX,JX):
        x=req[rows,cols,i]
        y=req[rows,cols,j]
        b=gx[rows,i,j]
        mask=(abs(x+y)<=32+b)&(abs(x-y)<=32-b)
        rows,cols=rows[mask],cols[mask]
    ok=np.zeros_like(keep)
    ok[rows,cols]=True
    return ok


def pair_types(a):
    u=SIG[LEFT];v=SIG[RIGHT]
    first=directed(a,u,v,1)
    second=directed(a,u,v,-1)
    key,i,j=(first[:,:,None]&second[:,None,:]).nonzero()
    use=(abs((SIG[i]*SIG[j]).sum(axis=1))<=2)
    key,i,j=key[use],i[use],j[use]
    size=len(key)
    if not size:return size,np.empty((0,4,6),np.int32)
    arr=np.stack((u[key],v[key],SIG[i],SIG[j]),axis=1)
    def screen(t,p):
        g=gram(t)
        c=p[:,:2,:]
        b=p[:,2:,:]
        x=g-c.transpose(0,2,1)@c
        z=9*b@t.T-11*(b+H2@c)
        k=9*(b[:,0]*b[:,1]).sum(axis=1)
        good=((abs(z)<=32).all(axis=(1,2))&(abs(x)<=32).all(axis=(1,2))
              &(abs(z[:,0]+z[:,1])<=32+k[:,None]).all(axis=1)
              &(abs(z[:,0]-z[:,1])<=32-k[:,None]).all(axis=1))
        for l,r in zip(IX,JX):
            y=x[:,l,r]
            good &= ((abs(z[:,:,l]+z[:,:,r])<=32+y[:,None]).all(axis=1)
                     &(abs(z[:,:,l]-z[:,:,r])<=32-y[:,None]).all(axis=1))
        return good
    sel=screen(a,arr)&screen(a.T,arr[:,[2,3,0,1]])
    return size,arr[sel]

def check(budget):
    budget.check(force=True)
    # Off-diagonal scalar products on the two kinds of columns.
    overlaps={}
    for name,m,n,r in (("single",4,34,2),("cross",5,32,3),("double",6,30,4),("within",6,32,0)):
        opts=[[x,y,c] for x in range(-m,m+1,2) for y in range(-n,n+1,2)
              for c in range(-r,r+1) if (187*x+93*y-c)%512==0]
        if any(y!=9*x-11*c for x,y,c in opts):
            raise ValueError("linear identity")
        overlaps[name]=opts
    tested,reps=matrix_reps(budget)
    sections=[]
    for a in reps:
        budget.check()
        n,p=pair_types(a)
        record={"A":a.tolist(),"first_filter":n,"pairs":p.tolist()}
        if len(p)>1:
            raise ValueError("requires an additional sum test")
        if len(p):
            c=p[0,:2,:]
            b=p[0,2:,:]
            errors=[int(abs(17*c.T@c-gram(a)).max()),int(abs(17*b.T@b-gram(a.T)).max())]
            if not all(errors):
                raise ValueError("possible aggregate")
            record["max_gram_errors"]=errors
        sections.append(record)
    return {"state":"complete","scope":"mixed splice coupling only",
            "residue":188,"modulus":512,"singles":6,"doubles":17,"first_order":4284,
            "overlaps":overlaps,"normalized_layouts":6*16**5,
            "retained_layouts":tested,"orbits":len(reps),"sections":sections,
            "nonempty_pair_catalogues":sum(bool(t["pairs"]) for t in sections),
            "rows":"EXCLUDED","columns":"EXCLUDED"}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output",type=Path)
    action.add_argument("--replay",type=Path)
    add_budget_arguments(parser)
    args=parser.parse_args()
    result=check(Budget(args))
    if args.output:
        save(args.output,result)
    elif not reproduces(result,args.replay):
        raise ValueError("corner enumeration differs")
