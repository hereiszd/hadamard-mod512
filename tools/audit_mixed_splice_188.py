"""Audit the 188 coupling proof without the original orbit search or pair filter."""
import argparse
from itertools import permutations, product, combinations
from pathlib import Path
import numpy as np
from research_budget import Budget, add_budget_arguments
from resume_research_queue import load,save,reproduces

SOURCE = Path("results/mixed_splice_188_exclusion_0800_20261213.json")


def confirm(ok,label):
    if not ok:
        raise ValueError(label)


def check_orbits(sections,budget):
    # Make a lookup table of all normalized members of the supplied orbits.
    maps = np.array(list(permutations(range(6))))
    keys=set()
    for record in sections:
        a=np.array(record["A"],dtype=np.int32)
        confirm(np.all(abs(a)==1-np.eye(6,dtype=int)),"alphabet")
        for z in (a,a.T):
            v=z[maps[:,:,None],maps[:,None,:]]
            m=v[:,0,:].copy()
            m[:,0]=1
            v=v*m[:,:,None]*m[:,None,:]
            for t in v[(np.diff(v[:,1:,0],axis=1)>=0).all(axis=1)]:
                keys.add(t.tobytes())
    expected=set()
    # Reconstruct every scalar block from the twenty free bits.
    vectors = np.asarray([v for v in product((-1,0,1),repeat=6)
                          if sum(v)%2 and sum(i*i for i in v)>1],dtype=np.int32)
    ii,jj=np.nonzero(~np.eye(5,dtype=bool))
    for count in range(6):
        for start in range(0,2**20,16384):
            budget.check()
            batch=np.zeros((16384,6,6),dtype=np.int32)
            batch[:,0,1:]=1
            batch[:,1:,0]=1
            batch[:,1:1+count,0]=-1
            batch[:,ii+1,jj+1]=1-2*((np.arange(start,start+16384)[:,None]>>np.arange(20))&1)
            for reverse in (False,True):
                z=batch.transpose(0,2,1) if reverse else batch
                g=9*(z@z.transpose(0,2,1))-11*(z+z.transpose(0,2,1))
                g[:,np.arange(6),np.arange(6)]=34
                for v in vectors[:len(vectors)//2]:
                    keep=g@v@v>=34
                    batch,g=batch[keep],g[keep]
                    if not len(batch):break
                if not len(batch):break
            expected.update(a.tobytes() for a in batch)
    confirm(expected==keys,"orbit coverage")
    return len(keys)


def valid(g,length):
    # Hamming distances have even triangle perimeter, no longer than twice
    # the number of signs. Each side is at most the other two combined.
    if np.any(abs(g)>length) or np.any((g-length)%2):return False
    d=(length-g)//2
    for i,j,k in combinations(range(len(g)),3):
        sides=(d[i,j],d[i,k],d[j,k])
        total=sum(sides)
        if total%2 or total>2*length or total<2*max(sides):return False
    return True


def test_pairs(record,budget):
    a=np.asarray(record["A"],dtype=int)
    x=np.asarray(list(product((1,-1),repeat=6)),dtype=int)
    g=9*a@a.T-11*(a+a.T+np.eye(6,dtype=int))
    ans=[]
    for u in x[:32]:
        budget.check()
        for v in x[:32]:
            z=g-np.outer(u,u)-np.outer(v,v)
            if not valid(z,32):continue
            rows=[]
            for h in (u+v,u-v):
                t=9*x@a.T-11*(x+h)
                ok=(abs(t)<=32).all(axis=1)
                for i,j in combinations(range(6),2):
                    # Distances between a new row and a pair of old rows.
                    di=(32-t[:,i])//2
                    dj=(32-t[:,j])//2
                    dij=(32-z[i,j])//2
                    ok &= (abs(di-dj)<=dij)&(di+dj>=dij)&(di+dj+dij<=64)
                rows.append(x[ok])
            for b,d in product(*rows):
                s=np.block([[a,np.column_stack((u,v))],[np.stack((b,d)),np.zeros((2,2),int)]])
                h=np.eye(8,dtype=int)
                h[6:,6:]=[[1,1],[1,-1]]
                for p in (s,s.T):
                    y=9*p[:,:6]@p[:,:6].T-p[:,6:]@p[:,6:].T-11*(p@h+h@p.T)
                    np.fill_diagonal(y,32)
                    if not valid(y,32):break
                else:
                    ans.append((np.outer(u,u)+np.outer(v,v)).tobytes())
    if not ans:
        confirm(not record["pairs"],"unexpected empty catalogue")
        return False
    confirm(len(set(ans))==1,"multiple residual Grams")
    block=np.frombuffer(ans[0],dtype=g.dtype).reshape(6,6)
    confirm(np.any(g!=17*block),"compatible aggregate")
    confirm(len(record["pairs"])==1 and record["max_gram_errors"][0]==int(abs(g-17*block).max()),
            "aggregate mismatch")
    return True


def check(budget):
    budget.check(force=True)
    data=load(SOURCE)
    confirm(data["state"]=="complete" and data["residue"]==188,"input")
    keys=check_orbits(data["sections"],budget)
    print("scalar layouts",keys,flush=True)
    count=sum(test_pairs(x,budget) for x in data["sections"])
    confirm(count==data["nonempty_pair_catalogues"] and keys==data["retained_layouts"],"counts")
    return {"state":"complete","source":SOURCE.as_posix(),"normalized_tested":6*2**20,
            "covered":keys,"records":len(data["sections"]),"ordered_pairs_per_record":1024,
            "nonempty_gram_lists":count,"compatible":0}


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
        raise ValueError("coupling audit differs")
