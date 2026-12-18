"""Three cyclic layers with one varying slice or two cancelling products."""
from functools import cache
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from itertools import permutations
import subprocess,json
import numpy as np
from cyclotomic_four import params,catalog,packed,tables
from search_paley_two_rank4 import primitive_root
from itertools import combinations_with_replacement,product
import math
def variants(q,d):
 h=(q-1)//d;L=d//2
 assert h%2 and (q-1)==h*d
 for weights in combinations_with_replacement(range(d+1),4):
  # w(0)=+, m h negative. R(0,t)=12q+4 sum overlap-k.
  v=3*q*L-sum(m*(q-m*h)//2 for m in weights)
  if v%128:continue
  S=[q-2*m*h for m in weights]
  # b_i,c_i either +1,+1 (a=1), -1,-1 (a=-1), opposite signs (a=0)
  for a in product((0,1,-1),repeat=4):
   r=2*sum(x*y for x,y in zip(a,S))+q*sum(2*x*x-1 for x in a)
   if r%512==0:
    cnt=[math.comb(d,i) for i in weights]
    yield v,weights,a,r,cnt
    break

def twin_profiles(q,d):
 h=(q-1)//d
 L=d//2
 vals=list(combinations_with_replacement(range(d+1),2))
 for w1,w2 in product(vals,repeat=2):
  a,b,c,e=weights=w1+w2
  v=3*q*L-sum(t*(m*(q-m*h)//2) for t,m in zip([2,2,1,1],weights))
  if v%128:continue
  X,Y,Z,W=[q-2*m*h for m in weights]
  cnt=[math.comb(d,i) for i in weights]
  for j,k,s,t in product((1,-1),(1,-1),(0,1,-1),(0,1,-1)):
   r=j*(X+Y)+k*(Y-X)+2*s*Z+2*t*W+2*(s*s+t*t-1)*q
   if r%512==0:
    yield v,weights,(j,k,s,t),r,cnt
    break


def construct(d,base,a,twin):
    full=(1<<(d+1))-1
    def reverse(m):
        k=d//2
        x=m>>1
        return (m&1)+2*(((x<<k)&((1<<d)-1))|(x>>k))
    out=[]
    for j,t in enumerate(base):
        if twin and j<2:
            y=reverse(base[1-j])^(full if j else 0)
            z=full if a[j]<0 else 0
        else:
            y=full if a[j]<0 else 0
            z=full if a[j]<=0 else 0
        out.append(t+(y<<(d+1))+(z<<(2*d+2)))
    return out


def run(q,d,exe,path,twin):
    h,L=params(q,d)
    assert d<=30
    existing=list(map(json.loads,path.read_bytes().splitlines())) if path.exists() else []
    for row in existing:
        assert row["q"]==q and row["index"]==d and row.get("twin",False)==twin
        if row["status"]=="FOUND":return
    done={tuple(row["weights"]) for row in existing}
    getcat=cache(lambda i:catalog(q,d,i))
    choices=list(twin_profiles(q,d) if twin else variants(q,d))
    print(q,d,len(choices),flush=True)
    for v,weights,a,r,cnt in sorted(choices,key=lambda item:(item[0]%(128*L)!=0,math.prod(item[-1]))):
        if weights in done:continue
        cats=[getcat(i) for i in weights]
        def cost(perm):
            x,y,z,w=[len(cats[j][0]) for j in perm]
            return x*y*L*L+z*w*L
        perm=min(permutations(range(4)),key=cost)
        work=cost(perm)
        bits=min(14,max(0,math.ceil(math.log2(work/300000))))
        row=dict(order=12*q,q=q,index=d,weights=weights,other=a,swap=r,units=v//128,work=work,bits=bits)
        if twin:row["twin"]=True
        with subprocess.Popen([exe,str(bits),"0",str(1<<bits)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
            for i,j in enumerate(perm):
                masks,t,num=cats[j]
                assert len(masks)==num
                reps=L if i!=3 else 1
                proc.stdin.write((reps*num).to_bytes(4,"little"))
                for k in range(reps):
                    m=((masks<<k)&((1<<d)-1))|(masks>>(d-k))
                    u=packed(m,np.roll(t,k,axis=1)*(2 if twin and j<2 else 1),3*q if not i else 0)
                    proc.stdin.write(u.tobytes())
            proc.stdin.close()
            result=proc.stdout.read().decode('ascii').split()
            assert proc.wait()==0 and result
        if result[0]=="empty":
            row.update(status="EXCLUDED",pairs=int(result[1]))
        else:
            assert result[0]=="found"
            labels=tables(q,d)[0]
            m=[0]*4
            for i,j in enumerate(perm):
                x=int(result[i+1])
                assert x.bit_count()==weights[j]
                m[j]=2*x
            m=construct(d,m,a,twin)
            w=np.array([[1-2*((x>>((j%3)*(d+1)+int(labels[j%q])))&1)
                         for j in range(3*q)] for x in m],dtype=np.int8)
            freq=Counter(int((w*np.roll(w,k,axis=1)).sum()) for k in range(1,3*q))
            assert all(s%512==0 for s in freq)
            row.update(status="FOUND",masks=m,generator=primitive_root(q),paf=sorted(freq.items()))
            print(row,flush=True)
        with path.open("a",encoding="utf-8",newline="\n") as f:
            f.write(json.dumps(row,separators=(",",":"))+"\n")
        if row["status"]=="FOUND":return


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("q",type=int)
    ap.add_argument("d",type=int)
    ap.add_argument("--exe",required=True)
    ap.add_argument("--path",type=Path,required=True)
    ap.add_argument("--twin",action="store_true")
    run(**vars(ap.parse_args()))
