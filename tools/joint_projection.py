"""Filter the two coordinate projections jointly before listing full orbits."""
import json,sys,math
from functools import cache
from itertools import product
from pathlib import Path
from collections import defaultdict
from hashlib import sha256

@cache
def moments(a,b,j,x,z):
    if not 0<=z<=a*b:return ()
    if a==0:return (0,)
    e=int(x>0)
    return tuple({(e+j*t)**2+v for t in range(min(b,z)+1) for v in moments(a-1,b,j,x-e,z-t)})

@cache
def signatures(r,p,a,b,k,g):
    h,j=(r-1)//a,(p-1)//b
    out=set()
    for e,x,y in product(range(2),range(a+1),range(b+1)):
        z,rem=divmod(k-e-h*x-j*y,h*j)
        if rem or not 0<=z<=a*b:continue
        xs=[r*((e+j*y)**2+h*t)-k*k for t in moments(a,b,j,x,z)]
        ys=[p*((e+h*x)**2+j*t)-k*k for t in moments(b,a,h,y,z)]
        for u in xs:
            if u>(r-1)*g:continue
            for v in ys:
                if v<=(p-1)*g:out.add((u,v))
    return sorted(out)
def allowed(t):
    if len(t)==3:return True
    c,r,p,a,b,w,g,*_=t
    sets=sorted((signatures(r,p,a,b,min(k,r*p-k),g) for k in w),key=len)
    if not sets[0]:return False
    X,Y=(r-1)*g,(p-1)*g
    pairs={(X-x-u,Y-y-v) for x,y in sets[0] for u,v in sets[3]}
    return any((x+u,y+v) in pairs for x,y in sets[1] for u,v in sets[2])
def label(t):
    return 'p'+str(t[1]*t[2])+'_'+sha256(str(t[1:7]).encode()).hexdigest()[:10]
def cases(path):
    for line in Path(path).read_text().splitlines():
        try:n,k,used,opts=json.loads(line)
        except ValueError:continue
        out={q:[t for t in opts[q] if allowed(t)] for q in used}
        if all(out.values()):yield n,k,used,out
def solve(path,exe,bits):
    from product_groups import CASES,run
    todo={}
    for n,k,used,out in cases(path):
        for ts in out.values():
            for t in ts:
                if len(t)>3 and max(t[-1])<=bits:todo[label(t)]=t
    for name,t in sorted(todo.items(),key=lambda x:max(x[1][-1])):
        dst=Path(f'results/product_groups_20261218/product_group_{name}_20261218.json')
        if dst.exists():continue
        CASES[name]=t[1:7]
        run(name,exe,300000000)
if __name__=='__main__':
    if len(sys.argv)==2:
        for z in cases(sys.argv[1]):print(json.dumps(z),flush=True)
    else:solve(sys.argv[1],sys.argv[2],float(sys.argv[3]))
