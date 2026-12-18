"""Experimental product-field difference families. Record only exact PAF hits."""
import numpy as np
from pathlib import Path
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
import struct,subprocess,json
from collections import Counter
from reduction import prime_power
CASES={
    "61a":(4,81,1,16,[275,39,51,58],167),
    "103a":(16,19,3,6,[79,154,283,291],167),
    "199a":(7,64,2,7,[193,354,163,313],383),
    "1531a":(16,31,3,6,[320,71,365,375],363),
    "151a":(11,13,2,12,[134,7,13,13],39),
}

def field(q,d):
    # Select the first primitive monic polynomial over F_p (ascending digits).
    p,e=prime_power(q)
    assert (q-1)%d==0
    v=np.arange(q,dtype=np.int32)
    s=np.zeros((q,q),np.int32)
    for j in range(e):
        w=(v//(p**j))%p
        s+=((w[:,None]+w[None,:])%p)*p**j
    neg=np.argmin(s,axis=1)
    for z in range(1,q):
        a=1
        lab=np.full(q,-1,np.int32)
        lab[0]=0
        for i in range(q-1):
            if lab[a]>=0:break
            lab[a]=1+i%d
            t,b=divmod(p*a,q)
            for _ in range(t):b=s[b,z]
            a=b
        if a==1 and min(lab)>=0:return lab,s,neg,z
    raise ValueError(q)

def group(r,p,a,b):
    x,u,nu,f=field(r,a)
    y,v,nv,h=field(p,b)
    i=np.arange(r*p)
    j,k=i//p,i%p
    lab=x[j]*(b+1)+y[k]
    plus=u[j[:,None],j]*p+v[k[:,None],k]
    neg=nu[j]*p+nv[k]
    return lab,plus,neg,[f,h]

def run(name,exe,limit,cap=0,seed=19,anchor=-1):
    r,p,a,b,w,g=CASES[name]
    n=r*p
    assert sum(x*(n-x) for x in w)==g*(n-1)
    lab,plus,neg,polys=group(r,p,a,b)
    d=(a+1)*(b+1)
    assert d<=63
    weights=np.bincount(lab)
    k=[min(i,n-i) for i in w]
    lam=sum(k)-g
    X=np.zeros((d,d),np.int32)
    Y=X.copy()
    H=np.zeros((d,d),np.uint64)
    rng=np.random.default_rng(234535)
    goal=0
    for j in range(1,d):
        t=int(np.flatnonzero(lab==j)[0])
        mat=np.bincount(lab*d+lab[plus[t]],minlength=d*d).reshape(d,d).astype(np.int32)
        mat=mat+mat.T-np.diag(np.diagonal(mat))
        if j%(b+1)==0:X+=mat*weights[j]
        if j<=b:Y+=mat*weights[j]
        h=rng.integers(0,2**64,dtype=np.uint64)
        H+=h*mat.astype(np.uint64)
        goal+=int(h)*lam
    raw=struct.pack('<8iQ',d,r,p,g,*k,goal%2**64)+weights.astype('<i4').tobytes()
    raw+=b''.join(struct.pack('<iiQ',X[i,j],Y[i,j],H[i,j]) for i in range(d) for j in range(d))
    result=dict(case=name,factors=[r,p],indices=[a,b],polys=polys,weights=w,g=g,limit=limit,log=[])
    print(name,result,flush=True)
    if cap:
        from product_signatures import configs
        sig=list(configs(r,p,a,b,w,g))
        assert sig
        raw+=struct.pack('<4i',a,b,cap,seed)
        for values in zip(*sig):
            seq=sorted(set(values))
            raw+=struct.pack('<i',len(seq))+b''.join(struct.pack('<ii',*t) for t in seq)
        raw+=struct.pack('<i',anchor)
        result.update(per_projection_cap=cap,sample_seed=seed,anchor=anchor)
    with TemporaryDirectory() as tmp:
        file=Path(tmp)/"job.bin"
        file.write_bytes(raw)
        proc=subprocess.Popen([str(exe),str(file),str(limit)],stdout=subprocess.PIPE,text=True)
        for line in proc.stdout:
            print(line.strip(),flush=True)
            result["log"].append(line.strip())
            if line.startswith('hit'):
                masks=[int(x)^((2**d-1) if v>n//2 else 0) for x,v in zip(line.split()[1:],w,strict=True)]
                words=((np.array(masks,np.int64)[:,None]>>lab)&1)
                assert words.sum(1).tolist()==w
                freq=Counter(int((words*words[:,perm]).sum()) for perm in plus[1:])
                assert freq=={sum(w)-g:n-1}
                result.update(masks=masks,overlaps=sorted(freq.items()))
        assert proc.wait()==0
    Path(f'results/product_groups_20261218/product_group_{name}_20261218.json').write_text(json.dumps(result,indent=2)+'\n',newline='\n')

if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    ap=ArgumentParser()
    ap.add_argument('exe',type=Path)
    ap.add_argument('names',nargs='+')
    ap.add_argument('--limit',type=int,default=5000000000)
    args=ap.parse_args()
    for name in args.names:run(name,args.exe,args.limit)
