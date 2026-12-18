"""Large-index cyclotomy search by two additive filters and exact PAF replay."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from collections import Counter
from itertools import combinations_with_replacement
import json,math,struct,subprocess,tempfile,time
import numpy as np

from search_2876 import coset_labels
from search_paley_two_rank4 import primitive_root

# Weights in pair order. Fix a common rotation by fixing the last word.
# Norm cutoff on sum (overlap - average_overlap)^2. This is a partial search.
CASES={
    'x461':(461,20,5,(3,9,16,10),(10000,)*4),
    'x181':(181,12,3,(1,9,9,5),(10000,)*4),
    'x271':(271,18,5,(5,7,9,9),(10000,)*4),
    'x157':(157,12,3,(3,12,10,9),(10000,)*4),
    'x313':(313,24,9,(3,9,22,12),(10000,)*4),
    'x151':(151,30,5,(2,2,29,27),(10000,)*4),
    'x103':(103,34,10,(4,30,33,5),(10000,)*4),
    'x61':(61,20,6,(13,17,1,14),(10000,)*4),
    'x199':(199,18,5,(9,18,15,11),(10000,)*4),
    'x1051':(1051,14,2,(3,9,4,9),(10000,)*4),
    'm199e':(199,22,3,(11,22,21,14),(10000,)*4),
    'm601':(601,40,16,(9,36,10,35),(205,89,246,130)),
    'm109':(109,36,14,(16,34,11,14),(48,9,32,46)),
    'm397c':(397,44,18,(35,38,39,22),(108,61,47,296)),
    'm211c':(211,42,17,(14,42,33,11),(95,0,52,62)),
    'm79b':(79,26,10,(4,15,9,16),(10,34,20,28)),
    'm421b':(421,28,11,(13,26,12,8),(196,40,137,97)),
    'm541b':(541,36,10,(16,34,6,7),(213,30,125,140)),
    'm613b':(613,36,21,(15,30,11,14),(238,163,199,243)),
    'm757':(757,36,21,(6,15,11,19),(192,309,244,302)),
    'm211b':(211,30,8,(8,28,5,23),(100000,)*4),
    'm647c':(647,38,23,(22,23,19,19),(297,283,316,414)),
    'check':(2251,18,6,(5,13,7,10),(100000,)*4),
    '7484a':(1871,34,22,(27,18,10,20),(772,925,870,1160)),
    '7484b':(1871,34,22,(27,14,12,22),(790,915,728,1460)),
    '13236a':(1103,38,24,(25,25,12,22),(364,378,382,581)),
    '10748a':(2687,34,22,(24,25,24,19),(1308,1161,1330,1555)),
    '7148a':(1787,38,23,(8,10,29,16),(669,795,675,929)),
    'm361a':(361,24,8,(3,10,3,14),(100000,)*4),
    'm361b':(361,24,12,(13,19,15,10),(100000,)*4),
    'm421':(421,28,15,(8,8,14,14),(176,184,198,178)),
    'm541':(541,36,17,(5,25,9,9),(118,214,187,187)),
    'm613':(613,36,11,(6,6,17,33),(128,132,257,77)),
    'm647':(647,38,19,(15,33,8,19),(238,100,157,265)),
    'm647b':(647,38,24,(22,23,19,19),(207,211,220,286)),
    'm289':(289,32,11,(14,29,26,21),(122,44,74,102)),
    'm289b':(289,32,11,(14,30,23,23),(136,25,77,79)),
    'm361c':(361,40,21,(21,22,26,29),(157,157,181,195)),
    'm361d':(361,40,21,(22,23,23,30),(157,157,157,184)),
    'm79':(79,26,4,(15,24,17,20),(36,10,24,20)),
    'm397':(397,44,11,(10,42,8,5),(128,29,92,64)),
    'm211':(211,30,5,(29,12,29,14),(100000,)*4),
    'm281':(281,40,20,(14,29,22,29),(129,101,155,133)),
    'm139':(139,46,18,(29,29,29,38),(84,84,84,42)),
}
LAYERS={'13236a':(1,-1,0,0)}
TOTAL={'m361a':5119,'m361b':1987,'m421':5119,'m541':7039,
       'x461':3307,'x181':2687,'x271':2687,'x157':1619,'x313':1619,
       'x151':1319,'x103':1319,'x61':1319,'x199':2687,'x1051':2027,
       'm199e':2027,
       'm601':1747,'m109':1747,'m397c':6653,'m211c':6653,
       'm79b':4547,'m421b':4547,'m541b':4547,'m613b':6911,'m757':6911,
       'm211b':1019,
       'm647c':6269,
       'm613':1907,'m647':1907,'m647b':6269,
       'm289':2383,'m289b':2383,'m361c':2383,'m361d':2383,'m79':1979,'m397':1979,
       'm211':2039,'m281':2039,'m139':2423}
SAMPLES={'m281':(52105,(4200000,4200000,4200000,22000000)),
         'm109':(54123,(9100000,0,3700000,15400000)),
         'm397c':(54153,(0,0,0,292000000)),
         'm211c':(54163,(142000000,0,0,0)),
         'm647c':(53873,(21200000,21200000,21200000,62000000)),
         'm139':(52127,(3100000,3100000,3100000,0)),
         'm361c':(52007,(6500000,6500000,6500000,30000000)),
         'm361d':(52037,(6500000,6500000,6500000,30000000))}
ROOT=Path("results")
SEED=187134
dtype=np.dtype([("binmask","<u8"),("key","<u8")])


def field_table(p,d):
    if math.isqrt(p)**2==p:
        # Coordinates x=a+r*b denote a+b*z, z^2=least nonsquare in F_r.
        r=math.isqrt(p)
        assert not any(r%x==0 for x in range(2,math.isqrt(r)+1))
        nr=next(j for j in range(2,r) if pow(j,(r-1)//2,r)>1)
        a=np.arange(p)%r
        b=np.arange(p)//r
        for g in range(r,p):
            x,y=g%r,g//r
            u,v=1,0
            powers=[]
            for i in range(p-1):
                powers.append(u+r*v)
                u,v=(x*u+nr*y*v)%r,(y*u+x*v)%r
            if len(set(powers))==p-1:break
        assert sorted(powers)==list(range(1,p)) and (u,v)==(1,0)
        lab=np.zeros(p,np.int32)
        lab[powers]=1+np.arange(p-1)%d
        return g,lab,lambda k: (a-k%r)%r+((b-k//r)%r)*r
    assert not any(p%x==0 for x in range(2,math.isqrt(p)+1))
    g=primitive_root(p)
    return g,coset_labels(p,g,d).astype(np.int32),lambda k: (np.arange(p)-k)%p


def tables(p,d):
    assert d%2==0 and (p-1)%d==0 and (p-1)//d%2==1
    g,lab,shift=field_table(p,d)
    assert lab[shift(1)[0]]==1+d//2
    y=[]
    for j in range(1,d//2+1):
        k=int(np.flatnonzero(lab==j)[0])
        A=np.bincount(lab*(d+1)+lab[shift(k)],minlength=(d+1)**2).reshape(d+1,d+1)
        y.append(A[1:,1:])
    return lab,np.array(y,dtype='<i4'),g


def setup(case):
    p,d,bits,m,cut=CASES[case]
    L=d//2;h=(p-1)//d
    total=sum(x*(p-x*h)//2 for x in m)
    times=3 if case in LAYERS else 1
    assert total%L==0 and (TOTAL.get(case,times*p)-total//L)%128==0 and bits+d<=64
    goal=total//L
    lab,T,g=tables(p,d)
    mult=np.random.default_rng(SEED).integers(0,2**64,(L,2),dtype='<u8')
    raw=struct.pack("<4i",p,d,bits,goal)+b"".join(struct.pack("<2i",x,y) for x,y in zip(m,cut))
    buf=raw+mult.tobytes()+T.tobytes()
    if case in SAMPLES:
        seed,draws=SAMPLES[case]
        buf+=struct.pack("<5i",seed,*draws)
    digest=sha256(buf).hexdigest()
    base=Path(tempfile.gettempdir())/("moldet-cycles-v1-"+digest[:16])
    base.mkdir(exist_ok=True)
    path=base/"config.bin"
    if path.exists():assert path.read_bytes()==buf
    else:path.write_bytes(buf)
    return dict(p=p,d=d,bits=bits,weights=list(m),norm_bounds=list(cut),goal=goal,
                constant=4*(times*p-goal),seed=SEED,generator=g,
                config=digest),base,lab,T,mult


def verify_part(job,j,r,T,mult):
    p,d,b=job["p"],job["d"],job["bits"]
    h=(p-1)//d
    m=job["weights"][j]
    words=r['binmask']&np.uint64((1<<d)-1)
    u=((words[:,None]>>np.arange(d,dtype=np.uint64))&1).astype(np.int32)
    assert (u.sum(1)==m).all()
    corr=np.column_stack([((u@a)*u).sum(1) for a in T])-m*h
    L=d//2
    assert (corr.sum(1)==-m*(p-m*h)//2).all()
    assert (L*(corr**2).sum(1)-corr.sum(1)**2<=L*job['norm_bounds'][j]).all()
    data=((corr+(job['goal'] if j==0 else 0))*(1 if j<=1 else -1)).astype(np.uint64)@mult
    assert ((data[:,0]&np.uint64((1<<b)-1))==r['binmask']>>np.uint64(d)).all()
    assert (data[:,1]==r['key']).all()


def prepare(case,exe,which):
    job,base,lab,T,mult=setup(case)
    print(case,base,job,flush=True)
    sizes=[]
    for j in which:
        path=base/f"{j}.bin"
        note=base/f"{j}.json"
        if not note.exists():
            if path.exists():raise RuntimeError("uncatalogued temporary file "+str(path))
            data=subprocess.check_output([str(exe),"gen",str(base/"config.bin"),str(path),str(j)]).split()
            assert data[0]==b'built' and int(data[1])==j
            examined,accepted,rows=map(int,data[2:5])
            report=dict(slot=j,accepted=accepted,records=rows)
            if case in SAMPLES and SAMPLES[case][1][j]:
                assert examined==SAMPLES[case][1][j]
                report.update(draws=examined,sample_seed=SAMPLES[case][0]+j)
            else:report.update(necklaces=examined)
            note.write_text(json.dumps(report),encoding="utf-8")
        else:report=json.loads(note.read_bytes())
        print(report,flush=True)
        assert path.stat().st_size==report['records']*16
        r=np.memmap(path,dtype=dtype,mode='r')
        checked=np.linspace(0,len(r)-1,min(1500,len(r)),dtype=np.int64)
        verify_part(job,j,r[checked],T,mult)
        sizes.append(len(r))
        del r
    if len(sizes)==4:
        print('sum',sum(sizes),'per bin',[sizes[i]*sizes[i+1]//(1<<job["bits"]) for i in (0,2)],flush=True)
    return sizes

def locate(base,j,low,key,d):
    r=np.memmap(base/f'{j}.bin',dtype=dtype,mode='r')
    hits=[]
    for start in range(0,len(r),1<<20):
        p=r[start:start+(1<<20)]
        for word in p['binmask'][p['key']==np.uint64(key)]:
            z=int(word)
            if z>>d==low:hits.append(z%2**d)
    assert hits
    return hits


def replay(job,base,lab,pairs):
    from itertools import product
    q,d=job['p'],job['d']
    for key in sorted(pairs):
        assert set(pairs[key])=={0,2}
        for ab,cd in product(pairs[key][0],pairs[key][2]):
            info=ab+cd
            cand=[locate(base,j,info[2*j],info[2*j+1],d) for j in range(4)]
            for w in product(*cand):
                assert [t.bit_count() for t in w]==job['weights']
                masks=[t<<1 for t in w]
                words=1-2*((np.array(masks,np.int64)[:,None]>>lab)&1)
                shift=field_table(q,d)[2]
                y=Counter(int((words*words[:,shift(k)]).sum()) for k in range(1,q))
                if job['case'] in LAYERS:
                    if y!={job['constant']-8*q:q-1}:continue
                    from one_slice import construct
                    other=LAYERS[job['case']]
                    full=construct(d,masks,other,False)
                    layer_words=np.array([[1-2*((v>>(k*(d+1)+int(b)))&1)
                                          for k in range(3) for b in lab] for v in full]).reshape(4,3,q)
                    freq=Counter(int((layer_words*np.roll(layer_words,(i,t),axis=(1,2))).sum())
                                 for i in range(3) for t in range(q) if i or t)
                    assert all(t%512==0 for t in freq)
                    return dict(order=12*q,q=q,index=d,base_masks=masks,other=other,
                                masks=full,paf=sorted(freq.items()),status="FOUND")
                if y=={job['constant']:q-1}:
                    return dict(masks=masks,autocorrelations=sorted(y.items()),status="FOUND")
    return dict(status="COLLISION" if pairs else "PARTIAL")


def scan(case,exe,threads,limit):
    job,base,lab,T,mult=setup(case)
    catalogs=[json.loads((base/f"{j}.json").read_bytes()) for j in range(4)]
    job.update(catalogues=catalogs,case=case)
    if case in TOTAL:job['total_order']=4*TOTAL[case]
    out=ROOT/f'large_cycle_{case}_20261218.jsonl'
    start=0
    if out.exists():
        for rec in map(json.loads,out.read_bytes().splitlines()):
            assert all(rec[k]==value for k,value in job.items()) and rec['start']==start
            start=rec['end']
            if rec['status']=="FOUND":
                print('found previously',rec['masks'])
                return
    last=min(1<<job['bits'],limit)
    while start<last:
        cmd=[str(exe),'scan',str(base),str(threads),str(start),str(last)]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as proc:
            prev=[0,0];pairs={}
            for line in proc.stdout:
                w=line.split()
                if w[0]=='loaded':
                    print('loaded',w[1:],flush=True)
                    continue
                if w[0]=='pair':
                    key,j,*v=map(int,w[1:])
                    pairs.setdefault(key,{}).setdefault(j,[]).append(v)
                    continue
                assert w[0]=="progress"
                end,left,right=map(int,w[1:4])
                assert start<end<=last
                report=replay(job,base,lab,pairs)
                r=dict(**job,start=start,end=end,counts=[left-prev[0],right-prev[1]],**report)
                with out.open("a",encoding="utf-8",newline="\n") as f:
                    f.write(json.dumps(r,separators=(",",":"))+"\n")
                print(case,start,end,r["status"],r.get("masks"),round((left+right)/float(w[4])/1e6,1),'M/s',flush=True)
                start=end;prev=[left,right]
            if proc.wait()!=0:raise RuntimeError('matcher exited abnormally')
            if report['status']=='FOUND':return
            assert pairs or start==last


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    ap=ArgumentParser()
    ap.add_argument("--case",choices=CASES,required=True)
    ap.add_argument("--exe",type=Path,required=True)
    ap.add_argument("--which",nargs="+",type=int,default=list(range(4)))
    ap.add_argument("--until",type=int,default=0)
    ap.add_argument("--threads",type=int,default=3)
    args=ap.parse_args()
    prepare(args.case,args.exe,args.which)
    if args.until:scan(args.case,args.exe,args.threads,args.until)
