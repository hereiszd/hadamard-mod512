"""Verify the coupling and all seven modular inputs of residue 268."""
import json,csv
from collections import Counter
from pathlib import Path
from math import gcd
from verify_breakthroughs import block,prime,gram,dot,tr
from verify_multigroup import check,SPEC
from audit_residue_476 import c

ROOT=Path("results")
def load(name):return json.loads((ROOT/name).read_bytes())


def pair_coupling(b):
    rec,=[r for r in json.loads(Path("data/sources/yum/couplings.json").read_bytes())
          if (r["b"],r["d"])==(b,2)]
    p=rec["P"]
    assert len(p)==2*b and all(len(x)==2*b and set(x)<={0,1,-1} for x in p)
    for a in (p,tr(p)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                assert x[j]==-y[i] and dot(x,y)==(b-1)*(i==j)
            for j in range(b):assert abs(x[2*j])+abs(x[2*j+1])==int(i//2!=j)
    return dict(b=b,d=2,rows=True,columns=True)


def coset(n):
    r,=[v for v in load("prime_coset_exhaustive.json") if v["order"]==n and v["status"]=="PROVED"]
    p,d=r["prime"],r["index"]
    assert n==4*p and prime(p) and (p-1)%d==0
    g=next(i for i in range(2,p) if len({pow(i,j,p) for j in range(p-1)})==p-1)
    lab={pow(g,j,p):1+j%d for j in range(p-1)}
    lab[0]=0
    w=tuple(sum(((m>>lab[i])&1)<<i for i in range(p)) for m in r["masks"])
    assert len(w)==4
    return {k:gram(w,p,k=="columns",False) for k in ("rows","columns")}


def conference_patch():
    p=257
    lab={pow(3,j,p):1+j%4 for j in range(p-1)}
    assert len(lab)==p-1
    lab[0]=0
    w=[[1-2*((m>>lab[j])&1) for j in range(p)] for m in (0,2,8,20)]
    assert list(map(sum,w))==[257,129,129,1]
    out={}
    for side in ("rows","columns"):
        trans=side=="columns"
        chars=[]
        for i in range(4):
            param=[block(i,j,trans) for j in range(4)]
            for x in range(p):
                row=0
                for j,(k,s,a,b) in enumerate(param):
                    row|=sum((s*w[k][(a*x+b*y)%p]<0)<<y for y in range(p))<<(j*p)
                chars.append(row)
        values=Counter()
        for i,x in enumerate(chars):
            for j in range(i):
                val=4*p-2*(x^chars[j]).bit_count()
                assert val%256==128*(i//p==j//p)
                values[val]+=1
        out[side]=sorted(values.items())
    return out


def conference(n):
    r,=[v for v in load("conference_patches.json") if v["order"]==n]
    q=r["q"]
    assert prime(q) and q%256==133
    used=set()
    for t in r.get("patches",[r]):
        assert t["masks"]==[0,2,8,20] and t["group"]==[257] and t["index"]==4 and t["p"]==257
        z=t["corner"]
        rows,cols,flip=z["rows"],z["columns"],z["column_switches"]
        assert len(rows)==len(cols)==len(flip)==4 and len(set(rows+cols))==8 and set(flip)<={-1,1}
        assert min(rows+cols)>=0 and max(rows+cols)<=q and not used.intersection(rows+cols)
        used.update(rows+cols)
        for i,x in enumerate(rows):
            for j,y in enumerate(cols):assert c(x,y,q)*flip[j]==(1 if SPEC[i][j]>0 else -1)
    assert 2*(q+1+len(used)*256)==n
    # Line sums differ from 257 by (0,-128,-128,-256).
    # On constant coordinates the correction divided by 128 has
    # even row and column sums. On the complement the norm is 1+132.
    assert (4*257-128+1-q)%256==0 and (2*(q+1)-n)%512==0
    return dict(q=q,patch_count=len(used)//8,modulus=512,rows=True,columns=True)


def audit():
    cp=pair_coupling(78)
    step=78*(268-2)-268
    s,=[v["selected"] for v in load("mod512_research_ledger.json")["rows"] if v["residue"]==268]
    assert s["b"]==78 and s["d"]==2 and s["step"]==step==40*512 and s["without_mod512_witness"]==0
    orders=list(range(268,268+step,512))
    with (ROOT/"gap_report.csv").open() as f:
        bases={int(r["order"]):r for r in csv.DictReader(f) if r["residue"]=="268"}
    exact=[n for n in orders if bases[n]["status"] in ("verified_exact","proved_exact")]
    assert sorted(bases)==orders and len(exact)==33
    patch=conference_patch()
    conf={n:conference(n) for n in (9484,15116,20236)}
    out={}
    for n in (7948,15628,18188,19724):
        h=coset(n) if n in (15628,19724) else check(ROOT/f"multigroup_{n}_verified_20261218.json",n)
        for k,v in h.items():
            assert sum(v.values())==n*(n-1)//2 and all(x%512==0 for x in v)
            if bases[n][k+"_gcd"]:assert gcd(*v)==int(bases[n][k+"_gcd"])
        out[n]={k:dict(pairs=sum(v.values()),gcd=gcd(*v),inner_products=sorted(v.items())) for k,v in h.items()}
    assert set(orders)==set(out)|set(conf)|set(exact)
    return dict(residue=268,step=step,orders=orders,coupling=cp,exact=exact,conference_patch=patch,
                conferences=conf,modular=out)


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    import sys
    path=ROOT/"residue_268_20261218.json"
    data=json.dumps(audit(),indent=2,ensure_ascii=False)+'\n'
    if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
    else:assert path.read_bytes()==data.encode()
    print("268: 40 phases, 33 ordinary, 3 conference, 2 coset, 2 multigroup, both sides")
