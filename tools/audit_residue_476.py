"""Residue 476. Check the splice, weight-17 steps, Paley conference and new seeds.
Ordinary dependencies are supplied by the global exact-input audit.
"""
from collections import Counter
from pathlib import Path
from math import gcd
import json
import csv
from verify_breakthroughs import prime,dot,tr,block,rotate,reverse
from verify_multigroup import check,SPEC

ROOT=Path("results")
def load(name):return json.loads((ROOT/name).read_bytes())


def coupling():
    rec,=[r for r in json.loads(Path("data/sources/yum/couplings.json").read_bytes())
          if (r["b"],r["d"])==(84,1)]
    p=rec["P"]
    assert len(p)==84 and all(len(r)==84 for r in p)
    for a in (p,tr(p)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                assert x[j]==-y[i] and abs(x[j])==int(i!=j)
                assert dot(x,y)==83*(i==j)
    return dict(b=84,d=1,rows=True,columns=True)


def c(i,j,q):
    if i==j:return 0
    if i==0:return 1
    if j==0:return 1 if q%4==1 else -1
    return 1 if pow((j-i)%q,(q-1)//2,q)==1 else -1


def paley(kind,q,i,j):
    if kind=='I':return c(i,j,q)+(i==j)
    a,r=divmod(i,q+1)
    b,s=divmod(j,q+1)
    return (-1 if a*b else 1)*(c(r,s,q)+(1 if a==b else -1)*(r==s))


def patch17():
    # Independent GF(27) calculation modulo X^3-X+1 over GF(3).
    sq=set()
    for v in range(1,27):
        y=[v//t%3 for t in (1,3,9)]
        a=[0]*5
        for i,x in enumerate(y):
            for j,w in enumerate(y):a[i+j]+=x*w
        for t in (4,3):
            a[t-2]+=a[t]
            a[t-3]-=a[t]
        sq.add(sum(a[j]%3*3**j for j in range(3)))
    assert len(sq)==13 and 0 not in sq
    def entry(i,j):
        if i==j:return 1
        if i//27!=j//27:return c(1+i//27,1+j//27,19)
        v=sum(((j//t-i//t)%3)*t for t in (1,3,9))
        return 1 if v in sq else -1
    w=[[entry(i,j) for j in range(513)] for i in range(513)]
    out={}
    for side,a in zip(("rows","columns"),(w,tr(w))):
        z=[sum((x<0)<<j for j,x in enumerate(row)) for row in a]
        assert all(v.bit_count()==256 for v in z)
        values=Counter(513-2*(x^y).bit_count() for i,x in enumerate(z) for y in z[:i])
        assert set(values)=={485,-27} and all((476+17*(v-513))%512==0 for v in values)
        out[side]=sorted(values.items())
    return out


def marked(rec):
    n=rec["seed_order"]
    kind,q=rec["paley_seed"]
    assert prime(q) and ((kind=="I" and q%4==3 and n==q+1) or (kind=="II" and q%4==1 and n==2*(q+1)))
    assert rec["weight"]==17 and rec["step"]==9216 and (rec["outer_core"],rec["inner_core"])==(19,27)
    u=rec["mark"]
    for side,sign in (("rows","row_signs"),("columns","column_signs")):
        assert len(set(u[side]))==len(u[side])==len(u[sign])==18 and set(u[sign])<={-1,1}
        assert min(u[side])>=0 and max(u[side])<n
    m=[[int(i!=j)*paley(kind,q,r,s)*u["row_signs"][i]*u["column_signs"][j]
        for j,s in enumerate(u["columns"])] for i,r in enumerate(u["rows"])]
    for a in (m,tr(m)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):assert dot(x,y)==17*(i==j)
    return dict(seed=n,paley=[kind,q],step=9216,rows=True,columns=True)


def conference():
    r,=[t for t in load("conference_patches.json") if t["order"]==32732]
    p,q=r["p"],r["q"]
    assert prime(q) and q%4==1 and p==11*163 and (p-1)%256==0
    assert 2*(q+1+8*(p-1))==32732 and r["group"]==[11,163] and r["coset_indices"]==[2,2]
    u=r["corner"]
    rows,cols,flip=u["rows"],u["columns"],u["column_switches"]
    assert len(rows)==len(cols)==len(flip)==4 and len(set(rows+cols))==8 and min(rows+cols)>=0 and max(rows+cols)<=q
    for i,x in enumerate(rows):
        for j,y in enumerate(cols):assert c(x,y,q)*flip[j]==(1 if SPEC[i][j]>0 else -1)
    def f(i,b):return 0 if i%b==0 else 1 if pow(i,(b-1)//2,b)==1 else 2
    lab=[3*f(i,11)+f(i,163) for i in range(p)]
    w=tuple(sum(((m>>j)&1)<<i for i,j in enumerate(lab)) for m in r["masks"])
    assert len(w)==4 and [p-2*v.bit_count() for v in w]==[1793,1,1,1]
    result=dict(q=q,p=p,patch_norm=(q-1)%256)
    for side in ("rows","columns"):
        trans=side=="columns"
        for i in range(4):
            for j in range(i,4):
                acc={}
                for k in range(4):
                    x,s,a,b=block(i,k,trans)
                    y,t,g,d=block(j,k,trans)
                    z=acc.setdefault(-a*b*g*d,[0]*p)
                    xx=w[x] if b*d==1 else reverse(w[x],p)
                    for h in range(p):z[h]+=s*t*(p-2*(xx^rotate(w[y],-g*h,p)).bit_count())
                if i==j:
                    assert set(acc)=={-1} and acc[-1][0]==4*p
                    assert all((v-4*p+q-1)%256==0 for v in acc[-1][1:])
                else:
                    assert all(len(set(z))==1 for z in acc.values()) and sum(z[0] for z in acc.values())==0
        result[side]=dict(shift_count=p,patch_nonzero_shift_mod256=(4*p-q+1)%256,mod512=True)
    return result


def audit():
    s,=[x["selected"] for x in load("mod512_research_ledger.json")["rows"] if x["residue"]==476]
    cp=coupling()
    step=cp["b"]*(476-cp["d"])-476
    assert step==77*512==s["step"] and s["T"]==476+step and s["without_mod512_witness"]==0
    orders=list(range(476,476+step,512))
    with (ROOT/"gap_report.csv").open() as f:
        bases={int(r["order"]):r for r in csv.DictReader(f) if r["residue"]=="476"}
    assert sorted(bases)==orders and s["base_status_counts"]==Counter(r["status"] for r in bases.values())
    exact=[n for n in orders if bases[n]["status"] in ("verified_exact","proved_exact")]
    assert len(exact)==63
    seeds={r["seed_order"]:r for r in load("marked_progressions.json") if r["residue"]==476}
    weights={}
    for n,r in bases.items():
        if r["construction"]=="weight-17 marked progression":
            h=int(r["proof_seed_order"])
            assert h%512==476 and n>h and (n-h)%9216==0
            weights[n]=marked(seeds[h])
    assert len(weights)==10
    out={}
    for n in (8156,9692,23516):
        h=check(ROOT/f"multigroup_{n}_verified_20261218.json",n)
        out[n]={k:dict(pairs=sum(v.values()),gcd=gcd(*v),inner_products=sorted(v.items())) for k,v in h.items()}
        assert bases[n]["status"]=="verified_mod512_two_sided"
    assert set(orders)-set(exact)-set(weights)-set(out)=={32732}
    assert bases[32732]["construction"]=="replicated Paley conference"
    return dict(residue=476,step=step,orders=orders,coupling=cp,exact=exact,patch=patch17(),
                marked=weights,conference_32732=conference(),multigroup=out)


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    import sys
    path=ROOT/"residue_476_20261218.json"
    data=json.dumps(audit(),indent=2,ensure_ascii=False)+'\n'
    if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
    else:assert path.read_bytes()==data.encode()
    print("476: 77 phases, 63 ordinary, 10 marked, 1 conference, 3 multigroup, both sides")
