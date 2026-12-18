"""Check 43 phases in residue 204 using 37 ordinary inputs from the global audit.
Recompute the Paley coupling and six modular inputs without NumPy or search code.
"""
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import re
from verify_breakthroughs import (bits, dot, gram, prime, tr, verify_file,
                                  wide6_gram, words)

ROOT=Path("results")
YUM=Path("data/sources/yum")


def load(p):
    return json.loads(p.read_bytes())


def chi(x,q):
    return 0 if x%q==0 else 1 if pow(x,(q-1)//2,q)==1 else -1


def coupling():
    # Direct Paley construction, then compare entry by entry with the stored input.
    assert prime(109)
    def c(i,j):
        if i==j:return 0
        return chi(i-j,109) if i*j else 1
    p=[[c(i//2,j//2)*(j%2-i%2) for j in range(220)] for i in range(220)]
    r,=[r for r in load(YUM/"couplings.json") if r["b"]==110 and r["d"]==2]
    assert p==r["P"]
    for a in (p,tr(p)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                assert x[j]==-y[i] and dot(x,y)==109*(i==j)
            for k in range(110):
                assert abs(x[2*k])+abs(x[2*k+1])==int(k!=i//2)
    return dict(b=110,d=2,q=109,rows=True,columns=True,equals_saved_Yum=True)


def old_words(n):
    if n==3788:
        f=YUM/"words/3788.json"
        assert sha256(f.read_bytes()).hexdigest()==load(ROOT/"yum_gs_replay.json")["3788"]["certificate_sha256"]
        w,=load(f)["W"]
        assert len(w)==4 and all(len(a)==947 and set(a)=={-1,1} for a in w)
        return tuple(map(bits,w))
    if n==11980:
        b,q=5,599
        r,=[t for t in load(ROOT/"product_fibre_templates.json")
            if t["outer"]==b and t["inner_mod512"]==q%512]
        assert prime(q) and r["status"]=="PROVED"
        lib=list(product((1,-1),repeat=4))
        return tuple(bits(lib[v[i%b]][{0:0,1:1,-1:2}[chi(i,q)]] for i in range(b*q)) for v in r["types"])
    if n==16076:
        q=4019
        assert prime(q)
        r,=[x for x in load(ROOT/"prime_coset_exhaustive.json") if x["order"]==n and x["status"]=="PROVED"]
        assert r["index"]==14
        g=next(i for i in range(2,q) if len({pow(i,j,q) for j in range(q-1)})==q-1)
        lab={pow(g,j,q):1+j%14 for j in range(q-1)}
        lab[0]=0
        return tuple(sum(((m>>lab[i])&1)<<i for i in range(q)) for m in r["masks"])
    assert n==19148
    f=YUM/"B19148.lean"
    assert sha256(f.read_bytes()).hexdigest()==load(ROOT/"yum_inflation_replay.json")["19148"]["certificate_sha256"]
    a=re.findall(r'def bw19148_([0-3]) .*?inflToArr "([+-]+)"',f.read_text(encoding="utf-8"))
    assert [int(i) for i,w in a]==list(range(4)) and all(len(w)==4786 for i,w in a)
    return tuple(bits(1 if c=="+" else -1 for c in w) for i,w in a)


def audit():
    c=coupling()
    step=c["b"]*(204-c["d"])-204
    assert step==43*512
    orders=list(range(204,204+step,512))
    with (ROOT/"gap_report.csv").open(encoding="utf-8") as f:
        bases={int(r["order"]):r for r in csv.DictReader(f) if int(r["residue"])==204}
    assert sorted(bases)==orders
    counts=Counter(r["status"] for r in bases.values())
    assert counts==dict(proved_exact=26,verified_exact=11,verified_mod512_two_sided=4,proved_mod512_two_sided=2)
    out={}
    for n in (3788,11980,16076,19148,20684,8396):
        if n!=8396:
            w=words(n) if n==20684 else old_words(n)
            assert len(w)==4
        out[n]={}
        for side in ("rows","columns"):
            if n==8396:hist=wide6_gram(side)
            else:hist=gram(w,n//4-(n==19148),side=="columns",n==19148)
            if n in (8396,20684):verify_file(n,side,hist,ROOT)
            assert sum(hist.values())==n*(n-1)//2 and all(k%512==0 for k in hist)
            if bases[n][side+"_gcd"]:assert gcd(*hist)==int(bases[n][side+"_gcd"])
            out[n][side]=sorted(hist.items())
        print(n,out[n],flush=True)
    assert set(out)=={n for n,r in bases.items() if "mod512" in r["status"]}
    return dict(residue=204,step=step,orders=orders,counts=counts,coupling=c,modular_bases=out,
                exact_dependencies="gap_report.csv and audit_20261218_204.json")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("use standard Python without -O")
    import sys
    path=ROOT/"residue_204_20261218.json"
    s=json.dumps(audit(),indent=2)+"\n"
    if "--write" in sys.argv:path.write_text(s,encoding="utf-8",newline="\n")
    else:assert path.read_bytes()==s.encode()
    print("204: 43 phases, step 22016, both sides checked using 37 ordinary inputs")
