"""Independent audit of the two new orders, all six previous modular inputs,
and both orientations of the 468 splice. Uses the 73 ordinary inputs of the
global exact-order audit. Pillow is needed only to read the two seed corners.
"""
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
from PIL import Image
from verify_breakthroughs import (words, gram, bits, verify_file, tr, dot, prime, rotate,
                                  reverse, GS)

ROOT=Path("results")
YUM=Path("data/sources/yum")
OCT=((1,-2,-3,-4,-5,-6,-7,-8),
     (2,1,-4,3,-6,5,8,-7),
     (3,4,1,-2,-7,-8,5,6),
     (4,-3,2,1,-8,7,-6,5),
     (5,6,7,8,1,-2,-3,-4),
     (6,-5,8,-7,2,1,4,-3),
     (7,-8,-5,6,3,-4,1,2),
     (8,7,-6,-5,4,3,-2,1))


def load(p):
    return json.loads(p.read_bytes())


def chi(x,q):
    return 0 if x%q==0 else 1 if pow(x,(q-1)//2,q)==1 else -1


def coupling():
    # Direct Paley construction, then compare entry by entry with the stored input.
    assert prime(89)
    def c(i,j):
        if i==j:return 0
        return chi(i-j,89) if i*j else 1
    p=[[c(i//2,j//2)*(j%2-i%2) for j in range(180)] for i in range(180)]
    r,=[r for r in load(YUM/"couplings.json") if r["b"]==90 and r["d"]==2]
    assert p==r["P"]
    for a in (p,tr(p)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                assert x[j]==-y[i] and dot(x,y)==89*(i==j)
            for k in range(90):
                assert abs(x[2*k])+abs(x[2*k+1])==int(k!=i//2)
    return dict(b=90,d=2,q=89,rows=True,columns=True,equals_saved_Yum=True)


def old_words(n):
    if n==15828:
        f=YUM/"words/15828.json"
        assert sha256(f.read_bytes()).hexdigest()==load(ROOT/"yum_gs_replay.json")["15828"]["certificate_sha256"]
        w,=load(f)["W"]
        assert len(w)==4 and all(len(a)==3957 and set(a)=={-1,1} for a in w)
        return tuple(map(bits,w))
    if n==21972:
        b,q=3,1831
        r,=[t for t in load(ROOT/"product_fibre_templates.json")
            if t["outer"]==b and t["inner_mod512"]==q%512]
    else:
        assert n==33236
        r=load(ROOT/"split_fibre_33236_match_n9_l4.json")
        b,q=r["group"]
    assert prime(q) and b*q==n//4 and gcd(b,q)==1 and r["status"]=="PROVED"
    def label(t):
        if t%q==1:return 3
        return {0:0,1:1,-1:2}[chi(t,q)]
    lib=list(product((1,-1),repeat=4))
    return tuple(bits(lib[v[i%b]][label(i)] for i in range(b*q)) for v in r["types"])


def sign(t):
    return 1 if t>0 else -1


def seed_corner(seed,r,bases):
    rows,cols,adj=(r[k] for k in ("rows","columns","column_signs"))
    assert len(set(rows))==len(set(cols))==len(rows)==len(cols)==len(adj)==8
    assert 0<=min(rows+cols)<=max(rows+cols)<seed and set(adj)<={1,-1}
    if seed==468:
        assert prime(467)
        def val(i,j):
            if i==j or i==0:return 1
            if j==0:return -1
            return chi(j-i,467)
    else:
        saved=load(ROOT/"small_exact_replay.json")[str(seed)]
        assert saved["matrix_sha256"]==bases[seed]["matrix_sha256"]
        f=Path(saved["local_source"])
        assert sha256(f.read_bytes()).hexdigest()==saved["source_png_sha256"]
        with Image.open(f) as pic:
            assert pic.size==(seed,seed)
            a=pic.convert("L")
        def val(i,j):
            return {29:1,150:-1}[a.getpixel((j,i))]
    return [[val(i,j)*s for j,s in zip(cols,adj)] for i in rows]


def patch_words(spec):
    p,q=spec["group"]
    assert prime(p) and prime(q) and p!=q and p*q==spec["p"] and spec["coset_indices"]==[2,2]
    assert not spec.get("shifts")
    def j(t,r):
        return {0:0,1:1,-1:2}[chi(t,r)]
    lab=[3*j(t,p)+j(t,q) for t in range(p*q)]
    return tuple(bits(1-2*((mask>>k)&1) for k in lab) for mask in spec["masks"])


def impulse_patch(record,bases):
    spec=record["patch"]
    w=patch_words(spec)
    m=spec["p"]
    assert record["seed_order"]==468 and record["impulse_pair"] and record["order"]==468+8*(m-1)
    corner=seed_corner(468,record["corner"],bases)
    sums=[m-2*x.bit_count() for x in w]
    assert not any(x&1 for x in w)
    result={}
    for side,arr in zip(("rows","columns"),(corner,tr(corner))):
        # Within-block shifts of the four-word patch must be 4 + 4 - 468.
        hist=gram(w,m,side=="columns",False,468-4)
        assert set(k%512 for k in hist)=={0,52}
        for i,row in enumerate(arr):
            sg=1 if i<4 else -1
            assert row[i]==sg
            diff=[0]*8
            diff[i]=2*sg*(1-m)
            for j,x in enumerate((GS if i<4 else tr(GS))[i%4]):
                k=j+4*(i<4)
                assert row[k]==sign(x)
                diff[k]=sign(x)*(sums[abs(x)-1]-m)
            assert all(v%256==0 for v in diff) and sum(diff)%512==0
        result[side]=True
    return dict(seed=468,patch=m,**result)


def octonion_patch(record,bases):
    seed=record["seed_order"]
    w=patch_words(record)
    m=record["p"]
    assert len(w)==8 and record["order"]==seed+8*(m-1) and m%512==1
    assert all(reverse(x,m)==x and not x&1 for x in w)
    corner=seed_corner(seed,record["corner"],bases)
    sums=[m-2*x.bit_count() for x in w]
    result={}
    for side,arr,c in (("rows",OCT,corner),("columns",tr(OCT),tr(corner))):
        for i,row in enumerate(arr):
            assert list(map(sign,row))==list(c[i]) and sorted(map(abs,row))==list(range(1,9))
            diff=[sign(t)*(sums[abs(t)-1]-m) for t in row]
            assert all(z%256==0 for z in diff) and sum(diff)%512==0
            for prev in arr[:i]:
                coeff=Counter()
                for x,y in zip(row,prev):
                    coeff[tuple(sorted((abs(x),abs(y))))]+=sign(x)*sign(y)
                assert not any(coeff.values())
        for k in range(1,m):
            t=k if side=="rows" else -k
            paf=sum(m-2*(x^rotate(x,t,m)).bit_count() for x in w)
            assert (paf+seed-8)%512==0
        result[side]=True
    return dict(seed=seed,patch=m,**result)


def audit():
    c=coupling()
    step=c["b"]*(468-c["d"])-468
    assert step==81*512
    orders=list(range(468,468+step,512))
    with (ROOT/"gap_report.csv").open(encoding="utf-8") as f:
        bases={int(r["order"]):r for r in csv.DictReader(f) if int(r["residue"])==468}
    assert sorted(bases)==orders
    counts=Counter(r["status"] for r in bases.values())
    assert counts==dict(proved_exact=55,verified_exact=18,verified_mod512_two_sided=3,proved_mod512_two_sided=5)
    out={}
    for n in (10708,12756,15828,21972,33236):
        w=words(n) if n in (10708,12756) else old_words(n)
        out[n]={}
        for side in ("rows","columns"):
            hist=gram(w,(n-4)//4 if n==10708 else n//4,side=="columns",n==10708)
            if n in (10708,12756):
                verify_file(n,side,hist,ROOT)
                assert gcd(*hist)==1536
            if n==15828:assert gcd(*hist)==9216
            out[n][side]=sorted(hist.items())
    r,=[x for x in load(ROOT/"realified_inflation_witnesses.json") if x["order"]==25044]
    out[25044]=impulse_patch(r,bases)
    for n in (38356,41428):
        r,=[x for x in load(ROOT/"direct_inflation_witnesses.json") if x["order"]==n]
        out[n]=octonion_patch(r,bases)
    assert set(out)=={n for n,r in bases.items() if "mod512" in r["status"]}
    return dict(residue=468,step=step,orders=orders,counts=counts,coupling=c,modular_bases=out,
                exact_dependencies="gap_report.csv and audit_20261218_468.json")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("use standard Python without -O")
    import sys
    path=ROOT/"residue_468_20261218.json"
    s=json.dumps(audit(),indent=2)+"\n"
    if "--write" in sys.argv:path.write_text(s,encoding="utf-8",newline="\n")
    else:assert path.read_bytes()==s.encode()
    print("468: 81 phases, step 41472, both sides checked using 73 ordinary inputs")
