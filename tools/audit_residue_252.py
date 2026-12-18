"""Check residue 252: coupling, 25 phases and all three modular matrices.
The 22 ordinary inputs are supplied by the exact-order audit.
"""
from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
from PIL import Image
from verify_breakthroughs import dot,tr,walsh_gram,verify_file,prime
from packed_gram import verify_packed

ROOT=Path("results")
YUM=Path("data/sources/yum")


def load(path):
    return json.loads(path.read_bytes())


def coupling():
    rec,=[r for r in load(YUM/"couplings.json") if r["b"]==52 and r["d"]==1]
    p=rec["P"]
    assert len(p)==52 and all(len(r)==52 for r in p)
    for a in (p,tr(p)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                assert x[j]==-y[i] and abs(x[j])==int(i!=j)
                assert dot(x,y)==51*(i==j)
    return dict(b=52,d=1,rows=True,columns=True)


def arrange(seed,rows,cols,rs,cs):
    n=len(seed)
    w=len(rows)
    assert len(set(rows))==len(set(cols))==len(cols)==len(rs)==len(cs)==w
    assert set(rs+cs)<={-1,1}
    rr=rows+[i for i in range(n) if i not in rows]
    cc=cols+[i for i in range(n) if i not in cols]
    a=seed[np.ix_(rr,cc)]
    a[:w]*=np.array(rs,np.int8)[:,None]
    a[:,:w]*=np.array(cs,np.int8)
    return a


def finish(a):
    n=len(a)
    assert a.shape==(n,n)
    for i in range(0,n,128):assert (abs(a[i:i+128])==1).all()
    packed=np.packbits(a<0,axis=1,bitorder="little")
    return verify_packed(packed,n)


def marked():
    t,=[r for r in load(ROOT/"marked_progressions.json") if r["seed_order"]==764]
    r=t["mark"]
    f=load(ROOT/"small_exact_replay.json")["764"]
    p=Path(f["local_source"])
    assert sha256(p.read_bytes()).hexdigest()==f["source_png_sha256"]
    with Image.open(p) as pic:
        code=np.asarray(pic)
        assert code.shape==(764,764) and set(np.unique(code))=={0,1}
        seed=1-2*code.astype(np.int8)
    assert sha256(np.packbits(seed<0,axis=1,bitorder="little")).hexdigest()==f["matrix_sha256"]
    a=arrange(seed,r["rows"],r["columns"],r["row_signs"],r["column_signs"])
    m=a[:10,:10].copy()
    np.fill_diagonal(m,0)
    assert np.array_equal(m@m.T,9*np.eye(10)) and np.array_equal(m.T@m,9*np.eye(10))
    c=np.array([[0 if i==j else (1 if pow((j-i)%19,9,19)==1 else -1)
                 for j in range(19)] for i in range(19)],np.int8)
    # a+b z+c z^2 in F3[z]/(z^3-z+1), coefficients in increasing degree.
    sq=set()
    for y in range(1,27):
        i,j,k=y%3,y//3%3,y//9
        sq.add((i*i-2*j*k)%3+3*((2*i*j+2*j*k-k*k)%3)+9*((2*i*k+j*j+k*k)%3))
    assert len(sq)==13 and 0 not in sq
    def diff(i,j):
        return sum(((j//v-i//v)%3)*v for v in (1,3,9))
    d=np.array([[0 if i==j else 1 if diff(i,j) in sq else -1
                 for j in range(27)] for i in range(27)],np.int8)
    for x,r in zip((c,d),t["cores"]):
        assert sha256(x).hexdigest()==r["sha256_int8"]
    w=np.eye(513,dtype=np.int8)+np.kron(c,np.ones((27,27),np.int8))+np.kron(np.eye(19,dtype=np.int8),d)
    lengths=[513]*10+[1]*754
    b=np.repeat(np.repeat(a,lengths,axis=0),lengths,axis=1)
    for i in range(10):
        for j in range(10):
            if i!=j:b[i*513:i*513+513,j*513:j*513+513]=m[i,j]*w
    full=finish(b)
    assert full["sha256_packed_rows"]==t["first_matrix"]["sha256_packed_rows"]
    return full


def developed():
    f=YUM/"cp_11516.json"
    assert sha256(f.read_bytes()).hexdigest()==load(ROOT/"yum_inflation_replay.json")["11516"]["certificate_sha256"]
    r=load(f)
    s,p=3324,1025
    assert r["t"]==8 and r["s"]==s and r["p"]==p and prime(s-1)
    q=s-1
    h=np.array([1 if i==0 or pow(i,q//2,q)==1 else -1 for i in range(q)],np.int8)
    base=np.ones((s,s),np.int8)
    base[1:,0]=-1
    for i in range(q):base[i+1,1:]=np.roll(h,i)
    a=arrange(base,r["rows"],r["cols"],r["rs"],r["cs"])
    assert a[:8,:8].tolist()==r["A"]
    x=np.arange(p)
    ix=sum(((x[None,:]//v-x[:,None]//v)%b)*v for v,b in ((1,41),(41,5),(205,5)))
    lengths=[p]*8+[1]*(s-8)
    target=np.repeat(np.repeat(a,lengths,axis=0),lengths,axis=1)
    for i in range(8):
        for j in range(8):
            w=np.array([{"+":1,"-":-1}[t] for t in r["k"][i][j]],np.int8)
            assert len(w)==p
            target[i*p:i*p+p,j*p:j*p+p]=w[ix]
    return finish(target)


def audit():
    c=coupling()
    step=c["b"]*(252-c["d"])-252
    assert step==25*512
    orders=list(range(252,252+step,512))
    with (ROOT/"gap_report.csv").open(encoding="utf-8") as f:
        bases={int(r["order"]):r for r in csv.DictReader(f) if r["residue"]=="252"}
    assert sorted(bases)==orders
    counts=Counter(r["status"] for r in bases.values())
    assert counts==dict(proved_exact=10,verified_exact=12,verified_mod512_two_sided=3)
    assert [n for n in orders if "mod512" in bases[n]["status"]]==[4348,5884,11516]
    out={}
    for side in ("rows","columns"):
        h=walsh_gram(side)
        verify_file(4348,side,h,ROOT)
    out[4348]=load(ROOT/"walsh_4348_verified_20261218.json")["full_matrix"]
    out[5884]=marked()
    out[11516]=developed()
    for n,m in out.items():
        assert n==m["order"]
        for side in ("rows","columns"):
            assert m[side]["mod512"] and m[side]["pairs_checked"]==n*(n-1)//2
            # The original 11516 receipt was a block proof with no all-pairs gcd.
            expected={4348:512,5884:512,11516:1024}[n]
            assert m[side]["gcd"]==expected
            saved=bases[n][side+"_gcd"]
            assert (n==11516 and saved=="") or saved==str(expected)
        if n!=11516:assert bases[n]["matrix_sha256"]==m["sha256_packed_rows"]
    return dict(residue=252,step=step,orders=orders,counts=counts,coupling=c,modular_bases=out,
                exact_dependencies="gap_report.csv and audit_20261218_252.json")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("use standard Python without -O")
    import sys
    path=ROOT/"residue_252_20261218.json"
    s=json.dumps(audit(),indent=2)+"\n"
    if "--write" in sys.argv:path.write_text(s,encoding="utf-8",newline="\n")
    else:assert path.read_bytes()==s.encode()
    print("252: 25 phases, step 12800, all pairs for the three modular matrices")
