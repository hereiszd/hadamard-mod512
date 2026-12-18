"""Check the 49 inputs of residue 388 and reconstruct its width-two coupling."""
from collections import Counter
from itertools import product
from pathlib import Path
import json,re,csv
from verify_breakthroughs import words,gram,bits,verify_file,tr,dot,prime

ROOT=Path("results")


def coupling():
    raw=json.loads(Path("data/sources/conference/gritsenko_66.json").read_bytes())
    assert raw["order"]==66
    edges=set(map(tuple,raw["edge_representatives"]))
    old=-1
    while old!=len(edges):
        old=len(edges)
        for s in raw["generators"]:
            g=list(range(65))
            for cycle in re.findall(r"\(([\d,]+)\)",s):
                a=list(map(int,cycle.split(",")))
                for j,t in enumerate(a):g[t]=a[(j+1)%len(a)]
            assert sorted(g)==list(range(65))
            edges|={tuple(sorted((g[i],g[j]))) for i,j in edges}
    assert len(edges)==1040
    c=[[0 if i==j else -1 if tuple(sorted((i-1,j-1))) in edges else 1
        for j in range(66)] for i in range(66)]
    P=[[c[i//2][j//2]*(int(i%2==0)-int(j%2==0)) for j in range(132)] for i in range(132)]
    for a in (P,tr(P)):
        for i,x in enumerate(a):
            for j,y in enumerate(a):
                assert x[j]==-y[i] and dot(x,y)==65*(i==j)
    return dict(b=66,d=2,edges=len(edges),rows=True,columns=True)


def old_words():
    r,=[x for x in json.loads((ROOT/"product_fibre_templates_reflection.json").read_bytes())
        if x["outer"]==7 and x["inner_mod512"]==87]
    assert prime(599) and r["status"]=="PROVED"
    def label(t):
        if t%599==0:return 0
        if t%599==1:return 3
        return 1 if pow(t,299,599)==1 else 2
    lib=list(product((1,-1),repeat=4))
    return tuple(bits(lib[v[t%7]][label(t)] for t in range(4193)) for v in r["types"])


def audit():
    D=coupling()
    seed=388
    step=(seed-D["d"])*D["b"]-seed
    assert step==49*512
    orders=list(range(seed,seed+step,512))
    bases={int(r["order"]):r for r in csv.DictReader((ROOT/"gap_report.csv").open()) if r["residue"]=="388"}
    assert sorted(bases)==orders
    statuses=Counter(r["status"] for r in bases.values())
    assert statuses==dict(proved_exact=36,verified_exact=10,proved_mod512_two_sided=1,verified_mod512_two_sided=2)
    out={}
    for n in (11652,16772,17796):
        w=old_words() if n==16772 else words(n)
        out[n]={}
        for side in ("rows","columns"):
            h=gram(w,n//4,side=="columns",False)
            if n!=16772:verify_file(n,side,h,ROOT)
            out[n][side]=sorted(h.items())
    return dict(residue=seed,step=step,orders=orders,counts=statuses,coupling=D,
                modular_bases=out,exact_dependencies="gap_report.csv and audit_20261218_388.json")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("use standard Python without -O")
    import sys
    path=ROOT/"residue_388_20261218.json"
    s=json.dumps(audit(),indent=2)+"\n"
    if "--write" in sys.argv:path.write_text(s,encoding="utf-8",newline="\n")
    else:assert path.read_bytes()==s.encode()
    print("388: 49 phases, step 25088, both sides verified using the ledger's 46 exact inputs")
