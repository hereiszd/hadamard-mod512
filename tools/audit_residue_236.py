"""Independent phase arithmetic, both patches, reusable corners and the 7916 seed.
Use the project's readers for ordinary input matrices only.
"""
import json
import csv
from math import gcd
from collections import Counter
from pathlib import Path
import numpy as np
from verify_breakthroughs import gram,prime,tr,rotate,reverse
from verify_multigroup import check
from replay_direct_inflations import seed_grams,seed_rows

ROOT=Path("results")
O=[[1,-2,-3,-4,-5,-6,-7,-8],[2,1,-4,3,-6,5,8,-7],[3,4,1,-2,-7,-8,5,6],
   [4,-3,2,1,-8,7,-6,5],[5,6,7,8,1,-2,-3,-4],[6,-5,8,-7,2,1,4,-3],
   [7,-8,-5,6,3,-4,1,2],[8,7,-6,-5,4,3,-2,1]]
def load(name):return json.loads((ROOT/name).read_bytes())


def patch(t,certificate):
    p,q=t["group"]
    m=p*q
    assert m==t["p"] and prime(p) and prime(q) and m%512==1
    def label(i,p):return 0 if i%p==0 else 1 if pow(i,(p-1)//2,p)==1 else 2
    lab=[3*label(i,p)+label(i,q) for i in range(m)]
    w=[sum(((mask>>l)&1)<<i for i,l in enumerate(lab)) for mask in t["masks"]]
    h=len(w)
    assert (h,m) in ((8,1537),(4,4609)) and t["coset_indices"]==[2,2]
    assert t["shifts"]==[0]*h and not any(x&1 for x in w)
    sums=[m-2*v.bit_count() for v in w]
    assert not any((s-1)%256 for s in sums) and (sum(sums)-h)%512==0
    out=dict(group=[p,q],sums=sums,step=(m-1)*h)
    for side,arr,sg in (("rows",O,1),("columns",tr(O),-1)):
        target=(h*m-236)%512
        if h==8:
            assert all(reverse(a,m)==a for a in w)
            for i,u in enumerate(arr):
                assert sorted(map(abs,u))==list(range(1,9))
                for v in arr[:i]:
                    pairs=Counter()
                    for x,y in zip(u,v):
                        pairs[tuple(sorted((abs(x),abs(y))))]+=1 if x*y>0 else -1
                    assert not any(pairs.values())
            auto=[sum(m-2*(a^rotate(a,sg*t%m,m)).bit_count() for a in w) for t in range(m)]
            assert auto[0]==8*m and {x%512 for x in auto[1:]}=={target}
        else:gram(w,m,side=="columns",False,236)
        c=dict(shift_count=m,diagonal_block_count=h,off_diagonal_block_count=h*(h-1)//2,
               patch_nonzero_shift_mod512=target)
        if h==8:c["octonion_coefficient_identity_exact"]=True
        assert c==certificate[side][str(out["step"])]
        out[side]=c
    return out


def audit():
    t,=[r for r in load("direct_inflation_progressions.json") if r["residue"]==236]
    c=t["certificate"]
    patches=[patch(x,c) for x in t["templates"]]
    assert sorted(v["step"] for v in patches)==[12288,18432]
    period=t["period"]
    assert period==12288
    first=list(range(236,236+period,512))
    exact=sorted(map(int,t["seeds"]))
    assert exact==[n for n in first if n!=7916]
    for n in exact:
        data=t["seeds"][str(n)]
        evidence=seed_grams(n,data["source"])
        assert all(evidence[side]["seed_gram_exact"] for side in ("rows","columns"))
        for k in ("rows","columns"):
            indices=sum((data["corners"][h][k] for h in ("4","8")),[])
            assert len(set(indices))==len(indices)==12 and min(indices)>=0 and max(indices)<n
        for h in (4,8):
            rec=data["corners"][str(h)]
            desired=np.sign(np.array(O)[:h,:h])
            assert set(rec["column_signs"])<={-1,1}
            x=seed_rows(n,data["source"],np.array(rec["rows"]))[:,rec["columns"]]
            assert np.array_equal(x*rec["column_signs"],desired)
    starts={}
    for n in first:
        r=t["phases"][str(n)]
        assert r["seed_order"] in exact and set(r["steps"])<={12288,18432}
        start=r["seed_order"]+sum(r["steps"])
        assert start==n+period*(n==7916)
        starts[str(n)]=start
    s,=[x["selected"] for x in load("mod512_research_ledger.json")["rows"] if x["residue"]==236]
    assert s["period"]==period and s["phase_seeds"]==c["phase_seeds"]==starts
    assert s["T"]==c["T"]==8428 and s["base_count"]==16 and s["without_mod512_witness"]==0
    with (ROOT/"gap_report.csv").open() as f:
        bases={int(r["order"]):r for r in csv.DictReader(f) if r["residue"]=="236"}
    assert sorted(bases)==first[:16] and all("exact" in bases[n]["status"] for n in exact[:15])
    assert bases[7916]["status"]=="verified_mod512_two_sided"
    hist=check(ROOT/"multigroup_7916_verified_20261218.json",7916)
    proof={k:dict(pairs=sum(v.values()),gcd=gcd(*v),inner_products=sorted(v.items())) for k,v in hist.items()}
    return dict(residue=236,period=period,phase_starts=starts,patches=patches,
                ordinary_seeds=exact,modular_7916=proof)


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    import sys
    path=ROOT/"residue_236_20261218.json"
    data=json.dumps(audit(),indent=2,ensure_ascii=False)+'\n'
    if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
    else:assert path.read_bytes()==data.encode()
    print("236: all 24 phases, 23 ordinary seeds, both patches and 7916 checked")
