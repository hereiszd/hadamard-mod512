"""Independent reconstruction on C_b x Fq, all cyclic shifts and all Gram pairs."""
from argparse import ArgumentParser
from math import gcd,isqrt
from pathlib import Path
import numpy as np
from replay_cyclotomic_mod512 import read_found,check_shifts,receipt,verify,matrix


def replay(path):
    r=read_found(path)
    q,d,g=r["q"],r["index"],r["generator"]
    assert q>3 and all(q%t for t in range(2,isqrt(q)+1)) and (q-1)%d==0
    b=r.get("layers",3)
    assert b%2 and b>0 and gcd(b,q)==1 and r["order"]==4*b*q and len(r["masks"])==4
    assert all(0<=m<1<<(b*(d+1)) for m in r["masks"])
    # Enumerate the group by CRT using independent exponent orbits.
    table=[None]*q
    table[0]=0
    x=1
    for j in range(q-1):
        assert table[x] is None
        table[x]=1+j%d
        x=x*g%q
    assert x==1 and None not in table
    w=np.array([[-1 if m&(1<<((t%b)*(d+1)+table[t%q])) else 1
                 for t in range(b*q)] for m in r["masks"]],np.int8)
    paf=check_shifts(w)
    assert paf==r["paf"]
    result=dict(source=path.as_posix(),order=4*b*q,prime=q,layers=b,generator=g,index=d,masks=r["masks"],
                modulus=512,sums=w.sum(1).tolist(),correlation_counts=paf)
    print(result,flush=True)
    if b==3 and r["order"]!=13236:
        result["full_matrix"]=verify(matrix(w))
    else:
        from packed_gram import pack_gs,verify_packed
        result["full_matrix"]=verify_packed(pack_gs(w),4*b*q)
    return result


if __name__=="__main__":
    if not __debug__:raise RuntimeError("use standard Python without -O")
    ap=ArgumentParser()
    ap.add_argument("n",type=int,nargs="+")
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    for n in args.n:
        d={11652:10,12756:18}.get(n,6)
        label="twin_slice" if n==12756 else "three_core"
        prefix="three_core"
        if n==29692:
            d=2
            label=prefix="symmetric_fibres"
        if n==15796:
            d=2
            label=prefix="sparse_fibres"
        if n in (8684,23036):
            d=2
            label=prefix="short_legendre"
        p=Path(f"results/{label}_{n}_i{d}_20261218.jsonl")
        if n==13236:
            p=Path("results/large_cycle_13236a_20261218.jsonl")
        receipt(replay(p),Path(f"results/{prefix}_{n}_verified_20261218.json"),args.write)
