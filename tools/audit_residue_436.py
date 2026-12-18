"""Independent arithmetic for the four modular phases and the rank-four
patch of residue 436. Ordinary inputs are listed in the global audit.
No solver, NumPy or product-field search routines are used here.
"""
import json
from math import gcd
from hashlib import sha256
from pathlib import Path
from itertools import product
from verify_breakthroughs import words,gram,verify_file,prime,bits

ROOT=Path("results")
def load(name):return json.loads((ROOT/name).read_bytes())


def restore(n):
    if n in (13236,15796):return words(n)
    if n==17844:
        f=Path("data/sources/yum/words/17844.json")
        assert sha256(f.read_bytes()).hexdigest()==load("yum_gs_replay.json")["17844"]["certificate_sha256"]
        w,=json.loads(f.read_bytes())['W']
        assert len(w)==4 and all(len(z)==4461 and set(z)=={1,-1} for z in w)
        return tuple(bits(z) for z in w)
    assert n==13748
    r=load("split_fibre_13748_match_n5_l6.json")
    assert r["group"]==[7,491] and prime(491) and r["status"]=="PROVED"
    signs=list(product((1,-1),repeat=4))
    sq={x*x%491 for x in range(1,491)}
    def key(x):
        return 0 if x==0 else 3 if x==1 else 1 if x in sq else 2
    return tuple(bits(signs[u[t%7]][key(t%491)] for t in range(7*491)) for u in r["types"])


def replacement():
    p,q=11,419
    m=p*q
    masks=[0,58,154,510]
    assert prime(p) and prime(q) and m%512==1
    def group(x,p):
        return 0 if x%p==0 else 1 if pow(x,(p-1)//2,p)==1 else 2
    lab=[group(t,p)*3+group(t,q) for t in range(m)]
    w=tuple(sum(((z>>k)&1)<<t for t,k in enumerate(lab)) for z in masks)
    sums=[m-2*u.bit_count() for u in w]
    assert all((x-1)%256==0 for x in sums) and (sum(sums)-4)%512==0
    result=dict(group=[p,q],masks=masks,sums=sums,substitution=4*(m-1))
    for side in ('rows','columns'):
        gram(w,m,side=='columns',False,436)
        result[side]=dict(shift_count=m,diagonal_block_count=4,off_diagonal_block_count=6,
                          patch_nonzero_shift_mod512=(4-436)%512)
    return result


def verify_order(n):
    w=restore(n)
    out={}
    for side in ('rows','columns'):
        hist=gram(w,n//4,side=='columns',False)
        if n in (13236,15796):verify_file(n,side,hist,ROOT)
        assert sum(hist.values())==n*(n-1)//2 and not any(k%512 for k in hist)
        out[side]=dict(gcd=gcd(*hist),pairs=sum(hist.values()),inner_products=sorted(hist.items()))
    return out

def audit():
    corner=replacement()
    period=corner['substitution']
    orders=list(range(436,436+period,512))
    assert len(orders)==36 and period==18432
    r,=[t for t in load('corner_progressions.json') if t['residue']==436]
    assert r['period']==period and r['template']['group']==corner['group']
    assert r['template']['masks']==corner['masks'] and r['template']['coset_indices']==[2,2]
    c=r['certificate']
    for side in ("rows","columns"):assert c[side]==corner[side]
    assert c['T']==436 and c['phase_seeds']=={str(n):n for n in orders}
    selected,=[t['selected'] for t in load('mod512_research_ledger.json')['rows'] if t['residue']==436]
    assert selected['T']==436 and selected['period']==period and selected['base_count']==0
    assert selected['phase_seeds']==c['phase_seeds']
    exact=[]
    out={}
    for n in orders:
        seed=r['seeds'][str(n)]
        assert seed['order']==n
        if n in (13236,13748,15796,17844):
            assert seed['status'] in ('proved_mod512_two_sided','verified_mod512_two_sided')
            cert=verify_order(n)
            for side in ('rows','columns'):
                if side+'_gcd' in seed:assert cert[side]['gcd']==seed[side+'_gcd']
            out[n]=cert
            print(n,cert,flush=True)
        else:
            assert seed['status'] in ('verified_exact','proved_exact')
            exact.append(dict(order=n,status=seed['status'],construction=seed['construction'],source=seed['source']))
    assert len(exact)==32 and len(out)==4
    return dict(residue=436,period=period,phase_starts=orders,corner=corner,modular=out,
                exact_inputs=exact,exact_replay='tools/audit_research.py')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    path=ROOT/'residue_436_20261218.json'
    data=json.dumps(audit(),indent=2,ensure_ascii=False)+'\n'
    if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
    else:assert path.read_bytes()==data.encode()
    print('436: 36 phases, four modular seeds, two-sided patch, 32 ordinary inputs')
