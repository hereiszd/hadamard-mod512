"""Independent 24-phase check, including both multigroup seeds and the replacement."""
import json
from math import gcd
from pathlib import Path
from verify_breakthroughs import gram,prime
from verify_multigroup import check

ROOT=Path("results")
def load(name):return json.loads((ROOT/name).read_bytes())


def replacement():
    p,q=7,439
    m=p*q
    masks=[58,154,154,510]
    assert prime(p) and prime(q) and m%512==1
    def group(x,p):
        return 0 if x%p==0 else 1 if pow(x,(p-1)//2,p)==1 else 2
    lab=[group(t,p)*3+group(t,q) for t in range(m)]
    w=tuple(sum(((z>>k)&1)<<t for t,k in enumerate(lab)) for z in masks)
    sums=[m-2*u.bit_count() for u in w]
    assert all((x-1)%256==0 for x in sums) and (sum(sums)-4)%512==0
    result=dict(group=[p,q],masks=masks,sums=sums,substitution=4*(m-1))
    for side in ('rows','columns'):
        gram(w,m,side=='columns',False,460)
        result[side]=dict(shift_count=m,diagonal_block_count=4,off_diagonal_block_count=6,
                          patch_nonzero_shift_mod512=(4-460)%512)
    return result



def verify_order(n):
    h=check(ROOT/f"multigroup_{n}_verified_20261218.json",n)
    return {k:dict(pairs=sum(v.values()),gcd=gcd(*v),inner_products=sorted(v.items())) for k,v in h.items()}

def audit():
    corner=replacement()
    period=corner['substitution']
    orders=list(range(460,460+period,512))
    assert len(orders)==24 and period==12288
    r,=[t for t in load('corner_progressions.json') if t['residue']==460]
    assert r['period']==period and r['template']['group']==corner['group']
    assert r['template']['masks']==corner['masks'] and r['template']['coset_indices']==[2,2]
    c=r['certificate']
    for side in ("rows","columns"):assert c[side]==corner[side]
    assert c['T']==460 and c['phase_seeds']=={str(n):n for n in orders}
    selected,=[t['selected'] for t in load('mod512_research_ledger.json')['rows'] if t['residue']==460]
    assert selected['T']==460 and selected['period']==period and selected['base_count']==0
    assert selected['phase_seeds']==c['phase_seeds']
    exact=[]
    out={}
    for n in orders:
        seed=r['seeds'][str(n)]
        assert seed['order']==n
        if n in (7628,11212):
            assert seed['status'] in ('proved_mod512_two_sided','verified_mod512_two_sided')
            cert=verify_order(n)
            for side in ('rows','columns'):
                if side+'_gcd' in seed:assert cert[side]['gcd']==seed[side+'_gcd']
            out[n]=cert
            print(n,cert,flush=True)
        else:
            assert seed['status'] in ('verified_exact','proved_exact')
            exact.append(dict(order=n,status=seed['status'],construction=seed['construction'],source=seed['source']))
    assert len(exact)==22 and len(out)==2
    return dict(residue=460,period=period,phase_starts=orders,corner=corner,modular=out,
                exact_inputs=exact,exact_replay='tools/audit_research.py')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    path=ROOT/'residue_460_20261218.json'
    data=json.dumps(audit(),indent=2,ensure_ascii=False)+'\n'
    if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
    else:assert path.read_bytes()==data.encode()
    print('460: 24 phases, two modular seeds, two-sided patch, 22 ordinary inputs')
