"""Replay every modular start and both replacement identities for the three new corner covers."""
import json
from math import gcd
from pathlib import Path
from verify_breakthroughs import gram,prime
from verify_multigroup import check

ROOT=Path("results")
def load(name):return json.loads((ROOT/name).read_bytes())


CASES={
    332:(11,163,[0,510,58,58],(6476,6988)),
    428:(11,419,[0,58,510,510],(8108,13228,14764)),
    492:(17,241,[58,452,510,510],(4076,7148,8684,10732,11756,15852)),
}

def replacement(a):
    p,q,masks,_=CASES[a]
    m=p*q
    assert prime(p) and prime(q) and p!=q and m%256==1
    assert all(z%2==0 for z in masks)
    def group(x,p):
        return 0 if x%p==0 else 1 if pow(x,(p-1)//2,p)==1 else 2
    lab=[group(t,p)*3+group(t,q) for t in range(m)]
    w=tuple(sum(((z>>k)&1)<<t for t,k in enumerate(lab)) for z in masks)
    sums=[m-2*u.bit_count() for u in w]
    assert all((x-1)%256==0 for x in sums) and (sum(sums)-4)%512==0
    result=dict(group=[p,q],masks=masks,sums=sums,substitution=4*(m-1))
    for side in ('rows','columns'):
        gram(w,m,side=='columns',False,a)
        result[side]=dict(shift_count=m,diagonal_block_count=4,off_diagonal_block_count=6,
                          patch_nonzero_shift_mod512=(4-a)%512)
    return result



def verify_order(n):
    from verify_breakthroughs import DATA,words,verify_file
    if n==14764:
        from audit_residue_268 import coset
        h=coset(n)
    elif n in (4076,6476,6988,8108,13228):
        h=check(ROOT/f"multigroup_{n}_verified_20261218.json",n)
    else:
        if n in DATA:
            w=words(n)
        else:
            doc=json.loads(Path(f'data/sources/yum/words/{n}.json').read_bytes())
            seq,=doc['W']
            assert doc['order']==n and len(seq)==4
            assert all(len(x)==n//4 and set(x)=={-1,1} for x in seq)
            w=tuple(sum((v<0)<<i for i,v in enumerate(x)) for x in seq)
        h={}
        for side in ("rows","columns"):
            h[side]=gram(w,n//4,side=="columns",False)
            if n in DATA:verify_file(n,side,h[side],ROOT)
    return {k:dict(pairs=sum(v.values()),gcd=gcd(*v),inner_products=sorted(v.items())) for k,v in h.items()}

def audit(a):
    corner=replacement(a)
    mod=CASES[a][-1]
    period=corner['substitution']
    orders=list(range(a,a+period,512))
    assert period=={332:7168,428:18432,492:16384}[a]
    r,=[t for t in load('corner_progressions.json') if t['residue']==a]
    assert r['period']==period and r['template']['group']==corner['group']
    assert r['template']['masks']==corner['masks'] and r['template']['coset_indices']==[2,2]
    c=r['certificate']
    for side in ("rows","columns"):assert c[side]==corner[side]
    assert c['T']==a and c['phase_seeds']=={str(n):n for n in orders}
    selected,=[t['selected'] for t in load('mod512_research_ledger.json')['rows'] if t['residue']==a]
    assert selected['T']==a and selected['period']==period and selected['base_count']==0
    assert selected['phase_seeds']==c['phase_seeds']
    exact=[]
    out={}
    for n in orders:
        seed=r['seeds'][str(n)]
        assert seed['order']==n
        if n in mod:
            assert seed['status'] in ('proved_mod512_two_sided','verified_mod512_two_sided')
            cert=verify_order(n)
            for side in ('rows','columns'):
                if side+'_gcd' in seed:assert cert[side]['gcd']==seed[side+'_gcd']
            out[n]=cert
        else:
            assert seed['status'] in ('verified_exact','proved_exact')
            exact.append(dict(order=n,status=seed['status'],construction=seed['construction'],source=seed['source']))
    assert len(exact)+len(out)==len(orders) and set(out)==set(mod)
    return dict(residue=a,period=period,phase_starts=orders,corner=corner,modular=out,
                exact_inputs=exact,exact_replay='tools/audit_research.py')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    for a in CASES:
        path=ROOT/f'residue_{a}_20261218.json'
        data=json.dumps(audit(a),indent=2,ensure_ascii=False)+'\n'
        if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
        else:assert path.read_bytes()==data.encode()
        print(a,'all phases and both sides OK',flush=True)
