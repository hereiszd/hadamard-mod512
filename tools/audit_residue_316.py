"""Independent 24-phase check, including five modular seeds and the replacement."""
import json
from math import gcd
from pathlib import Path
from verify_breakthroughs import gram,prime
from verify_multigroup import check

ROOT=Path("results")
def load(name):return json.loads((ROOT/name).read_bytes())


from verify_breakthroughs import DATA,words,rotate,patch316,verify_file,MASK316
from collections import Counter
from hashlib import sha256

def conference():
    # Independent expansion. A=I+C is a sign matrix, B=C-I differs on the diagonal.
    r,=[z for z in load("conference_patches.json") if z["order"]==12092]
    p,q=257,1949
    assert r["p"]==p and r["q"]==q and prime(q) and prime(p)
    assert r["group"]==[p] and r["coset_indices"]==[4]
    tab=[[1,-2,-3,-4,-5,-6,-7,-8],[2,1,-4,3,-6,5,8,-7],[3,4,1,-2,-7,-8,5,6],
         [4,-3,2,1,-8,7,-6,5],[5,6,7,8,1,-2,-3,-4],[6,-5,8,-7,2,1,4,-3],
         [7,-8,-5,6,3,-4,1,2],[8,7,-6,-5,4,3,-2,1]]
    label={pow(3,k,p):1+k%4 for k in range(p-1)}
    assert len(label)==p-1
    label[0]=0
    w=[sum(((m>>label[j])&1)<<j for j in range(p)) for m in r["masks"]]
    assert len(w)==8 and all(all((x>>i^x>>(p-i))&1==0 for i in range(1,p)) for x in w)
    allbits=(1<<p)-1
    def band(i,j):
        v=tab[i][j]
        return w[abs(v)-1]^(allbits if v<0 else 0)
    c=r["corner"]
    select=c["rows"]+c["columns"]
    assert len(set(select))==len(select)==16
    order=select+sorted(set(range(q+1))-set(select))
    flip=dict(zip(c["columns"],c["column_switches"],strict=True))
    square={i*i%q for i in range(1,q)}
    def neg(i,j):
        if i==j:return 0
        x,y=order[i],order[j]
        v=1 if x*y==0 or (x-y)%q in square else -1
        return int(v*flip.get(x,1)*flip.get(y,1)<0)
    size=16*p+q+1-16
    assert size*2==r["order"]
    def base(i):
        return sum((allbits*neg(i,j))<<(j*p) for j in range(16))+sum(neg(i,j)<<(16*p+j-16) for j in range(16,q+1))
    def rows():
        data=[]
        for i in range(16):
            fixed=base(i)
            start=8*p if i<8 else 0
            fixed&=~(((1<<(8*p))-1)<<start)
            if i>=8:fixed|=allbits<<(i*p)
            for a in range(p):
                row=fixed
                if i>=8:row^=1<<(i*p+a)
                for j in range(8):
                    k=band(i,j) if i<8 else band(j,i-8)
                    row|=rotate(k,a,p)<<(start+p*j)
                data.append(row)
        data.extend(base(i) for i in range(16,q+1))
        return data
    a=rows()
    assert len(a)==size and all(x<1<<size and not x>>i&1 for i,x in enumerate(a))
    # Transpose coordinates in blocks directly and check that A is symmetric.
    for i in range(16):
        for j in range(16):
            for t in range(p):assert (a[i*p]>>(j*p+t)^a[j*p+t]>>(i*p))&1==0
    assert q%4==1
    # Remaining symmetry follows from chi(-1)=+1 and symmetric switches.
    full=(1<<size)-1
    b=[x^(1<<i) for i,x in enumerate(a)]
    z=sha256()
    for i in range(size):z.update((a[i]|(b[i]<<size)).to_bytes((2*size+7)//8,"little"))
    for i in range(size):z.update((b[i]|((full^a[i])<<size)).to_bytes((2*size+7)//8,"little"))
    assert z.hexdigest()==r["full_matrix"]["sha256_packed_rows"]
    hist=Counter({0:size*size})
    for i,x in enumerate(a):
        for j in range(i):
            inner=size-2*(x^a[j]).bit_count()
            hist[2*(inner-2*(1-2*((x>>j)&1)))]+=2
    assert sum(hist.values())==12092*12091//2 and not any(k%512 for k in hist)
    for side in ('rows','columns'):
        old=r["full_matrix"][side]
        assert old["pairs_checked"]==sum(hist.values()) and old["gcd"]==gcd(*hist)
        assert old["max_abs_off_diagonal"]==max(map(abs,hist)) and old["bad_pairs_mod512"]==0
    return dict(rows=hist,columns=hist.copy())


def replacement():
    p,q=7,439
    m=p*q
    masks=list(MASK316)
    w=patch316()
    sums=[m-2*u.bit_count() for u in w]
    assert all((x-1)%256==0 for x in sums) and (sum(sums)-4)%512==0
    result=dict(group=[p,q],masks=masks,sums=sums,substitution=4*(m-1))
    for side in ('rows','columns'):
        gram(w,m,side=='columns',False,316)
        result[side]=dict(shift_count=m,diagonal_block_count=4,off_diagonal_block_count=6,
                          patch_nonzero_shift_mod512=(4-316)%512)
    return result



def verify_order(n):
    if n==9532:h=check(ROOT/f"multigroup_{n}_verified_20261218.json",n)
    elif n==12092:h=conference()
    else:
        b,q,*_=DATA[n]
        h={}
        for side in ("rows","columns"):
            h[side]=gram(words(n),b*q,side=="columns",b%2==0)
            verify_file(n,side,h[side],ROOT)
    return {k:dict(pairs=sum(v.values()),gcd=gcd(*v),inner_products=sorted(v.items())) for k,v in h.items()}

def audit():
    corner=replacement()
    period=corner['substitution']
    orders=list(range(316,316+period,512))
    assert len(orders)==24 and period==12288
    r,=[t for t in load('corner_progressions.json') if t['residue']==316]
    assert r['period']==period and r['template']['group']==corner['group']
    assert r['template']['masks']==corner['masks'] and r['template']['coset_indices']==[2,6]
    c=r['certificate']
    for side in ("rows","columns"):assert c[side]==corner[side]
    assert c['T']==316 and c['phase_seeds']=={str(n):n for n in orders}
    selected,=[t['selected'] for t in load('mod512_research_ledger.json')['rows'] if t['residue']==316]
    assert selected['T']==316 and selected['period']==period and selected['base_count']==0
    assert selected['phase_seeds']==c['phase_seeds']
    exact=[]
    out={}
    for n in orders:
        seed=r['seeds'][str(n)]
        assert seed['order']==n
        if n in (5948,7484,9532,11068,12092):
            assert seed['status'] in ('proved_mod512_two_sided','verified_mod512_two_sided')
            cert=verify_order(n)
            for side in ('rows','columns'):
                if side+'_gcd' in seed:assert cert[side]['gcd']==seed[side+'_gcd']
            out[n]=cert
            print(n,cert,flush=True)
        else:
            assert seed['status'] in ('verified_exact','proved_exact')
            exact.append(dict(order=n,status=seed['status'],construction=seed['construction'],source=seed['source']))
    assert len(exact)==19 and len(out)==5
    return dict(residue=316,period=period,phase_starts=orders,corner=corner,modular=out,
                exact_inputs=exact,exact_replay='tools/audit_research.py')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    path=ROOT/'residue_316_20261218.json'
    data=json.dumps(audit(),indent=2,ensure_ascii=False)+'\n'
    if '--write' in sys.argv:path.write_text(data,encoding='utf-8',newline='\n')
    else:assert path.read_bytes()==data.encode()
    print('316: 24 phases, five modular seeds, two-sided patch, 19 ordinary inputs')
