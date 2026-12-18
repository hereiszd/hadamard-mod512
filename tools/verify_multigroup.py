"""Standard-library verification of multi-group Goethals-Seidel arrays.

Read the explicit field, masks and multiplicity from the receipt. Rebuild
all signs and both byte streams. Check all pairs in each distinct diagonal
block once and count the cross-block pairs by their constant inner products.
No search code or NumPy is used.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import gcd,isqrt
from pathlib import Path
import json

SPEC=((1,-2,-3,-4),(2,1,-4,3),(3,4,1,-2),(4,-3,2,1))


def additive_factor(n,d,z):
    """Coordinates in F_l^e. The orbit labels use X^e=z(X) in base l."""
    assert n>=2 and d>0 and (n-1)%d==0 and 0<z<n
    l=next(i for i in range(2,n+1) if n%i==0)
    powers=[]
    v=1
    while v<n:
        powers.append(v)
        v*=l
    assert v==n
    def add(x,y):
        return sum(((x//p%l+y//p%l)%l)*p for p in powers)
    exp={0:0}
    x=1
    for i in range(n-1):
        assert x not in exp
        exp[x]=1+i%d
        a=x//powers[-1]
        x=sum(((x//(p//l)%l if p>1 else 0)+a*(z//p%l))%l*p for p in powers)
    assert x==1 and len(exp)==n
    return exp,[[add(i,j) for j in range(n)] for i in range(n)]


def restore_product(g):
    r,p,f,h=g['g']
    a,b=g['index']
    n=g['q']
    assert n==r*p and type(g['copies'])==int and g['copies']>0
    l,A=additive_factor(r,a,f)
    t,B=additive_factor(p,b,h)
    labels=[l[i]*(b+1)+t[j] for i in range(r) for j in range(p)]
    assert len(g['masks'])==4 and all(0<=m<1<<((a+1)*(b+1)) for m in g['masks'])
    words=[[1-2*((m>>v)&1) for v in labels] for m in g['masks']]
    assert list(map(sum,words))==g['sums']
    def add(i,j):return p*A[i//p][j//p]+B[i%p][j%p]
    inv=[p*A[i//p].index(0)+B[i%p].index(0) for i in range(n)]
    assert all(add(i,inv[i])==0 for i in range(n))
    return words,add,inv.__getitem__


def restore(g):
    n,d=g["q"],g["index"]
    if isinstance(d,list):return restore_product(g)
    assert n>2 and d>0 and (n-1)%d==0
    p=isqrt(n) if isqrt(n)**2==n else n
    assert p%2 and all(p%i for i in range(2,isqrt(p)+1))
    if p==n:
        mul=lambda x,y:x*y%p
        add=lambda x,y:(x+y)%p
        neg=lambda x:(-x)%p
    else:
        c=next(i for i in range(1,p) if i not in {x*x%p for x in range(p)})
        def mul(x,y):
            a,b=x%p,x//p
            r,s=y%p,y//p
            return (a*r+c*b*s)%p+p*((a*s+b*r)%p)
        def add(x,y):return (x%p+y%p)%p+p*((x//p+y//p)%p)
        def neg(x):return (-(x%p))%p+p*((-(x//p))%p)
    assert 1<=g['g']<n and type(g['copies'])==int and g['copies']>=1
    exp={0:0}
    v=1
    for i in range(n-1):
        assert v not in exp
        exp[v]=1+i%d
        v=mul(v,g['g'])
    assert v==1 and len(exp)==n
    assert len(g['masks'])==4 and all(0<=m<1<<(d+1) for m in g['masks'])
    words=[[1-2*((m>>exp[x])&1) for x in range(n)] for m in g['masks']]
    assert list(map(sum,words))==g['sums']
    assert all(add(i,neg(i))==0 for i in range(n))
    return words,add,neg


def form(i,j,trans):
    a,b=(j,i) if trans else (i,j)
    s=SPEC[a][b]
    slope=(-1,1) if a==b else (-1,-1) if a*b==0 else (1,1)
    x,y=slope[::-1] if trans else slope
    return abs(s)-1,1 if s>0 else -1,x,y


def lines(group,trans):
    return [[s*group['sums'][k] for k,s,_,_ in (form(i,j,trans) for j in range(4))]
            for i in range(4)]


def rows(group,word,add,neg,trans):
    n=group['q']
    rev=[neg(i) for i in range(n)]
    bits={}
    for k,slope in [(k,y) for k in range(4) for y in (1,-1)]:
        w=word[k]
        bits[k,slope]=[sum((w[add(i,j)]<0)<<t for t,j in enumerate(range(n) if slope==1 else rev))
                       for i in range(n)]
    values=[]
    lower=(1<<n)-1
    for i in range(4):
        data=[form(i,j,trans) for j in range(4)]
        for r in range(n):
            row=0
            for j,(k,s,x,y) in enumerate(data):
                z=bits[k,y][r if x==1 else rev[r]]
                row|=(z if s>0 else z^lower)<<(n*j)
            values.append(row)
    return values


def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))


def one(group,total,trans,full):
    n=group['q']
    extra=total-4*n
    word,add,neg=restore(group)
    hist=Counter()
    for t in range(1,n):
        shift=[add(j,neg(t) if trans else t) for j in range(n)]
        hist[sum(x[j]*x[k] for x in word for j,k in enumerate(shift))]+=1
    assert [list(t) for t in sorted(hist.items())]==group["correlations"]
    # In a GS block the four diagonal Gram blocks have this distribution,
    # and the six upper off-diagonal blocks vanish.
    expected=Counter({0:6*n*n})
    for x,y in hist.items():
        assert (x+extra)%512==0
        expected[x+extra]+=2*n*y
    if not full:return expected,None
    a=rows(group,word,add,neg,trans)
    actual=Counter()
    for i,x in enumerate(a):
        for j in range(i):
            s=4*n-2*(x^a[j]).bit_count()
            actual[s+extra*(i//n==j//n)]+=1
    assert actual==expected
    return actual,a


def side(doc,name,full):
    n=doc['order']
    trans=name=='columns'
    types=doc['groups']
    ids=[i for i,g in enumerate(types) for _ in range(g['copies'])]
    assert 4*sum(types[i]['q'] for i in ids)==n
    fixed=[[form(i,j,trans)[1] for j in range(4)] for i in range(4)]
    assert [[dot(x,y) for y in fixed] for x in fixed]==[[4*(i==j) for j in range(4)] for i in range(4)]
    data=[one(g,n,trans,full) for g in types]
    sums=[lines(g,trans) for g in types]
    hist=Counter()
    offset=0
    digest=sha256()
    for j,i in enumerate(ids):
        size=types[i]['q']
        local,part=data[i]
        hist.update(local)
        for k in ids[:j]:
            other=types[k]['q']
            for r in range(4):
                for s in range(4):
                    x=dot(sums[i][r],fixed[s])+dot(fixed[r],sums[k][s])
                    x+=(r==s)*(n-4*size-4*other)
                    assert x%512==0
                    hist[x]+=size*other
        if full:
            outside=[0]*4
            shift=0
            for t,k in enumerate(ids):
                length=types[k]['q']
                if t!=j:
                    for r in range(4):
                        for s in range(4):
                            if fixed[r][s]<0:outside[r]|=((1<<length)-1)<<(shift+s*length)
                shift+=4*length
            assert shift==n
            for h,v in enumerate(part):
                x=outside[h//size]|(v<<offset)
                assert 0<=x<1<<n
                digest.update(x.to_bytes((n+7)//8,'little'))
        offset+=4*size
    result=doc['full_matrix']
    if full:assert digest.hexdigest()==result['sha256_packed_'+name]
    assert offset==n and sum(hist.values())==n*(n-1)//2
    assert result[name]==dict(diagonal=n,pairs_checked=n*(n-1)//2,gcd=gcd(*hist),
                              off_diagonal=[list(t) for t in sorted(hist.items())],
                              bad_pairs_mod512=0,mod512=True)
    return hist


def check(path,n,full=True):
    doc=json.loads(path.read_bytes())
    assert n==doc['order']==doc['full_matrix']['order'] and doc['status']=='PROVED' and doc['modulus']==512
    return {k:side(doc,k,full) for k in ("rows","columns")}


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    ap=ArgumentParser()
    ap.add_argument('orders',type=int,nargs='*')
    ap.add_argument('--records',type=Path,default=Path('results'))
    args=ap.parse_args()
    found=sorted(args.records.glob('multigroup_*_verified_20261218.json'))
    files={int(t.name.split('_')[1]):t for t in found}
    assert files
    for n in args.orders or sorted(files):
        print(n,check(files[n],n),flush=True)
