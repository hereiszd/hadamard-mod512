"""Portable verifier for the explicit modular matrices discovered on 17-18 Dec 2026.
Standard Python 3.10+. No downloads, project imports, search tables, or NumPy.
Runs both block Gram checks. --records results also rebuilds both bit streams
and checks the saved SHA-256 hashes and the two all-pairs histograms.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd,isqrt
from pathlib import Path


# order -> (number of layers, prime, primitive root, index, four masks)
DATA={
    3452:(2,431,7,10,(2060356,785680,191318,187598)),
    5308:(1,1327,3,26,(91050884,67010172,53143758,7841782)),
    5948:(2,743,5,14,(1073088000,30786478,13426612,5438956)),
    6652:(6,277,5,4,(345833935,86519287,293788223,56497950)),
    7148:(1,1787,2,38,(8657309788,70133000288,272662717406,422352593760)),
    7484:(1,1871,14,34,(29913248702,16940275146,18331230416,29647401808)),
    8684:(13,167,5,2,(534457377677,464009859459,539257150848,122252956592)),
    9004:(1,2251,7,18,(100612,507594,254472,76270)),
    9596:(1,2399,11,22,(1326,5499188,776648,717490)),
    10708:(12,223,3,2,(4535490422,57660592177,58094722625,65203278985)),
    10748:(1,2687,5,34,(11808469978,21071855438,34082765252,28778903216)),
    11068:(6,461,2,4,(11224983,717363901,594057629,197307151)),
    11548:(1,2887,5,26,(131408,57304414,42477568,3371462)),
    11652:(3,971,6,10,(1258,358399,511,1687)),
    11756:(1,2939,2,26,(4341896,19882192,77483400,49725374)),
    12756:(3,1063,3,18,(144115168336870700,144115107076104118,8356,376510)),
    13236:(3,1103,5,38,(446102989478,166153499473114484112975738609461674,
                        166153499472812252658072502546989962,166153499472812252658072635653594224)),
    15796:(11,359,7,2,(3966937966,2741614374,5038752926,2459248875)),
    17396:(4,1087,3,6,(9906422,142947309,26043005,35857279)),
    17796:(3,1483,2,6,(66134,44676,42715,37451)),
    19956:(3,1663,3,6,(70954,78621,68305,2040)),
    20684:(1,5171,2,22,(33294,6400082,4037074,2023130)),
    23036:(13,443,2,2,(58219556933,78133857676,497110704240,496987759104)),
    29692:(13,571,3,2,(68240134086,365731498152,512498445052,274216271836)),
}
PATCH={
    284:(67,107,(0,58,58,154)),
    300:(7,439,(58,58,58,510)),
    380:(7,439,(58,58,154,510)),
}
GS=((1,-2,-3,-4),(2,1,-4,3),(3,4,1,-2),(4,-3,2,1))
K=tuple(tuple(2*int(i==j)-1 for j in range(4)) for i in range(4))
E=((1,1,1,1),(1,-1,1,-1),(1,-1,-1,1),(1,1,-1,-1))
F=((1,1,1,1),(-1,1,1,-1),(-1,-1,1,1),(-1,1,-1,1))


def prime(p):
    return p>=2 and all(p%j for j in range(2,isqrt(p)+1))


def bits(signs):
    return sum(1<<i for i,a in enumerate(signs) if a<0)


def words(n):
    b,q,g,d,masks=DATA[n]
    assert prime(q) and gcd(b,q)==1 and (q-1)%d==0
    assert n==4*b*q+4*(b%2==0)
    label={pow(g,i,q):1+i%d for i in range(q-1)}
    assert set(label)==set(range(1,q))
    label[0]=0
    assert len(masks)==4 and all(0<=x<1<<(b*(d+1)) for x in masks)
    return tuple(sum(((x>>((t%b)*(d+1)+label[t%q]))&1)<<t for t in range(b*q)) for x in masks)


def patch(a):
    p,q,masks=PATCH[a]
    assert prime(p) and prime(q) and p!=q and p*q%512==1
    def char(x,r):
        return 0 if x%r==0 else 1 if pow(x,(r-1)//2,r)==1 else 2
    labels=[3*char(t,p)+char(t,q) for t in range(p*q)]
    return tuple(sum(((x>>j)&1)<<i for i,j in enumerate(labels)) for x in masks)


def rotate(w,k,m):
    k%=m
    return ((w<<k)&((1<<m)-1))|(w>>(m-k))


def reverse(w,m):
    return (w&1)+sum(1<<(m-i) for i in range(1,m) if w>>i&1)


def tr(a):
    return tuple(zip(*a))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def block(r,s,transpose):
    # Output (word, sign, row slope, column slope).
    z=GS[s][r] if transpose else GS[r][s]
    t=1 if r*s else -1
    a,b=(-1,1) if r==s else (t,t)
    return abs(z)-1,1 if z>0 else -1,(b if transpose else a),(a if transpose else b)


def gram(w,m,transpose,border,residue=None):
    # Compare two rows with indices i,j in their own blocks. In block column
    # k the arguments are a*i+b*x, c*j+d*x. Substitute u=a*i+b*x.
    # The second argument is d*b*u+c*(j-a*b*c*d*i). Accumulate by slope.
    @lru_cache(None)
    def corr(i,j,mu):
        x=w[i] if mu==1 else reverse(w[i],m)
        return [m-2*(x^rotate(w[j],-t,m)).bit_count() for t in range(m)]
    n=4*m+4*border
    top,right,left=(tr(K),tr(F),tr(E)) if transpose else (K,E,F)
    S=[m-2*x.bit_count() for x in w]
    if border:
        assert S==[2,0,0,0]
        for i in range(4):
            for j in range(4):
                assert dot(top[i],top[j])+m*dot(right[i],right[j])==n*(i==j)
                line=[(lambda l,s,a,b:s*S[l])(*block(j,k,transpose)) for k in range(4)]
                assert dot(top[i],left[j])+dot(right[i],line)==0
    hist=Counter()
    for i in range(4):
        for j in range(i,4):
            values={}
            for k in range(4):
                x,s,a,b=block(i,k,transpose)
                y,t,c,d=block(j,k,transpose)
                v=values.setdefault(-a*b*c*d,[0]*m)
                h=corr(x,y,b*d)
                for z in range(m):v[z]+=s*t*h[c*z]
            extra=dot(left[i],left[j]) if border else 0
            if i!=j:
                assert all(len(set(v))==1 for v in values.values())
                assert sum(v[0] for v in values.values())+extra==0
            else:
                assert set(values)=={-1}
                v=[x+extra for x in values[-1]]
                assert v[0]==n
                if residue is None:
                    assert all(x%512==0 for x in v[1:])
                else:
                    assert all((x+residue-4)%512==0 for x in v[1:])
                hist.update(v[1:])
    pairs=Counter()
    for x,c in hist.items():
        assert m*c%2==0
        pairs[x]=m*c//2
    pairs[0]+=n*(n-1)//2-sum(pairs.values())
    corr.cache_clear()
    return pairs


def packed_block(w,m,transpose):
    rev=tuple(reverse(x,m) for x in w)
    for r in range(4):
        info=[block(r,j,transpose) for j in range(4)]
        for i in range(m):
            v=0
            for j,(k,s,a,b) in enumerate(info):
                t=rotate(w[k] if b==1 else rev[k],-a*b*i,m)
                if s<0:t^=(1<<m)-1
                v|=t<<(j*m)
            yield v


WALSH_MASKS=(9824442317486,6168627477429,1129715990793,10198757957057)
K12="319 f4a ba3 bfc 2d2 e71 957 5fb 26f e9f 83a 736"
E12="55c9 5ac6 533c 5c33 3566 3a69 3393 3c9c 6655 66aa 695a 69a5"
FT12="5a53 5aac 5569 5596 363a 36c5 3935 39ca 6c5c 6ca3 6366 6399"


def walsh_frame():
    def decode(rows):
        return tuple(tuple(1-2*int(c) for c in bin(int("1"+w,16))[3:]) for w in rows.split())
    return decode(K12),decode(E12),tr(decode(FT12))


def walsh_words():
    q=271
    ell={pow(6,i,q):1+i%10 for i in range(q-1)}
    ell[0]=0
    assert prime(q) and len(ell)==q
    return tuple(tuple(bits(1-2*((mask>>(11*t+ell[x]))&1) for x in range(q))
                       for t in range(4)) for mask in WALSH_MASKS)


def walsh_packed(transpose):
    q=271
    k,e,f=walsh_frame()
    w=walsh_words()
    if transpose:k,e,f=tr(k),tr(f),tr(e)
    fill=(1<<q)-1
    rev=tuple(tuple(reverse(u,q) for u in row) for row in w)
    for line,row in zip(k,e):
        yield bits(line)|sum(fill<<(12+j*q) for j,v in enumerate(row) if v<0)
    for i in range(4):
        for t in range(4):
            for x in range(q):
                z=bits(f[4*i+t])
                for j in range(4):
                    l,sg,a,b=block(i,j,transpose)
                    if l:sg=-sg
                    for u in range(4):
                        y=(w if b==1 else rev)[l][t^u]
                        h=rotate(y,-a*b*x,q)
                        z|=(h if sg>0 else h^fill)<<(12+q*(4*j+u))
                yield z


def walsh_gram(side):
    a=list(walsh_packed(side=="columns"))
    n=4348
    assert len(a)==n and 0<=min(a)<=max(a)<1<<n
    h=Counter()
    for i,x in enumerate(a):
        for j in range(i):
            h[n-2*(x^a[j]).bit_count()]+=1
    assert h=={0:7108938,512:2341440}
    return h


WIDE6_MASKS=(888028060, 383084148, 362552980, 663112373)
K20="c8820 cb4ef 71ea6 bdda9 6dc5a 6e3aa 9929a 96e6a 0488f 074b0 e2e99 ded96 c5bf3 3a8f3 0bf03 f7003 afac4 539c8 5c6c1 a05c2"
E20="6ac64e 4e52f1 6938cb 4da719 59ccb2 35ca69 587b2c 34769a 67499c 2e6d23 64bc74 2d93a6 7326a5 729b13 1f2a56 1e9c8d 3aa1f8 395555 54e1c7 57156a"
FT20="6b8d34 4c79a6 68e4d3 4f169a 5b21cd 3691d6 58da5c 356c9c 674a47 2e6378 64b70d 2d98e9 3a5d0b 393666 1ec6a5 1dab13 71c3aa 723ab1 56ac6a 555571"


def wide6_frame():
    def decode(rows):
        return tuple(tuple(1-2*int(c) for c in bin(int("1"+w,16))[3:]) for w in rows.split())
    return decode(K20),decode(E20),tr(decode(FT20))


def wide6_words():
    q=349
    ell={pow(2,i,q):1+i%4 for i in range(q-1)}
    ell[0]=0
    assert prime(q) and len(ell)==q
    return tuple(tuple(bits(1-2*((mask>>(5*t+ell[x]))&1) for x in range(q))
                       for t in range(6)) for mask in WIDE6_MASKS)


def wide6_packed(transpose):
    q=349
    k,e,f=wide6_frame()
    w=wide6_words()
    if transpose:k,e,f=tr(k),tr(f),tr(e)
    fill=(1<<q)-1
    rev=tuple(tuple(reverse(u,q) for u in row) for row in w)
    for line,row in zip(k,e):
        yield bits(line)|sum(fill<<(20+j*q) for j,v in enumerate(row) if v<0)
    for i in range(4):
        for t in range(6):
            for x in range(q):
                z=bits(f[6*i+t])
                for j in range(4):
                    l,sg,a,b=block(i,j,transpose)
                    if l:sg=-sg
                    for u in range(6):
                        y=(w if b==1 else rev)[l][(a*t+b*u)%6]
                        h=rotate(y,-a*b*x,q)
                        z|=(h if sg>0 else h^fill)<<(20+q*(6*j+u))
                yield z


def wide6_gram(side):
    a=list(wide6_packed(side=="columns"))
    n=8396
    assert len(a)==n and 0<=min(a)<=max(a)<1<<n
    h=Counter()
    for i,x in enumerate(a):
        for j in range(i):
            h[n-2*(x^a[j]).bit_count()]+=1
    assert h=={0:26497666,512:8744544}
    return h


def packed(n,transpose):
    if n==8396:
        yield from wide6_packed(transpose)
        return
    if n==4348:
        yield from walsh_packed(transpose)
        return
    if n==21292:
        p,m=3073,2251
        old=list(packed(9004,transpose))
        def outside(w):
            return sum(((w>>(i*m+1))&((1<<(m-1))-1))<<(i*(m-1)) for i in range(4))
        def corner(w):
            return sum(((w>>(i*m))&1)<<i for i in range(4))
        for r,t in enumerate(packed_block(patch(300),p,transpose)):
            yield t|(outside(old[r//p*m])<<(4*p))
        run=(1<<p)-1
        for r,t in enumerate(old):
            if r%m:
                yield (outside(t)<<(4*p))|sum(run<<(i*p) for i in range(4) if corner(t)>>i&1)
        return
    b,q,*_=DATA[n]
    m=b*q
    w=words(n)
    if b%2:
        yield from packed_block(w,m,transpose)
        return
    top,right,left=(tr(K),tr(F),tr(E)) if transpose else (K,E,F)
    for i in range(4):
        yield bits(top[i])|sum(((1<<m)-1)<<(4+j*m) for j,x in enumerate(right[i]) if x<0)
    for i,row in enumerate(packed_block(w,m,transpose)):
        yield bits(left[i//m])|(row<<4)


def expanded_gram(transpose):
    # Classify each unexpanded row (column) by its GS block and the four
    # signs in the origin positions. For distinct old rows the inner
    # product is 1024 in the same GS block, 0 in different blocks.
    p,m=3073,2251
    ctr=Counter()
    corner=[]
    for i,row in enumerate(packed(9004,transpose)):
        x=tuple(1-2*((row>>(j*m))&1) for j in range(4))
        if i%m:ctr[i//m,x]+=1
        else:corner.append(x)
    hist=Counter()
    # Pairs inside the expanded part.
    for k,v in gram(patch(300),p,transpose,False,300).items():
        hist[k if k==0 else k+9004-4]+=v
    assert hist[0]==6*p*p  # the patch has no zero within-block lag
    S=[p-2*w.bit_count() for w in patch(300)]
    for j in range(4):
        diff=[]
        for k in range(4):
            w,s,_,_=block(j,k,transpose)
            diff.append(s*S[w]-corner[j][k])
        for (i,x),a in ctr.items():
            hist[1024*(i==j)+dot(x,diff)]+=p*a
    types=sorted(ctr)
    for t,(i,x) in enumerate(types):
        a=ctr[i,x]
        for j,y in types[:t+1]:
            b=ctr[j,y]
            count=a*b if (i,x)!=(j,y) else a*(a-1)//2
            if count:hist[1024*(i==j)+(p-1)*dot(x,y)]+=count
    assert sum(hist.values())==21292*21291//2 and all(k%512==0 for k in hist)
    return hist


def verify_file(n,side,hist,records):
    if n==21292:prefix="extend_9004_21292_"
    elif n in (8684,23036):prefix=f"short_legendre_{n}_verified_"
    elif n==8396:prefix="wide_six_8396_verified_"
    elif n==4348:prefix="walsh_4348_verified_"
    else:prefix={1:"cyclo_",3:"three_core_",11:"sparse_fibres_",13:"symmetric_fibres_"}.get(DATA[n][0],"border_")+str(n)+"_verified_"
    f,=records.glob(prefix+"2026121[78].json")
    doc=json.loads(f.read_bytes())
    full=doc["full_matrix"]
    assert n==doc["order"]==full["order"]
    if n!=21292:
        assert tuple(doc["masks"])==(WIDE6_MASKS if n==8396 else WALSH_MASKS if n==4348 else DATA[n][-1])
    digest=sha256()
    count=0
    for w in packed(n,side=="columns"):
        assert 0<=w<1<<n
        digest.update(w.to_bytes((n+7)//8,"little"))
        count+=1
    assert count==n and digest.hexdigest()==full["sha256_packed_"+side]
    saved=full[side]
    assert saved["diagonal"]==n and saved["pairs_checked"]==n*(n-1)//2
    assert saved["bad_pairs_mod512"]==0 and saved["mod512"]
    assert saved["off_diagonal"]==[list(x) for x in sorted(hist.items())]
    assert saved["gcd"]==gcd(*hist)


MASK316=(693674,510720,1222528,728704)


def patch316():
    def labels(q,d):
        assert prime(q) and (q-1)%d==0
        for base in range(2,q):
            a={pow(base,k,q):1+k%d for k in range(q-1)}
            if len(a)==q-1:
                a[0]=0
                return a
    a,b=labels(7,2),labels(439,6)
    lab=[7*a[i%7]+b[i%439] for i in range(3073)]
    v=tuple(sum(((x>>j)&1)<<i for i,j in enumerate(lab)) for x in MASK316)
    assert all(3073-2*x.bit_count()==1 and not x&1 for x in v)
    return v


@lru_cache(maxsize=1)
def seed2876(path):
    # The known unfiltered, one-bit indexed PNG uses MSB-first palette indices.
    import zlib
    raw=path.read_bytes()
    assert sha256(raw).hexdigest()=="7342b2f51d456b439a47ce9e1956cd537f0d63b9fe452e6a214669e18400cddb"
    assert raw[16:29].hex()=="00000b3c00000b3c0103000000"
    i,data=8,bytearray()
    while i<len(raw):
        n=int.from_bytes(raw[i:i+4],"big")
        if raw[i+4:i+8]==b"IDAT":data.extend(raw[i+8:i+8+n])
        i+=n+12
    rows=zlib.decompress(data)
    assert len(rows)==2876*361 and not any(rows[::361])
    table=bytes(int(f"{j:08b}"[::-1],2) for j in range(256))
    data=b"".join(rows[i+1:i+361].translate(table) for i in range(0,len(rows),361))
    assert sha256(data).hexdigest()=="3888b1d05a89d81235853c1cb33948385904ad1c79ec9fc60890b69b6cd52705"
    old=[int.from_bytes(data[i:i+360],"little") for i in range(0,len(data),360)]
    c=[14,17,2,16]
    def order(x):
        # Move the selected columns to the front and flip them.
        return (15^sum(((x>>j)&1)<<i for i,j in enumerate(c)))|((x&3)<<4)|(((x>>3)&2047)<<6)|(((x>>15)&1)<<17)|((x>>18)<<18)
    v=[order(x) for x in old]
    assert all(v[i]&15==bits(1 if x>0 else -1 for x in GS[i]) for i in range(4))
    assert max(v)<1<<2876
    # Transpose by iterating through negative entries.
    trans=[0]*2876
    for i,x in enumerate(v):
        y=1<<i
        while x:
            k=x&-x
            trans[k.bit_length()-1]|=y
            x-=k
    return v,trans


def check316(records=None):
    w=patch316()
    for transpose,side in enumerate(("rows","columns")):
        hist=gram(w,3073,transpose,False,316)
        assert hist[0]==6*3073**2
        if records is None:continue
        root=records.parent
        old=seed2876(root/"data/sources/math74/Hadamard_2876.png")[transpose]
        assert all((x^y).bit_count()==1438 for i,x in enumerate(old) for y in old[:i])
        n,p,s=15164,3073,2876
        fs=Counter()
        for k,v in hist.items():fs[k+s-4 if k else 0]+=v
        fs[0]+=4*p*(s-4)
        kinds=Counter(x&15 for x in old[4:])
        for x,a in kinds.items():
            for y,b in kinds.items():
                if x<y:continue
                count=a*b if x!=y else a*(a-1)//2
                if count:fs[(p-1)*(4-2*(x^y).bit_count())]+=count
        assert sum(fs.values())==n*(n-1)//2 and all(x%512==0 for x in fs)
        dig=sha256()
        for j,x in enumerate(packed_block(w,p,transpose)):
            dig.update((x|((old[j//p]>>4)<<(4*p))).to_bytes((n+7)//8,"little"))
        for x in old[4:]:
            front=sum(((1<<p)-1)<<(i*p) for i in range(4) if x>>i&1)
            dig.update((front|((x>>4)<<(4*p))).to_bytes((n+7)//8,"little"))
        doc=json.loads((records/"extend_2876_15164_20261218.json").read_bytes())
        assert tuple(doc["masks"])==MASK316 and doc["order"]==n
        full=doc["full_matrix"]
        assert full["sha256_packed_"+side]==dig.hexdigest()
        assert full[side]==dict(diagonal=n,pairs_checked=n*(n-1)//2,gcd=gcd(*fs),
                               off_diagonal=[list(t) for t in sorted(fs.items())],
                               bad_pairs_mod512=0,mod512=True)
        print(n,side,sorted(fs.items()),flush=True)


def run(records):
    check316(records)
    for side in ("rows","columns"):
        hist=wide6_gram(side)
        if records:verify_file(8396,side,hist,records)
        print(8396,side,sorted(hist.items()),flush=True)
        hist=walsh_gram(side)
        if records:verify_file(4348,side,hist,records)
        print(4348,side,sorted(hist.items()),flush=True)
    for n,(b,q,*_) in sorted(DATA.items()):
        w=words(n)
        for side in ("rows","columns"):
            hist=gram(w,b*q,side=="columns",b%2==0)
            if records:verify_file(n,side,hist,records)
            print(n,side,sorted(hist.items()),flush=True)
    for a,(p,q,_) in PATCH.items():
        m=p*q
        w=patch(a)
        assert not any(x&1 for x in w)
        S=[m-2*x.bit_count() for x in w]
        # With a GS origin corner, each row and column of the line-sum
        # difference is divisible by 256 with even coefficient sum.
        assert all((x-1)%256==0 for x in S) and (sum(S)-4)%512==0
        for side in ("rows","columns"):
            gram(w,m,side=="columns",False,a)
            print("corner",a,side,"step",4*(m-1),flush=True)
    assert 9004%512==300 and 9004+4*(7*439-1)==21292
    assert not any(x&1 for x in words(9004))
    for side in ("rows","columns"):
        hist=expanded_gram(side=="columns")
        if records:verify_file(21292,side,hist,records)
        print(21292,side,sorted(hist.items()),flush=True)


if __name__=="__main__":
    if not __debug__:raise RuntimeError("run without -O")
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--records",type=Path)
    run(ap.parse_args().records)
