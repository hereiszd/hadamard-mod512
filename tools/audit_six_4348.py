"""Independent finite obstruction on C6 x F_181 with quartic classes.
Requires only standard Python. No stored search tables are read.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import product
import json
from math import cos,pi
from pathlib import Path

Q,H,N=181,45,4348
K=tuple(tuple(2*int(i==j)-1 for j in range(4)) for i in range(4))
E=((1,1,1,1),(1,-1,1,-1),(1,-1,-1,1),(1,1,-1,-1))
F=((1,1,1,1),(-1,1,1,-1),(-1,-1,1,1),(-1,1,-1,1))


def totals():
    groups=[]
    for target in (2,0):
        groups.append({s+2*H*t:(s,t) for s in range(-6,7,2) for t in range(-12,13)
                       if (s+2*H*t-target)%128==0})
    cases=[set(),set()]
    counts=[0,0]
    for a,b,c,d in product(groups[0],groups[1],groups[1],groups[1]):
        w=((a,-b,-c,-d),(b,a,-d,c),(c,d,a,-b),(d,-c,b,a))
        rows=all(sum(K[i][j]*F[k][j]+E[i][j]*w[k][j] for j in range(4))%512==0
                 for i in range(4) for k in range(4))
        cols=all(sum(K[j][i]*E[j][k]+F[j][i]*w[j][k] for j in range(4))%512==0
                 for i in range(4) for k in range(4))
        for l,r in enumerate((rows,cols)):
            if r:
                counts[l]+=1
                assert abs(b)==abs(c)==abs(d)
                cases[l].add((a,abs(b)))
    assert cases[0]==cases[1]=={(-894,896),(2,0),(898,896)}
    return counts,[(a,b,groups[0][a],groups[1][b]) for a,b in sorted(cases[0])]


def autoc(z,k):
    return sum(x*y for x,y in zip(z,z[k:]+z[:k]))


def alt(z):
    return sum(z[::2])-sum(z[1::2])


def words(S,U):
    # Per compressed signature take the smallest possible alternating lower bound.
    z={}
    vec=[v for v in product(range(-2,3),repeat=6) if sum(v)==U]
    for s in product((1,-1),repeat=6):
        if sum(s)!=S:continue
        c=tuple(autoc(s,i) for i in (1,2,3))
        for v in vec:
            u=tuple(x+2*H*y for x,y in zip(s,v))
            a,b=divmod(alt(v),4)
            cost=Q*(alt(s)**2+4*H*((4-b)*a*a+b*(a+1)**2))-alt(u)**2
            t=tuple(autoc(u,i) for i in range(4))+c
            z[t]=min(z.get(t,cost),cost)
    return [k+(v,) for k,v in sorted(z.items())]


def signature_table(first,other):
    # T0 - 20q - 4 = 0 mod 1024h. T1 and T2 = -4q mod 512.
    centre={}
    for a in range(-24,25,4):
        for u in range(-96,97,4):
            r=a+H*u+4
            if r%512==0:
                assert a not in centre
                centre[a]=r//512
    def key(a,b,c):
        return ((a%(1024*H))*512+b%512)*512+c%512
    pairs=defaultdict(list)
    for i,x in enumerate(other):
        for j in range(i+1):
            y=other[j]
            k=key(x[0]+y[0],x[1]+y[1],x[2]+y[2])
            pairs[k].append(i*len(other)+j)
    counts=Counter()
    out={}
    for x in first:
        for j,y in enumerate(other):
            k=key(20*Q+4-x[0]-y[0],-4*Q-x[1]-y[1],-4*Q-x[2]-y[2])
            for idx in pairs.get(k,()):
                l,m=divmod(idx,len(other))
                if j>m:continue
                counts['paired']+=1
                z,w=other[l],other[m]
                v=tuple(a+b+c+d for a,b,c,d in zip(x,y,z,w))
                if any(i not in centre for i in v[4:7]):continue
                e=(0,)+tuple(centre[i] for i in v[4:7])
                r=tuple(t+4*Q-N*(i==0)-512*e[i] for i,t in enumerate(v[:4]))
                if any(t%(512*H) for t in r) or r[3]%(1024*H):continue
                B=tuple(t//(512*H) for t in r)
                assert B[0]%2==0
                counts['centres']+=1
                sig=(v[:4],v[4:7],e,B)
                out[sig]=min(out.get(sig,v[7]),v[7])
    return dict(counts),out


def restricted_test():
    # C3 consists of layers 0,2,4. Relabel the exceptional quartic class to <2^4>.
    assert len({pow(2,k,Q) for k in range(Q-1)})==Q-1
    cc={pow(2,4*k,Q) for k in range(H)}
    v=[[round(256*cos(2*pi*(8*t/Q+s/3))) for t in range(Q)] for s in range(3)]
    for u in v:u[0]-=sum(u)
    assert all(sum(u)==0 for u in v)
    D=sum(sum(x*x for x in u) for u in v)
    off=sum(v[s][t]*v[(s+1)%3][(t+y)%Q] for s in range(3) for t in range(Q) for y in cc)
    value=(N-512)*D-1024*off
    assert value<0
    return dict(norm=D,correlation=off,quadratic_form=value)


def eliminate(sig,low):
    T,S,e,B=sig
    assert B[0]==4 or B[0]>=14
    # Diagonal z=(x,y,x,y). PSD forces |x-y| sqrt(q) <= 2N/512 - B0/2.
    # For B0=4 a nonzero difference is even. For B0>=14 it is at least 1.
    min_diff=2 if B[0]==4 else 1
    assert Q*(512*min_diff)**2>(2*N-256*B[0])**2
    if B[0]%4:return 'diagonal_parity'
    cap=N-128*B[0]
    if cap<0:return 'diagonal_negative'
    if B[0]==4:
        assert e==(0,0,0,0) and B==(4,-1,-1,0)
        # Any z2 with sum -1 and norm squared >= 3 violates the variance bound.
        assert 16*cap**2<512**2*Q*(4*3-1)
        return dict(reason="C3",T=T,e=e,B=B,**restricted_test())
    # Each nonconstant integer column has 4*sum(z_j^2) - sum(z_j)^2 >= 3.
    assert 16*cap**2<512**2*Q*3
    if any(t%4 for t in B):return 'nonconstant'
    if any(abs(512*x-128*y)>cap for x,y in zip(e[1:],B[1:])):return 'entry_bound'
    r=(24*Q,)+tuple(512*k-4 for k in e[1:])
    upper=sum((Q*x-y)*c for x,y,c in zip(r,T,(1,-2,2,-1)))
    assert low>upper
    return dict(reason="alternating",T=T,e=e,B=B,minimum=low,available=upper)


def main():
    counts,lines=totals()
    data=dict(order=N,scope="K,E,F width four, C6 x F181, index four in each layer",
              line_patterns_rows=counts[0],line_patterns_columns=counts[1],families=[])
    for a,b,s,t in lines:
        x,y=words(*s),words(*t)
        count,table=signature_table(x,y)
        reasons=Counter()
        examples=[]
        for sig,v in sorted(table.items()):
            why=eliminate(sig,v)
            if isinstance(why,dict):
                examples.append(why)
                why=why["reason"]
            reasons[why]+=1
        r=dict(first=a,others_absolute=b,catalogue=[len(x),len(y)],counts=count,
               signatures=len(table),B0=sorted(Counter(k[3][0] for k in table).items()),
               exclusions=reasons,details=examples)
        print(r,flush=True)
        data["families"].append(r)
    data.update(rows_remaining=0,columns_remaining=0)
    return data


if __name__=="__main__":
    if not __debug__:raise RuntimeError("use standard Python without -O")
    ap=ArgumentParser()
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    path=Path("results/six_independent_4348_20261218.json")
    v=json.dumps(main(),indent=2)+"\n"
    if args.write:path.write_text(v,encoding="utf-8",newline="\n")
    elif path.read_bytes()!=v.encode():raise ValueError("different verification receipt")
