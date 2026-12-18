"""Recompute every shift of the C10 x F3/F131 witness cores.
No import of a search program, no use of the compressed PAF formulas.
"""
from pathlib import Path
from collections import Counter
from hashlib import sha256
import json

ROOT=Path('results')
RAW=ROOT/'core_5276_width36_20261218.jsonl'

def pack(u,v,a,q):
    squares={pow(x,2,q) for x in range(1,q)}
    bits=[]
    for line,m,b in zip(u,v,a,strict=True):
        assert len(line)==len(m)==len(b)==10
        word=[]
        for w,r,t in zip(line,m,b,strict=True):
            x=w-2*r
            assert abs(r)+abs(t)==1 and abs(x)==1
            signs=[x]+[r+(t if y in squares else -t) for y in range(1,q)]
            assert set(signs)<={1,-1}
            word.append(sum((s<0)<<k for k,s in enumerate(signs)))
        bits.append(word)
    assert len(bits)==4
    return bits

def check(bits,q,side):
    rows=[sum(w<<(q*k) for k,w in enumerate(b)) for b in bits]
    mask=(1<<(q*10))-1
    hist=Counter()
    for c in range(q):
        j=(c*side)%q
        L=sum(((1<<j)-1)<<(q*k) for k in range(10))
        shifted=[((r<<j)&(mask^L))|((r>>(q-j))&L) for r in rows]
        for t in range(10):
            k=q*((t*side)%10)
            val=40*q-2*sum((r^(((s<<k)&mask)|(s>>(10*q-k)))).bit_count()
                           for r,s in zip(rows,shifted))
            target=40*q if c==t==0 else (4 if t else -36)
            assert (val-target)%512==0
            if q==3:assert val==target
            hist[(val-target)//512]+=1
    return hist

def main():
    raw=RAW.read_bytes()
    records=list(map(json.loads,raw.splitlines()))
    assert len(records)==157 and all(r['witnesses'] and r['rep']==i for i,r in enumerate(records))
    out=dict(source=RAW.name,sha256=sha256(raw).hexdigest(),profiles=len(records),
             order=5276,scope='core_only',border='OPEN')
    weights=Counter()
    for r in records:
        for k,w in r['witnesses'].items():
            assert sum(abs(x) for b in w['v'] for x in b)==int(k)
            weights[k]+=1
    out.update(weights=dict(weights),cores=sum(weights.values()))
    for q in [3,131]:
        item={}
        for direction,name in [(1,'rows'),(-1,'columns')]:
            h=Counter()
            for r in records:
                for w in r['witnesses'].values():
                    h.update(check(pack(r['U'],w['v'],w['a'],q),q,direction))
            assert sum(h.values())==out['cores']*10*q
            item[name]=dict(lags=sum(h.values()),residuals_over_512=dict(sorted(h.items())))
        out[str(q)]=item
    (ROOT/'core_5276_shift_audit_20261218.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(out))

if __name__=='__main__':
    if not __debug__:raise RuntimeError("requires assertions")
    main()
