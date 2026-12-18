"""Standard library only. Run from the directory containing results/ and tools/."""
import json
from hashlib import sha256
from math import gcd
from pathlib import Path
from verify_multigroup import check
from verify_breakthroughs import DATA, gram, words, verify_file

ROOT=Path('results')
SIDES=('rows','columns')
NEW=(5276,6476,7148,8108,10748,13228,26612)

def verify_seven(proofs=None):
    out={}
    for n in NEW:
        prefix='cyclo' if n in (7148,10748) else 'multigroup'
        path=ROOT/f'{prefix}_{n}_verified_20261218.json'
        doc=json.loads(path.read_bytes())
        assert doc['order']==n and doc['modulus']==512 and doc['status']=='PROVED'
        assert doc['full_matrix']['order']==n
        if proofs:
            item=proofs[n]
            assert item['status']=='verified_mod512_two_sided' and Path(item['source'])==path
        if n in (7148,10748):
            b,p,g,d,masks=DATA[n]
            assert b==1 and (p,g,d,tuple(masks))==(doc['prime'],doc['generator'],doc['index'],tuple(doc['masks']))
            assert [p-2*x.bit_count() for x in words(n)]==doc['sums']
            h={}
            for side in SIDES:
                h[side]=gram(words(n),n//4,side=='columns',False)
                verify_file(n,side,h[side],ROOT)
        else:
            h=check(path,n)
        data=json.loads(path.read_bytes())['full_matrix']
        if proofs:assert data['sha256_packed_rows']==item['matrix_sha256']
        result={'certificate':path.as_posix(),'sha256':sha256(path.read_bytes()).hexdigest()}
        for side in SIDES:
            hist=h[side]
            assert sum(hist.values())==n*(n-1)//2 and gcd(*hist)%512==0
            if proofs:assert gcd(*hist)==int(item[side+'_gcd'])
            assert all(v%512==0 for v in hist) and data[side]['mod512']
            result[side]=dict(pairs=sum(hist.values()),gcd=gcd(*hist),bad_pairs=0,
                              packed_sha256=data['sha256_packed_'+side])
        out[str(n)]=result
        print(n,'both sides and both hashes OK',flush=True)
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=verify_seven()
    for side in SIDES:
        total=sum(v[side]['pairs'] for v in data.values())
        assert total==592614378
        print(side,total,'pairs, no failures modulo 512')
