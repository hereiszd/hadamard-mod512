"""Audit the compact cyclic Goethals-Seidel certificates separately from the solver."""
from collections import Counter
from hashlib import sha256
from math import gcd
import json
import numpy as np

from search_2876 import coset_labels, words_for
from search_paley_two_rank4 import primitive_root
from reduction import prime_power

FILES = {n:f"cyclo_{n}_verified_20261217.json" for n in (5308,9004,9596,11548,11756,20684)}
FILES[7148]="cyclo_7148_verified_20261218.json"
FILES[7484]="cyclo_7484_verified_20261218.json"
FILES[10748]="cyclo_10748_verified_20261218.json"
THREE = {n:f"three_core_{n}_verified_20261218.json" for n in (11652,12756,13236,17796,19956)}
BORDERS = {3452:"border_3452_verified_20261217.json",
           **{n:f"border_{n}_verified_20261218.json" for n in (5948,6652,10708,11068,17396)}}


def audit_record(path,n,check_hash=False):
    r=json.loads(path.read_bytes())
    p,index=r["prime"],r["index"]
    full=r["full_matrix"]
    assert r["status"]=="PROVED" and r["modulus"]==512 and n==4*p==r["order"]==full["order"]
    assert prime_power(p)==(p,1) and primitive_root(p)==r["generator"]
    assert index>0 and (p-1)%index==0 and len(r["masks"])==4
    assert all(0<=m<2**(index+1) and m%2==0 for m in r["masks"])
    source=path.with_name(r["source"].split("/")[-1])
    row,=[item for item in map(json.loads,source.read_bytes().splitlines()) if item["status"]=="FOUND"]
    assert row["p"]==p and row.get("index",row.get("d"))==index and row["masks"]==r["masks"]
    labels=coset_labels(p,r["generator"],index)
    w=words_for(r["masks"],labels).astype(np.int8)
    assert w.sum(1).tolist()==r["sums"]
    hist=Counter(int(np.sum(w*np.roll(w,t,axis=1))) for t in range(1,p))
    assert not any(k%512 for k in hist)
    assert [[k,hist[k]] for k in sorted(hist)]==r["correlation_counts"]==row["autocorrelations"]
    assert sorted(hist)==r["off_zero_autocorrelations"]
    # Four equal diagonal Gram blocks; six zero off-block products.
    pairs=Counter({0:6*p*p})
    for k,count in hist.items():
        pairs[k]+=2*p*count
    expected=dict(diagonal=n,pairs_checked=n*(n-1)//2,off_diagonal=[[k,pairs[k]] for k in sorted(pairs)],
                  gcd=gcd(*pairs),bad_pairs_mod512=0,mod512=True)
    assert full["rows"]==full["columns"]==expected
    if check_hash:
        from build_controls import gos_array
        j=np.arange(p,dtype=np.int32)
        a=gos_array(w,(j[None,:]-j[:,None])%p,(-j)%p)
        for side,x in (("rows",a),("columns",a.T)):
            digest=sha256()
            for i in range(0,n,128):
                digest.update(np.packbits(x[i:i+128]<0,axis=1,bitorder="little").tobytes())
            assert digest.hexdigest()==full["sha256_packed_"+side]
    return dict(status="verified_mod512_two_sided",source=path.as_posix(),prime_power_q=p,
                construction=f"Goethals-Seidel over GF({p}), coset index {index}",
                rows_gcd=full["rows"]["gcd"],columns_gcd=full["columns"]["gcd"],
                matrix_sha256=full["sha256_packed_rows"])


def audit_three(path,n,check_hash=False):
    r=json.loads(path.read_bytes())
    q,d=r["prime"],r["index"]
    full=r["full_matrix"]
    b=r["layers"]
    assert n==r["order"]==full["order"]==4*b*q and r["modulus"]==512 and b%2 and gcd(b,q)==1
    assert q>3 and prime_power(q)==(q,1) and primitive_root(q)==r["generator"] and (q-1)%d==0
    src=path.with_name(r["source"].split("/")[-1])
    raw,=[a for a in map(json.loads,src.read_bytes().splitlines()) if a["status"]=="FOUND"]
    assert (raw["order"],raw["q"],raw["index"],raw["masks"])==(n,q,d,r["masks"])
    assert len(r["masks"])==4 and all(0<=v<1<<(b*(d+1)) for v in r["masks"])
    labels=coset_labels(q,r["generator"],d)
    w=words_for(r["masks"],np.concatenate([labels+k*(d+1) for k in range(b)])).reshape(4,b,q)
    assert w.sum((1,2)).tolist()==r["sums"]
    freq=Counter(int((w*np.roll(w,(a,x),axis=(1,2))).sum())
                 for a in range(b) for x in range(q) if a or x)
    assert [[k,freq[k]] for k in sorted(freq)]==r["correlation_counts"]==raw["paf"]
    assert all(k%512==0 for k in freq)
    p=b*q
    pairs=Counter({k:2*p*v for k,v in freq.items()})
    pairs[0]+=6*p*p
    expected=dict(diagonal=n,pairs_checked=n*(n-1)//2,off_diagonal=[[k,pairs[k]] for k in sorted(pairs)],
                  gcd=gcd(*pairs),bad_pairs_mod512=0,mod512=True)
    assert full["rows"]==full["columns"]==expected
    if check_hash and b!=3:
        from verify_breakthroughs import verify_file
        for side in ("rows","columns"):verify_file(n,side,pairs,path.parent)
    if check_hash and b==3:
        from build_controls import gos_array
        j=np.arange(p,dtype=np.int32)
        a=gos_array(w[:,j%b,j%q].astype(np.int8),(j[None,:]-j[:,None])%p,(-j)%p)
        for side,x in (("rows",a),("columns",a.T)):
            digest=sha256()
            for i in range(0,n,128):
                digest.update(np.packbits(x[i:i+128]<0,axis=1,bitorder="little").tobytes())
            assert digest.hexdigest()==full["sha256_packed_"+side]
    return dict(status="verified_mod512_two_sided",source=path.as_posix(),prime_power_q=q,
                construction=f"Goethals-Seidel over C{b} x GF({q}), coset index {d}",
                rows_gcd=full["rows"]["gcd"],columns_gcd=full["columns"]["gcd"],
                matrix_sha256=full["sha256_packed_rows"])


def audit_border(path,n,check_hash=False):
    from build_controls import gos_array
    from replay_border_cyclotomic import K,E,F,border_record
    r=json.loads(path.read_bytes())
    q,d=r["q"],r["index"]
    full=r["full_matrix"]
    layers=r.get("layers",2)
    m=layers*q
    assert gcd(layers,q)==1 and n==r["order"]==full["order"]==4*m+4 and r["modulus"]==512
    assert prime_power(q)==(q,1) and primitive_root(q)==r["generator"] and (q-1)%d==0
    src=path.with_name(r["source"].split("/")[-1])
    found=border_record(src)
    assert found.get("layers",2)==layers and found["order"]==n
    assert (found["q"],found["index"],found["masks"])==(q,d,r["masks"])
    assert len(r["masks"])==4 and all(0<=x<1<<(layers*(d+1)) for x in r["masks"])
    labels=coset_labels(q,r["generator"],d)
    indices=np.concatenate([labels.astype(np.int64)+j*(d+1) for j in range(layers)])
    words=words_for(r["masks"],indices).reshape(4,layers,q).astype(np.int8)
    assert words.sum((1,2)).tolist()==r["sums"] and (words.sum((1,2))%512).tolist()==[2,0,0,0]
    assert all(np.array_equal(x@x.T,4*np.eye(4)) for x in (K,E,F))
    assert np.array_equal(K@F.T,-2*E) and np.array_equal(K.T@E,-2*F.T)
    hist=Counter(int((words*np.roll(words,(a,b),axis=(1,2))).sum())
                 for a in range(layers) for b in range(q) if a or b)
    assert [[k,hist[k]] for k in sorted(hist)]==r["paf_counts"]
    assert sorted(hist)==found["paf"]
    assert all((k+4)%512==0 for k in hist)
    pairs=Counter({k+4:2*m*v for k,v in hist.items()})
    pairs[0]+=n*(n-1)//2-sum(pairs.values())
    expected=dict(diagonal=n,pairs_checked=n*(n-1)//2,off_diagonal=[[k,pairs[k]] for k in sorted(pairs)],
                  gcd=gcd(*pairs),bad_pairs_mod512=0,mod512=True)
    assert full["rows"]==full["columns"]==expected
    if check_hash:
        j=np.arange(m,dtype=np.int32)
        core=gos_array(words[:,j%layers,j%q],(j[None,:]-j[:,None])%m,(-j)%m)
        a=np.block([[K,np.repeat(E,m,1)],[np.repeat(F,m,0),core]])
        for side,x in (("rows",a),("columns",a.T)):
            assert sha256(np.packbits(x<0,axis=1,bitorder="little").tobytes()).hexdigest()==full["sha256_packed_"+side]
    return dict(status="verified_mod512_two_sided",source=path.as_posix(),prime_power_q=q,
                construction=f"width-four bordered Goethals-Seidel over C{layers} x GF({q}), coset index {d}",
                rows_gcd=full["rows"]["gcd"],columns_gcd=full["columns"]["gcd"],
                matrix_sha256=full["sha256_packed_rows"])


def audit_walsh(path,check_hash):
    # Reconstruct without any search/solver code. Validate both frame orientations
    # and all shifts using the sign convention of the 1916 public frame.
    from verify_breakthroughs import (WALSH_MASKS,walsh_words,walsh_frame,verify_file,
                                      E12,FT12,K12,rotate)
    from build_controls import gos_array
    from pathlib import Path
    r=json.loads(path.read_bytes())
    n,q=4348,271
    src=path.with_name(r["source"].split("/")[-1])
    t,=[x for x in map(json.loads,src.read_bytes().splitlines()) if x["status"]=="FOUND"]
    assert r["masks"]==t["masks"]==list(WALSH_MASKS)
    assert r["group"]==t["group"]==[2,2,q] and r["generator"]==6 and r["index"]==10
    assert n==r["order"]==t["order"]==r["full_matrix"]["order"] and r["modulus"]==512
    raw=Path("data/sources/wide_borders.json").read_bytes()
    assert sha256(raw).hexdigest()==r["frame_source_sha256"]==t["border_source_sha256"]
    frame,=[x for x in json.loads(raw)["frames"] if x["order"]==1916]
    assert frame["top_rows"]==E12.upper().split() and frame["left_columns"]==FT12.upper().split()
    assert [r["K"],r["E"],r["FT"]]==[s.split() for s in (K12,E12,FT12)]
    K,E,F=map(np.array,walsh_frame())
    C=np.kron(np.eye(4,dtype=int),np.ones((4,4),int))
    assert np.array_equal(K@K.T,12*np.eye(12)) and np.array_equal(K.T@K,12*np.eye(12))
    assert np.array_equal(E@E.T,16*np.eye(12)) and np.array_equal(F.T@F,16*np.eye(12))
    assert np.array_equal(E.T@E,16*np.eye(16)-4*C) and np.array_equal(F@F.T,16*np.eye(16)-4*C)
    w=walsh_words()
    z=np.array([[q-2*x.bit_count() for x in word] for word in w])
    assert z.tolist()==r["layer_sums"]==t["layer_sums"]
    i=np.arange(4)
    M=gos_array(z*np.array([1,-1,-1,-1])[:,None],i[:,None]^i[None,:],i)
    assert not (K@F.T+E@M.T).any() and not (K.T@E+F.T@M).any()
    assert (K@K.T+q*(E@E.T)==n*np.eye(12)).all() and (K.T@K+q*(F.T@F)==n*np.eye(12)).all()
    full=r["full_matrix"]
    for side,sg in (("rows",1),("columns",-1)):
        lag=Counter()
        hist=Counter()
        for u in range(4):
            for v in range(q):
                z=sum(q-2*(word[t]^rotate(word[t^u],sg*v,q)).bit_count() for word in w for t in range(4))
                if u==v==0:
                    assert z==n-12
                    continue
                lag[z]+=1
                assert z+16*(u==0)-4==512*(v!=0)
                hist[512*(v!=0)]+=8*q
        hist[0]+=n*(n-1)//2-sum(hist.values())
        assert r["correlations"][side]==[list(t) for t in sorted(lag.items())]
        assert full[side]==dict(diagonal=n,pairs_checked=n*(n-1)//2,off_diagonal=[list(t) for t in sorted(hist.items())],
                                gcd=gcd(*hist),bad_pairs_mod512=0,mod512=True)
        if check_hash:verify_file(n,side,hist,path.parent)
    return dict(status="verified_mod512_two_sided",source=path.as_posix(),prime_power_q=q,
                construction="width-12 border on C2 x C2 x GF(271), Walsh coordinates, index 10",
                rows_gcd=full["rows"]["gcd"],columns_gcd=full["columns"]["gcd"],
                matrix_sha256=full["sha256_packed_rows"])


def audit_wide6(path,check_hash):
    # Reconstruct without any search/solver code. Validate both frame orientations
    # and all shifts using the sign convention of the 1388 public frame.
    from verify_breakthroughs import (WIDE6_MASKS,wide6_words,wide6_frame,verify_file,
                                      E20,FT20,K20,rotate)
    from build_controls import gos_array
    from pathlib import Path
    r=json.loads(path.read_bytes())
    n,q=8396,349
    src=path.with_name(r["source"].split("/")[-1])
    t,=[x for x in map(json.loads,src.read_bytes().splitlines()) if x["status"]=="FOUND"]
    assert r["masks"]==t["masks"]==list(WIDE6_MASKS)
    assert r["group"]==t["group"]==[6,q] and r["generator"]==2 and r["index"]==4
    assert n==r["order"]==t["order"]==r["full_matrix"]["order"] and r["modulus"]==512
    raw=Path("data/sources/wide_borders.json").read_bytes()
    assert sha256(raw).hexdigest()==r["frame_source_sha256"]==t["border_source_sha256"]
    frame,=[x for x in json.loads(raw)["frames"] if x["order"]==1388]
    assert frame["top_rows"]==E20.upper().split() and frame["left_columns"]==FT20.upper().split()
    assert [r["K"],r["E"],r["FT"]]==[s.split() for s in (K20,E20,FT20)]
    K,E,F=map(np.array,wide6_frame())
    C=np.kron(np.eye(4,dtype=int),np.ones((6,6),int))
    assert np.array_equal(K@K.T,20*np.eye(20)) and np.array_equal(K.T@K,20*np.eye(20))
    assert np.array_equal(E@E.T,24*np.eye(20)) and np.array_equal(F.T@F,24*np.eye(20))
    assert np.array_equal(E.T@E,24*np.eye(24)-4*C) and np.array_equal(F@F.T,24*np.eye(24)-4*C)
    w=wide6_words()
    z=np.array([[q-2*x.bit_count() for x in word] for word in w])
    assert z.tolist()==r["layer_sums"]==(np.array(t["centres"])+174*np.array(t["v"])[:,None]).tolist()
    i=np.arange(6)
    M=gos_array(z*np.array([1,-1,-1,-1])[:,None],(i[None,:]-i[:,None])%6,(-i)%6)
    assert not (K@F.T+E@M.T).any() and not (K.T@E+F.T@M).any()
    assert (K@K.T+q*(E@E.T)==n*np.eye(20)).all() and (K.T@K+q*(F.T@F)==n*np.eye(20)).all()
    full=r["full_matrix"]
    for side,sg in (("rows",1),("columns",-1)):
        lag=Counter()
        hist=Counter()
        for u in range(6):
            for v in range(q):
                z=sum(q-2*(word[t]^rotate(word[(t+sg*u)%6],sg*v,q)).bit_count() for word in w for t in range(6))
                if u==v==0:
                    assert z==n-20
                    continue
                lag[z]+=1
                assert z+24*(u==0)-4==512*(v!=0)
                hist[512*(v!=0)]+=12*q
        hist[0]+=n*(n-1)//2-sum(hist.values())
        assert r["correlations"][side]==[list(t) for t in sorted(lag.items())]
        assert full[side]==dict(diagonal=n,pairs_checked=n*(n-1)//2,off_diagonal=[list(t) for t in sorted(hist.items())],
                                gcd=gcd(*hist),bad_pairs_mod512=0,mod512=True)
        if check_hash:verify_file(n,side,hist,path.parent)
    return dict(status="verified_mod512_two_sided",source=path.as_posix(),prime_power_q=q,
                construction="width-20 border on C6 x GF(349), index 4",
                rows_gcd=full["rows"]["gcd"],columns_gcd=full["columns"]["gcd"],
                matrix_sha256=full["sha256_packed_rows"])


MULTI=(4076,5276,6476,6988,7628,7916,7948,8108,8156,9532,9692,11212,13228,18188,20476,23516,25076,26612,27644,28156)


def audit_multi(path,n,check_hash):
    from verify_multigroup import check
    record=json.loads(path.read_bytes())
    proof=check(path,n,check_hash)
    def describe(g):
        if isinstance(g['index'],list):
            r,p=g['g'][:2]
            return f"{g['copies']}*(GF({r}) x GF({p}))"
        return f"{g['copies']}*GF({g['q']})"
    groups=' + '.join(map(describe,record['groups']))
    return dict(status="verified_mod512_two_sided",source=path.as_posix(),
                construction="multi-group Goethals-Seidel on "+groups,
                rows_gcd=gcd(*proof["rows"]),columns_gcd=gcd(*proof["columns"]),
                matrix_sha256=record["full_matrix"]["sha256_packed_rows"])


def records(output,check_hash=False):
    out={n:audit_record(output/file,n,check_hash) for n,file in FILES.items()}
    out.update({n:audit_three(output/file,n,check_hash) for n,file in THREE.items()})
    out.update({n:audit_border(output/file,n,check_hash) for n,file in BORDERS.items()})
    out[29692]=audit_three(output/"symmetric_fibres_29692_verified_20261218.json",29692,check_hash)
    out[15796]=audit_three(output/"sparse_fibres_15796_verified_20261218.json",15796,check_hash)
    for n in (8684,23036):
        out[n]=audit_three(output/f"short_legendre_{n}_verified_20261218.json",n,check_hash)
    out[8396]=audit_wide6(output/"wide_six_8396_verified_20261218.json",check_hash)
    out[4348]=audit_walsh(output/"walsh_4348_verified_20261218.json",check_hash)
    for n in MULTI:
        out[n]=audit_multi(output/f"multigroup_{n}_verified_20261218.json",n,check_hash)
    return out
