"""Expand a multi-group Goethals-Seidel certificate. Check ALL row and column pairs."""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
from math import isqrt
import numpy as np

from packed_gram import verify_packed
from replay_cyclotomic_mod512 import receipt
from build_controls import gos_array

# copies, field size, generator, index, four masks including origin (least bit).
# For square fields x=a+b*z is encoded by a+b*p with z^2=least nonsquare.
PARAMS={
    6476:((12,111,[3,37,2,2],[2,12],(437479307439,531870252918,70873252864,283649788208)),
          (1,287,[7,41,3,6],[2,8],(1196754,64913373,118519354,33556001))),
    5276:((11,75,[3,25,2,8],[2,8],(117047293,133955574,16786438,50610243)),
          (2,247,[13,19,2,2],[4,6],(32137803755,1097609281,8405008,11494084447))),
    8108:((3,169,[13,13,2,2],[4,4],(9643605,16642966,25165738,33554301)),
          (5,304,[16,19,3,2],[3,6],(181075545,170460987,513,142249716))),
    13228:((11,133,[7,19,3,2],[2,6],(260216,1975229,1949401,2078669)),
           (4,461,2,20,(1081472,1786902,233839,2013950))),
    26612:((2,199,3,22,(8388606,4347035,6555713,1082961)),
           (24,211,2,42,(4435941294640,8796093022206,4681527559169,4511867723776)),
           (3,397,5,44,(27600660317100,2199570972707,6815875,17661176072193))),
    6988:((5,109,6,36,(117886334831,136927198165,131089,36673633967)),
          (2,601,7,40,(1756372959199,146163105803,552457560068,8599371841))),
    27644:((2,409,21,24,(33544183,41291,33553791,659358)),
           (5,613,2,36,(6618602319,8600423489,28573661375,44778440712)),
           (4,757,2,36,(56472480415,69586147328,126632329055,21853607978))),
    18188:((2,79,3,26,(129757179,411199,49915722,101710709)),
           (4,421,2,28,(107875682,8396801,115271423,252327974)),
           (5,541,2,36,(135291333591,33556481,125380542267,51470852095))),
    4076:((3,199,3,18,(113630,472575,22,458734)),
          (2,211,2,30,(41,1945599659,2128281556,503246847))),
    25076:((9,409,21,24,(30788563,14544878,20981760,33552350)),
           (4,647,5,38,(35213854625,76292123960,189848306149,254558860636))),
    7916:((15,79,3,26,(132120062,34605071,65977412,133585966)),
          (2,397,5,44,(17270833154,536936449,21994561601536,28584013934075))),
    8156:((7,211,2,30,(2147450878,2147467262,1279710688,1822337515)),
          (2,281,3,40,(2197181419454,2035533053910,1108955367604,625222166911))),
    23516:((3,211,2,30,(2147450878,2147467262,1279710688,1822337515)),
           (1,281,3,40,(2197181419454,2035533053910,1108955367604,625222166911)),
           (15,331,3,22,(4752386,549248,7789399,1834926))),
    9692:((1,139,2,46,(126897844665598,94879811890602,64726448537540,129742358970104)),
          (4,571,3,10,(1327,623,1897,18))),
    7628:((1,613,2,36,(76406717297,67645692911,102810722175,137438691292)),
          (2,647,5,38,(181620019455,287408461836,463721725735,274877415422))),
    9532:((2,289,20,32,(8589786878,1016561419,5637091024,8579439454)),
          (5,361,21,40,(1575107862012,390051698061,2017863948150,1898154162032))),
    7948:((6,271,6,18,(187374,523807,491002,297233)),
          (1,361,21,24,(28451798,2606015,12450628,4718885))),
    20476:((15,241,7,16,(129014,130927,290,1034)),
           (3,361,21,24,(24746976,11906507,3584,262240)),
           (1,421,2,28,(315780048,239317489,527072509,436205971))),
    28156:((16,361,21,24,(24746976,11906507,3584,262240)),
           (3,421,2,28,(315780048,239317489,527072509,436205971))),
    11212:((8,181,2,12,(5417,7753,8055,8191)),
           (5,271,6,18,(147557,463121,491995,517749))),
}
R=np.array([[1,-1,-1,-1],[1,1,-1,1],[1,1,1,-1],[1,-1,1,1]],dtype=np.int8)


def expand(q,g,d,masks):
    if isinstance(d,list):
        from product_groups import group
        r,p,f,h=g
        lab,plus,neg,polys=group(r,p,*d)
        assert q==r*p and polys==[f,h]
        assert len(masks)==4 and all(0<=t<2**(int(lab.max())+1) for t in masks)
        w=1-2*((np.array(masks,np.int64)[:,None]>>lab)&1)
        return w.astype(np.int8),plus,neg
    b=isqrt(q)
    if b*b!=q:b=q
    assert b>2 and all(b%t for t in range(2,isqrt(b)+1))
    assert q in (b,b*b) and (q-1)%d==0 and len(masks)==4 and all(0<=t<2**(d+1) for t in masks)
    z=next(i for i in range(2,b) if pow(i,(b-1)//2,b)==b-1)
    i=np.arange(q)
    plus=((i//b)[:,None]+(i//b)[None,:])%b*b+((i%b)[:,None]+(i%b)[None,:])%b
    inv=(-i//b+(i%b!=0))%b*b+(-i)%b
    assert not plus[i,inv].any()
    x=1
    w=np.empty((4,q),np.int8)
    visited={0}
    for j in range(q-1):
        assert x not in visited
        visited.add(x)
        w[:,x]=[1-2*((t>>(j%d+1))&1) for t in masks]
        x=(g%b*(x%b)+z*(g//b)*(x//b))%b+b*((g//b*(x%b)+g%b*(x//b))%b)
    assert x==1 and len(visited)==q
    w[:,0]=[1-2*(t&1) for t in masks]
    return w,plus,inv


def verify(n):
    assert n==4*sum(a*b for a,b,*_ in PARAMS[n])
    sign=np.empty((n,(n+7)//8),np.uint8)
    info=[]
    start=0
    sizes=[q for times,q,*_ in PARAMS[n] for _ in range(times)]
    outside=np.hstack([np.repeat(R,size,axis=1) for size in sizes])
    for times,q,g,d,masks in PARAMS[n]:
        w,plus,inv=expand(q,g,d,masks)
        local=gos_array(w,plus[inv],inv)
        lag=Counter(int((w*w[:,plus[t]]).sum()) for t in range(1,q))
        assert all((v+n-4*q)%512==0 for v in lag)
        info.append(dict(copies=times,q=q,g=g,index=d,masks=list(masks),sums=w.sum(1).tolist(),
                         correlations=[list(t) for t in sorted(lag.items())]))
        for _ in range(times):
            for lo in range(0,4*q,128):
                hi=min(lo+128,4*q)
                y=outside[np.arange(lo,hi)//q]
                y[:,start:start+4*q]=local[lo:hi]
                sign[start+lo:start+hi]=np.packbits(y<0,axis=1,bitorder='little')
            start+=4*q
    assert start==n
    print(n,info,flush=True)
    return dict(order=n,modulus=512,groups=info,status='PROVED',full_matrix=verify_packed(sign,n))


if __name__=="__main__":
    if not __debug__:raise RuntimeError('enable assertions')
    p=ArgumentParser()
    p.add_argument("orders",nargs="+",type=int)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    for n in args.orders:
        receipt(verify(n),Path(f'results/multigroup_{n}_verified_20261218.json'),args.write)
