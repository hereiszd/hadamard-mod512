"""Screen two distinct GS lengths, allowing arbitrary second groups. No existence claims."""
import json,sys
from itertools import product
from multigroup_profiles import prime_power,valid,score
from math import isqrt

def part(n):
    return [(q,n//q) for q in range(2,isqrt(n)+1) if n%q==0 and prime_power(q) and prime_power(n//q)]

def weights(k,q,m):
    for c in (0,64):
        opts=[range((x+c)%128,q+1,128) for x in k[1:]]
        for w in product(*opts):
            if sum(w)%256!=k[0]:continue
            g,r=divmod(sum(x*(q-x) for x in w),q-1)
            if not r and g%128==m%128:yield w,g

def search(n,bound):
    m=n//4
    for p in range(3,m,2):
        if not prime_power(p):continue
        for d in range(2,min(bound+1,p),2):
            if (p-1)%d or not (p-1)//d%2:continue
            for k,u in valid(p,d,m):
                est=score(p,d,u)
                if est<-5:continue
                for a in range(1,(m-1)//p+1):
                    v=m-a*p
                    for b in range(1,v//(m%128-1)+1):
                        if v%b:continue
                        q=v//b
                        if q<2 or q==p:continue
                        for w,g in weights(k,q,m):
                            yield [n,p,d,u,round(est,2),a,b,q,w,g,part(q)]
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        for t in search(n,46):print(json.dumps(t),flush=True)
